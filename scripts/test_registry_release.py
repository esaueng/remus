"""Regression coverage for the public package set and the release gates."""
import io
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

sys.dont_write_bytecode = True
from registry_release import CRATES, collect, validate_versions, verify_archive


class ReleaseTest(unittest.TestCase):
    def setUp(self):
        self.packages = [dict(name=name, version="2026.2.0", publish=None, dependencies=[])
                         for name in sorted(CRATES)]

    def test_release_is_complete_and_exactly_pinned(self):
        self.assertEqual(len(CRATES), 15)
        validate_versions("v2026.2.0", self.packages + [dict(name="helper", publish=[])])
        for bad in ("v2026.1.0", "v2026.02.0", "2026.2.0", "v2026.2.0-rc1"):
            with self.assertRaises(ValueError):
                validate_versions(bad, self.packages)
        with self.assertRaises(ValueError):
            validate_versions("v2026.2.0", self.packages[1:])
        with self.assertRaises(ValueError):
            validate_versions("v2026.2.0", self.packages + [dict(name="helper", publish=None)])
        self.packages[0]["dependencies"].append(dict(name="remus-math", kind=None, req="^2026.2.0"))
        with self.assertRaises(ValueError):
            validate_versions("v2026.2.0", self.packages)

    def test_rust_archives_need_both_notices_and_no_wasm(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "example.crate"
            for defect in (None, "notice", "binary"):
                files = {f: Path(f).read_bytes() for f in ("NOTICE", "LICENSE-APACHE")}
                if defect == "notice":
                    files["NOTICE"] = b"wrong attribution"
                if defect == "binary":
                    files["pkg/module.wasm"] = b"binary"
                with tarfile.open(path, "w:gz") as tar:
                    for name, payload in files.items():
                        info = tarfile.TarInfo("example/" + name)
                        info.size = len(payload)
                        tar.addfile(info, io.BytesIO(payload))
                if defect:
                    with self.assertRaises(ValueError):
                        verify_archive(path, "example")
                else:
                    verify_archive(path, "example")

    def test_collect_uses_workspace_publish_output_and_skips_stale_archives(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp)
            directory = target / "package/tmp-crate"
            directory.mkdir(parents=True)
            name = "remus-math-2026.2.0.crate"
            (directory / name).write_bytes(b"verified")
            (directory.parent / name).write_bytes(b"stale")
            with patch("registry_release.OUT", target), patch("registry_release.CRATES", {"remus-math"}), \
                    patch("registry_release.NPM", ()), patch("registry_release.verify_archive"):
                collect("2026.2.0", target)
            self.assertEqual((target / name).read_bytes(), b"verified")
            self.assertIn(name, (target / "SHA256SUMS").read_text())

    def test_packaged_targets_must_be_standalone(self):
        for stem, folder, code in (
            ("remus-wasm", "examples", b'include_str!("../../io/tests/data/model.step")'),
            ("remus-operations", "examples", b"remus_io::step::read_step()"),
            ("remus-operations", "benches", b"remus_io::step::read_step()"),
            ("remus-operations", "tests", b'include_str!("../../io/tests/data/model.step")'),
        ):
            prefix = stem + "-2026.2.0"
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "bad.crate"
                with tarfile.open(path, "w:gz") as tar:
                    for name in ("NOTICE", "LICENSE-APACHE", folder + "/probe.rs"):
                        data = code if name.endswith(".rs") else Path(name).read_bytes()
                        info = tarfile.TarInfo(prefix + "/" + name)
                        info.size = len(data)
                        tar.addfile(info, io.BytesIO(data))
                with self.assertRaises(ValueError):
                    verify_archive(path, prefix)

    def test_dispatch_defaults_to_read_only_and_pins_the_release(self):
        workflow = Path(".github/workflows/registry-release.yml").read_text()
        prepare, publish = workflow.split("\n  publish:\n")
        self.assertEqual(prepare.split("\non:\n")[1].splitlines()[0], "  workflow_dispatch:")
        self.assertIn("default: false", prepare)
        self.assertNotIn("secrets.", prepare)
        self.assertIn("cargo publish --workspace --locked --registry crates-io --dry-run", prepare)
        self.assertIn("cargo xtask wasm-publish --dry-run", prepare)
        self.assertIn("needs: validate", publish)
        self.assertIn("if: inputs.publish && github.ref == 'refs/heads/main' && github.ref_protected", publish)
        self.assertIn("environment: remus-release", publish)
        self.assertLess(publish.index("--require-tag"), publish.index("cargo publish"))
        self.assertLess(publish.index("sha256sum --strict --check"), publish.index("cargo publish"))
        self.assertIn("--provenance --access public", publish)


if __name__ == "__main__":
    unittest.main()
