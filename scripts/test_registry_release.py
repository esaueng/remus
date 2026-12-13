"""Regression coverage for the public package set and the release gates."""
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

sys.dont_write_bytecode = True
from registry_release import CRATES, collect, scan_contents, validate_versions, verify_archive
from wasm_notices import attribution_text, license_files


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
            out = target / "registry"
            out.mkdir()
            name = "remus-math-2026.2.0.crate"
            (directory / name).write_bytes(b"verified")
            (directory.parent / name).write_bytes(b"stale")
            with patch("registry_release.OUT", out), patch("registry_release.CRATES", {"remus-math"}), \
                    patch("registry_release.NPM", ()), patch("registry_release.verify_archive"), \
                    patch("registry_release.scan_contents") as scan:
                collect("2026.2.0", target)
                scan.assert_called_once_with([out / name])
                self.assertEqual((out / name).read_bytes(), b"verified")
                self.assertIn(name, (out / "SHA256SUMS").read_text())
                scan.side_effect = subprocess.CalledProcessError(1, "gitleaks")
                with self.assertRaises(subprocess.CalledProcessError):
                    collect("2026.2.0", target)
                self.assertFalse((out / "SHA256SUMS").exists())
                (out / "unexpected.txt").touch()
                with self.assertRaisesRegex(ValueError, "unexpected files"):
                    collect("2026.2.0", target)

    def archive(self, root, files):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        path = Path(tmp.name) / "test.tar.gz"
        with tarfile.open(path, "w:gz") as tar:
            for name, data in list(files) + [(n, Path(n).read_bytes()) for n in ("NOTICE", "LICENSE-APACHE")]:
                info = tarfile.TarInfo(root + "/" + name)
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
        return path

    def test_rejects_private_payloads_and_duplicate_or_unexpected_paths(self):
        for name in ("tests/data/part.step", "src/part.bin", "src/model.arena", "src/part.json",
                     "src/cdt/tests/part.rs", "src/tessellate/tests.rs", "src/bindings/edit_tests.rs",
                     "src/measure/loop_fixtures.rs",
                     "src/../file.rs", "NOTICE", "README.md.bak", "examples/data/model.igs"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                verify_archive(self.archive("example", [(name, b"data")]), "example")
        for text in (b"/home/" + b"example/build", b"/Users/" + b"example/file",
                     b"C:" + rb"\\Users\\example\\build",
                     b"test" + b"@example.invalid", b"unexpected\0data"):
            with self.assertRaises(ValueError):
                verify_archive(self.archive("example", [("src/lib.rs", text)]), "example")

    def test_dependency_attribution_choices(self):
        self.assertEqual(license_files("MIT OR Apache-2.0"), ("Apache-2.0", []))
        self.assertIn("LICENSE-UNICODE", license_files("(MIT OR Apache-2.0) AND Unicode-3.0")[1])
        self.assertIn("LICENSE-MIT", license_files("MIT")[1])
        self.assertIn("LICENSE", license_files("Zlib")[1])
        with self.assertRaises(ValueError):
            license_files("Apache-2.0 AND LicenseRef-Other")

    def test_upstream_apache_attribution_survives_without_a_notice_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            license = "Apache License\nCopyright Individual Contributors\n"
            (folder / "LICENSE-APACHE").write_text(license)
            choice = license_files("MIT OR Apache-2.0")
            self.assertEqual(list(attribution_text(folder, *choice)), [license])
            (folder / "NOTICE").write_text("additional notice")
            self.assertEqual(list(attribution_text(folder, *choice)), [license, "additional notice"])

    @patch("registry_release.notices", return_value="example")
    def test_npm_scans_wasm_strings_and_rejects_extra_files_and_lifecycle_scripts(self, mock_notices):
        pkg = dict(name="@esaueng/remus", version="2026.2.0", license="Apache-2.0")
        files = [("remus_wasm" + suffix, b"code") for suffix in (".d.ts", ".js", "_bg.js", "_node.cjs")]
        files.append(("THIRD-PARTY-NOTICES.txt", b"example"))

        def archive(payload, extra=()):
            return self.archive("package", files + [("package.json", json.dumps(pkg).encode()),
                                                    ("remus_wasm_bg.wasm", b"\0asm" + payload)] + list(extra))

        def verify(path):
            verify_archive(path, "package", pkg["name"], pkg["version"])

        valid = archive(b"\0visible-text\0")
        verify(valid)
        mock_notices.assert_called_once_with("remus-wasm")
        mock_notices.return_value = "changed"
        with self.assertRaisesRegex(ValueError, "dependency notices"):
            verify(valid)
        mock_notices.return_value = "example"

        def inspect(command, check):
            self.assertTrue(check)
            self.assertIn("--redact=100", command)
            self.assertIn(b"visible-text", [p.read_bytes() for p in Path(command[-1]).iterdir()])

        with patch("registry_release.subprocess.run", side_effect=inspect):
            scan_contents([valid])
        with self.assertRaisesRegex(ValueError, "home path"):
            verify(archive(b"\0C:" + b"\\Users\\example\\build"))
        with self.assertRaisesRegex(ValueError, "unexpected file"):
            verify(archive(b"", [("module.js.map", b"{}")]))
        pkg["scripts"] = {"postinstall": "example"}
        with self.assertRaisesRegex(ValueError, "lifecycle"):
            verify(archive(b""))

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
        self.assertLess(prepare.index("GITLEAKS_SHA256"), prepare.index("--collect"))
        self.assertLess(prepare.index("--collect"), prepare.index("actions/upload-artifact"))
        self.assertIn("needs: validate", publish)
        self.assertIn("if: inputs.publish && github.ref == 'refs/heads/main' && github.ref_protected", publish)
        self.assertIn("environment: remus-release", publish)
        self.assertLess(publish.index("--require-tag"), publish.index("cargo publish"))
        self.assertLess(publish.index("sha256sum --strict --check"), publish.index("cargo publish"))
        self.assertLess(publish.index('cmp "$archive"'), publish.index("CARGO_REGISTRY_TOKEN"))
        self.assertIn("--provenance --access public", publish)


if __name__ == "__main__":
    unittest.main()
