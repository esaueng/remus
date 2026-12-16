"""Regression coverage for the public package set and the release gates."""
import base64
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import textwrap
import unittest
from unittest.mock import Mock, patch
from urllib.error import HTTPError

sys.dont_write_bytecode = True
import publish_registry as publisher
from registry_release import CRATES, HOME_PATH, collect, scan_contents, validate_versions, verify_archive
from wasm_notices import attribution_text, license_files, notices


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

    @patch("wasm_notices.subprocess.check_output")
    def test_notice_tree_matches_wasm_build_features(self, output):
        for module, combined, split in (("remus-wasm", False, True),
                                        ("remus-wasm", True, False),
                                        ("remus-wasm-io", False, False)):
            output.reset_mock()
            output.side_effect = ["", '{"packages": []}']
            notices(module, kernel_io=combined)
            tree = output.call_args_list[0].args[0]
            self.assertEqual(tree[tree.index("-p") + 1], module)
            self.assertEqual("--no-default-features" in tree, split)

    @patch("wasm_notices.subprocess.check_output")
    def test_notice_preserves_upstream_spaces(self, output):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            text = "Copyright Example " + "\nTerms\n"
            (folder / "LICENSE").write_text(text)
            dep = dict(name="example", version="1.0.0", source="registry", license="Zlib",
                       manifest_path=str(folder / "Cargo.toml"))
            output.side_effect = ["example v1.0.0", json.dumps({"packages": [dep]})]
            self.assertTrue(notices("remus-wasm-io").endswith(text))

    def test_fixture_exports_do_not_disclose_home_directories(self):
        for path in Path("crates").glob("*/tests/data/**/*.step"):
            with self.subTest(path=path):
                self.assertFalse(bool(HOME_PATH.search(path.read_bytes())), "local path in STEP fixture")

    def test_exported_hammer_identity_matches_active_benchmarks(self):
        fixture = Path("crates/io/tests/data/shapr3d_hammer_holder.step")
        recipe = json.loads(Path("scripts/perf/parameter-rebuild/fixtures/recipe.json").read_text())
        workloads = json.loads(Path("scripts/performance/workloads.json").read_text())
        hammer = next(f for f in workloads["fixtures"] if f["id"] == "hammer-holder")
        for record in (recipe["source"], hammer):
            self.assertEqual(record["path"], str(fixture))
            self.assertEqual(record["sha256"], hashlib.sha256(fixture.read_bytes()).hexdigest())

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
        self.assertIn('python3 scripts/publish_registry.py "$TAG_NAME"', prepare)
        self.assertNotIn("--publish ", prepare)
        self.assertIn("timeout-minutes: 240", publish)
        self.assertLess(publish.index("test \"$HAS_NPM\""), publish.index("--publish crates"))
        self.assertLess(publish.index("--publish crates"), publish.index("--publish npm"))

    def test_rehearsal_selects_only_a_reviewed_main_revision(self):
        workflow = Path(".github/workflows/registry-release.yml").read_text()
        prepare, publish = workflow.split("\n  publish:\n")
        self.assertIn("github.ref_protected && inputs.rehearsal_sha == ''", publish)
        self.assertNotIn("REHEARSAL_SHA", publish)
        self.assertIn("if: inputs.rehearsal_sha != ''", prepare)
        self.assertIn("PUBLISH: ${{ inputs.publish }}", prepare)
        self.assertIn("REHEARSAL_SHA: ${{ inputs.rehearsal_sha }}", prepare)
        self.assertLess(prepare.index("git switch"), prepare.index("python3 scripts/registry_release.py"))
        step = prepare.split("        shell: bash\n        run: |\n", 1)[1].split("\n      - ", 1)[0]
        # Exercise the actual runner script without switching the developer's checkout.
        git = """
        git() {
          case "$*" in
            "rev-list --first-parent $GITHUB_SHA") printf '%s\\n' "$GITHUB_SHA" "$CANDIDATE" ;;
            "diff --quiet $GITHUB_SHA $CANDIDATE -- scripts/registry_release.py scripts/publish_registry.py")
              test "$CHANGED" = no ;;
            "switch --detach $CANDIDATE") echo switched ;;
            "rev-parse HEAD") echo "$CHECKED_OUT" ;;
            *) return 42 ;;
          esac
        }
        """
        candidate = "a" * 40
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary"

            def run(sha, publish="false", changed="no", head=candidate):
                return subprocess.run(
                    ["bash", "-eo", "pipefail", "-c", git + textwrap.dedent(step)], cwd=tmp,
                    env=dict(os.environ, GITHUB_SHA="b"*40, CANDIDATE=candidate, REHEARSAL_SHA=sha,
                             PUBLISH=publish, CHANGED=changed, CHECKED_OUT=head, GITHUB_STEP_SUMMARY=str(summary)),
                    capture_output=True, text=True)

            for result in (run("main"), run("c" * 40), run(candidate, publish="true"),
                           run(candidate, changed="yes")):
                self.assertNotEqual(result.returncode, 0)
                self.assertNotIn("switched", result.stdout)
            self.assertNotEqual(run(candidate, head="b" * 40).returncode, 0)
            self.assertFalse(summary.exists())
            result = run(candidate)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("switched", result.stdout)
            self.assertIn(candidate, summary.read_text())


class PublicationTest(unittest.TestCase):
    version = "2026.2.0"

    def setUp(self):
        self.crates = sorted(CRATES)
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.enterContext(patch.object(publisher, "OUT", Path(self.directory.name)))
        self.sleep = self.enterContext(patch("publish_registry.time.sleep"))
        self.run = self.enterContext(patch("publish_registry.subprocess")).run
        self.request = self.enterContext(patch("publish_registry.urlopen"))
        self.enterContext(patch("builtins.print"))
        for name in [*self.crates, *publisher.NPM]:
            publisher.archive(name, self.version).write_bytes(name.encode())

    def test_order_includes_published_dev_dependencies_only(self):
        packages = json.loads(subprocess.check_output(
            ["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"]))["packages"]
        order = publisher.crate_order(packages)
        self.assertCountEqual(order, CRATES)
        for dependency, consumer in [("remus-math", "remus-topology"), ("remus-check", "remus-algo"),
                                     ("remus-offset", "remus-operations"), ("remus-operations", "remus-io"),
                                     ("remus-kernel", "remus-wasm")]:
            self.assertLess(order.index(dependency), order.index(consumer))

    def test_plan_is_read_only_and_first_release_paces_ten_refills(self):
        with patch.object(publisher, "status", return_value="new"), patch.object(publisher, "upload") as upload:
            publisher.release(self.crates, self.version, None)
            upload.assert_not_called()
            self.sleep.assert_not_called()
            events = []
            upload.side_effect = lambda name, version: events.append(name)
            self.sleep.side_effect = events.append
            publisher.release(self.crates, self.version, "crates")
            self.assertEqual(events, self.crates[:5] + [v for n in self.crates[5:] for v in (610, n)])

    def test_partial_release_and_npm_gate(self):
        verified = set(self.crates[:5])
        with patch.object(publisher, "status", side_effect=lambda n, v: "verified" if n in verified else "new"), \
                patch.object(publisher, "upload") as upload:
            with self.assertRaisesRegex(ValueError, "incomplete Rust"):
                publisher.release(self.crates, self.version, "npm")
            upload.assert_not_called()
            publisher.release(self.crates, self.version, "crates")
            self.assertEqual([c.args[0] for c in upload.call_args_list], self.crates[5:])
            self.assertEqual(self.sleep.call_count, 10)
            verified.update(self.crates + [publisher.NPM[0]])
            upload.reset_mock()
            publisher.release(self.crates, self.version, "npm")
            upload.assert_called_once_with(publisher.NPM[1], self.version)

    def answer(self, data):
        response = self.request.return_value.__enter__.return_value
        response.status = 200
        response.read.return_value = json.dumps(data).encode()

    def test_registry_checks_content_and_refuses_yanks(self):
        name = self.crates[0]
        row = dict(name=name, vers=self.version, yanked=False, cksum=hashlib.sha256(name.encode()).hexdigest())
        self.answer(row)
        self.assertEqual(publisher.status(name, self.version), "verified")
        for change in (dict(yanked=True), dict(cksum="different"), dict(name="wrong")):
            self.answer(row | change)
            with self.assertRaises(ValueError):
                publisher.status(name, self.version)
        self.answer(row | dict(vers="2026.1.0"))
        self.assertEqual(publisher.status(name, self.version), "update")
        self.request.side_effect = HTTPError("url", 404, "", {}, None)
        self.assertEqual(publisher.status(name, self.version), "new")
        self.request.side_effect = HTTPError("url", 503, "", {}, None)
        with self.assertRaises(HTTPError):
            publisher.status(name, self.version)

    def test_conflict_on_last_npm_package_stops_before_first_crate(self):
        name = publisher.NPM[-1]
        integrity = "sha512-" + base64.b64encode(hashlib.sha512(name.encode()).digest()).decode()
        entry = dict(name=name, version=self.version, dist=dict(integrity=integrity))
        self.answer(dict(name=name, versions={self.version: entry}))
        with self.assertRaisesRegex(ValueError, "missing npm provenance"):
            publisher.status(name, self.version)
        entry["dist"]["attestations"] = dict(url="https://registry.npmjs.org/example",
                                            provenance=dict(predicateType="https://slsa.dev/provenance/v1"))
        self.answer(dict(name=name, versions={self.version: entry}))
        self.assertEqual(publisher.status(name, self.version), "verified")
        entry["dist"]["integrity"] = "sha512-changed"
        self.answer(dict(name=name, versions={self.version: entry}))
        self.request.side_effect = ([HTTPError("url", 404, "", {}, None)] * 16 + [self.request.return_value])
        with self.assertRaisesRegex(ValueError, "checksum"):
            publisher.release(self.crates, self.version, "crates")
        self.run.assert_not_called()

    def test_npm_provenance_and_delayed_visibility(self):
        name = publisher.NPM[0]
        with patch.object(publisher, "status", side_effect=["new", "verified"]):
            publisher.upload(name, self.version)
        self.run.assert_called_once_with(
            ["npm", "publish", str(publisher.archive(name, self.version)), "--ignore-scripts",
             "--provenance", "--access", "public"], check=True)
        self.sleep.assert_called_once_with(10)

    def test_cargo_rechecks_after_throttling_and_never_retries_ambiguous_failure(self):
        name = self.crates[0]
        limited = Mock(returncode=101, stderr="failed to get a 200 OK response, got 429")
        success = Mock(returncode=0)
        with patch("publish_registry.Path.read_bytes", return_value=b"reviewed"), \
                patch.object(publisher, "status") as status:
            self.run.side_effect = [success, limited, success]
            status.side_effect = ["new", "verified"]
            publisher.upload(name, self.version)
            self.sleep.assert_called_once_with(610)
            command = ["cargo", "publish", "--package", name, "--locked", "--registry", "crates-io"]
            self.assertEqual([c.args[0] for c in self.run.call_args_list],
                             [command + ["--dry-run"], command, command])
            self.run.side_effect = [success, limited]
            status.side_effect = ["verified"]
            publisher.upload(name, self.version)
            self.run.side_effect = [success, Mock(returncode=101, stderr="timeout")]
            with self.assertRaisesRegex(RuntimeError, "Cargo publish failed"):
                publisher.upload(name, self.version)
            self.run.side_effect = [success, limited, limited, limited]
            status.side_effect = ["new", "new"]
            with self.assertRaisesRegex(RuntimeError, "Cargo publish failed"):
                publisher.upload(name, self.version)

    def test_changed_repackaging_and_unconfirmed_upload_stop(self):
        with patch("publish_registry.Path.read_bytes", side_effect=[b"changed", b"reviewed"]):
            with self.assertRaisesRegex(ValueError, "archive changed"):
                publisher.upload(self.crates[0], self.version)
        self.assertEqual(self.run.call_count, 1)
        self.run.reset_mock()
        with patch.object(publisher, "status", return_value="new"):
            with self.assertRaisesRegex(RuntimeError, "not visible"):
                publisher.upload(publisher.NPM[0], self.version)
        self.assertEqual(self.run.call_count, 1)


if __name__ == "__main__":
    unittest.main()
