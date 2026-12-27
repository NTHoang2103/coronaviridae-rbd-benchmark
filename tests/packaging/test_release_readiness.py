"""Checkpoint 7.1 tests: environment files, DEC-10 licensing, .gitignore, README, and release verifier."""

from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

from src.curation.inspect_sources import audit_against_manifest
from src.curation.schemas import PROJECT_DATASET_VERSION
from src.packaging.verify_release_package import (
    check_gitignore_excludes_raw,
    check_no_local_paths_in_public_docs,
    check_zero_gisaid_in_public_benchmark,
    main as verify_release_main,
    verify_upstream_manifests,
)

V = PROJECT_DATASET_VERSION
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"


class TestCheckpoint7_1PackagingAndCompliance(unittest.TestCase):
    """Verify Checkpoint 7.1 reproducibility packaging and DEC-02/DEC-10 compliance."""

    def test_required_packaging_files_exist_and_nonempty(self) -> None:
        required = (
            Path("README.md"),
            Path("REPRODUCIBILITY.md"),
            Path("LICENSE"),
            Path("DATA_LICENSE.md"),
            Path(".gitignore"),
            Path("environment/requirements-core.txt"),
            Path("environment/requirements-plm.txt"),
            Path("environment/environment.yml"),
        )
        for p in required:
            self.assertTrue(p.exists(), f"Missing packaging file: {p}")
            self.assertGreater(p.stat().st_size, 100, f"Packaging file unexpectedly small: {p}")

    def test_dec10_redistribution_and_zero_gisaid_guards(self) -> None:
        self.assertTrue(check_gitignore_excludes_raw(Path(".gitignore")))
        hits = check_zero_gisaid_in_public_benchmark(V)
        for path_str, cnt in hits.items():
            self.assertEqual(cnt, 0, f"GISAID identifier leaked into {path_str}")

        leaks = check_no_local_paths_in_public_docs(
            [Path("README.md"), Path("REPRODUCIBILITY.md"), Path("DATA_LICENSE.md"), Path("LICENSE")]
        )
        self.assertEqual(leaks, {}, f"Local paths leaked into public docs: {leaks}")

    def test_dec02_biosafety_notice_in_readme_and_data_license(self) -> None:
        for p in (Path("README.md"), Path("DATA_LICENSE.md")):
            txt = p.read_text(encoding="utf-8").lower()
            self.assertIn("retrospective", txt)
            self.assertIn("dec-02", txt)
            self.assertIn("uncharacterized", txt)

    def test_upstream_manifests_and_release_cli_overwrite_guard(self) -> None:
        checks = verify_upstream_manifests(V)
        self.assertGreaterEqual(len(checks), 20)
        for k, ok in checks.items():
            self.assertTrue(ok, f"Upstream SHA-256 mismatch: {k}")

        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "manifest.json"
            p.write_text("{}", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                verify_release_main(["--out-manifest", str(p), "--log-file", str(Path(td) / "r.log")])

    def test_release_manifest_created_and_clean(self) -> None:
        mpath = Path(f"results/release_package_manifest_{V}.json")
        self.assertTrue(mpath.exists(), f"Missing {mpath}")
        man = json.loads(mpath.read_text(encoding="utf-8"))
        self.assertTrue(man["licensing"]["raw_directory_excluded_from_public_release"])
        self.assertEqual(man["licensing"]["raw_redistribution_audit"]["redistribution_allowed_false"], 160)
        self.assertEqual(man["licensing"]["raw_redistribution_audit"]["total_raw_files"], 284)
        self.assertTrue(man["compliance_checks"]["zero_gisaid_in_public_benchmark"])
        self.assertTrue(man["compliance_checks"]["zero_local_absolute_paths_in_public_docs"])
        self.assertTrue(man["compliance_checks"]["upstream_phase3_to_phase6_sha256_all_pass"])
        # Confirm ZERO data/raw files entered shareable_files
        for rel in man["shareable_files"]:
            self.assertFalse(rel.startswith("data/raw/"), f"Raw file leaked into release manifest: {rel}")

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean)


if __name__ == "__main__":
    unittest.main()
