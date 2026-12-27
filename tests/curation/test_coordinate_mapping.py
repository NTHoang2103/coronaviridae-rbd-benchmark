"""Unit tests for clade-specific DEC-08 RBD coordinate mapping and DEC-09 QC."""

from __future__ import annotations

import csv
import io
from pathlib import Path
import tempfile
import unittest
import zipfile

from Bio import SeqIO

from src.curation.schemas import REFERENCE_ANCHORS, SEQUENCE_METADATA_COLUMNS
from src.curation.validate_coordinates import (
    CLADE_COORDINATE_PROFILES,
    check_sequence_alphabet,
    load_anchor_spikes,
    main as validate_main,
    map_full_spike_rbd,
    map_rbd_fragment,
    validate_sequence_rows,
)

RAW_DIR = Path("data/raw")


class TestSequenceAlphabetQC(unittest.TestCase):
    """DEC-09: Detect invalid, stop, gap, and ambiguous residues without silent edits."""

    def test_clean_standard_20_amino_acids(self) -> None:
        clean, issues = check_sequence_alphabet("ACDEFGHIKLMNPQRSTVWY")
        self.assertTrue(clean)
        self.assertEqual(issues, ())

    def test_detects_ambiguous_stop_gap_and_empty(self) -> None:
        clean_empty, issues_empty = check_sequence_alphabet("")
        self.assertFalse(clean_empty)
        self.assertIn("empty_sequence", issues_empty)

        clean_x, issues_x = check_sequence_alphabet("ACDEFXGHIK")
        self.assertFalse(clean_x)
        self.assertTrue(any("ambiguous" in i for i in issues_x))

        clean_star, issues_star = check_sequence_alphabet("ACDEF*GHIK-LM")
        self.assertFalse(clean_star)
        self.assertTrue(any("stop_codon" in i for i in issues_star))
        self.assertTrue(any("gap_char" in i for i in issues_star))


class TestCladeSpecificCoordinateMapping(unittest.TestCase):
    """DEC-08: Verify clade-specific anchor mapping across all 4 Coronaviridae clades."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.anchors = load_anchor_spikes(RAW_DIR)

    def test_all_four_locked_anchors_self_map_exact_with_distinct_lengths(self) -> None:
        self.assertEqual(set(self.anchors.keys()), set(REFERENCE_ANCHORS.keys()))
        lengths: dict[str, int] = {}
        for anchor_id, anchor in REFERENCE_ANCHORS.items():
            res = map_full_spike_rbd(self.anchors[anchor_id], anchor_id, self.anchors)
            self.assertEqual(res.mapping_status, "EXACT")
            self.assertEqual(res.rbd_start, anchor.rbd_start)
            self.assertEqual(res.rbd_end, anchor.rbd_end)
            self.assertEqual(res.rbd_length, anchor.canonical_length)
            self.assertEqual(res.anchor_coverage, 1.0)
            self.assertEqual(res.anchor_identity, 1.0)
            self.assertTrue(res.alphabet_clean)
            lengths[anchor_id] = res.rbd_length

        # Explicitly verify non-universal lengths across clades (DEC-08)
        self.assertEqual(lengths["SARBECO_CLADE1B_SARS2"], 223)
        self.assertEqual(lengths["SARBECO_CLADE1A_SARS1"], 222)
        self.assertEqual(lengths["MERBECO_MERS"], 240)
        self.assertEqual(lengths["ALPHA_NL63"], 136)

    def test_clade2_sarbecovirus_natural_rbm_deletions_verified(self) -> None:
        """Rp3 (Clade 2) has natural RBM deletions (204 aa) and must verify cleanly."""
        w01_zip = RAW_DIR / "SRC-W01_20261225/SARSr-CoV_homolog_survey_master.zip"
        member = "SARSr-CoV_homolog_survey-master/RBD_ASR/add_new_RBDs/add_more_new_RBDs/spike/spikes_aa_unaligned_v3.fasta"
        with zipfile.ZipFile(w01_zip) as zf:
            txt = zf.read(member).decode("utf-8")
        spikes = {r.id: str(r.seq) for r in SeqIO.parse(io.StringIO(txt), "fasta")}

        rp3 = map_full_spike_rbd(spikes["Rp3_DQ071615"], "SARBECO_CLADE1A_SARS1", self.anchors)
        self.assertEqual(rp3.mapping_status, "ALIGNED_VERIFIED")
        self.assertEqual(rp3.rbd_length, 204)
        self.assertTrue(rp3.rbd_sequence.endswith("CVNF"))

        khosta2 = map_full_spike_rbd(spikes["Khosta-2_MZ190138"], "SARBECO_CLADE1A_SARS1", self.anchors)
        self.assertEqual(khosta2.mapping_status, "ALIGNED_VERIFIED")
        self.assertEqual(khosta2.rbd_length, 220)
        self.assertTrue(khosta2.rbd_sequence.endswith("CVNF"))

    def test_alphacoronavirus_229e_maps_to_nl63_beta_sandwich_anchor(self) -> None:
        fasta_path = RAW_DIR / "ANCHORS_20261225/ncbi/HCoV229E_Spike_NP_073551.1.fasta"
        with fasta_path.open("r", encoding="utf-8") as handle:
            rec = next(SeqIO.parse(handle, "fasta"))
        res = map_full_spike_rbd(str(rec.seq), "ALPHA_NL63", self.anchors)
        self.assertEqual(res.mapping_status, "ALIGNED_VERIFIED")
        self.assertEqual(res.rbd_length, 138)
        self.assertLess(res.rbd_length, 160)

    def test_partial_rbd_fragment_is_never_padded_and_flagged_review(self) -> None:
        """Starr 2022 yeast-display construct (331-531) stays verbatim and routes to REVIEW."""
        sars2_spike = self.anchors["SARBECO_CLADE1B_SARS2"]
        frag_331_531 = sars2_spike[330:531]  # 201 aa construct
        res = map_rbd_fragment(frag_331_531, "SARBECO_CLADE1B_SARS2", self.anchors)
        self.assertEqual(res.mapping_status, "REVIEW")
        self.assertEqual(res.rbd_sequence, frag_331_531)
        self.assertEqual(res.rbd_length, 201)
        self.assertEqual(res.rbd_start, 331)
        self.assertEqual(res.rbd_end, 531)
        self.assertIn("rbd_fragment_partial_canonical_span", res.status_reason)

    def test_ambiguous_x_and_stop_codon_inside_rbd_flagged_review_untouched(self) -> None:
        sars2 = list(self.anchors["SARBECO_CLADE1B_SARS2"])
        sars2[400] = "X"
        mut_x = "".join(sars2)
        res_x = map_full_spike_rbd(mut_x, "SARBECO_CLADE1B_SARS2", self.anchors)
        self.assertEqual(res_x.mapping_status, "REVIEW")
        self.assertFalse(res_x.alphabet_clean)
        self.assertIn("X", res_x.rbd_sequence)

        sars2[400] = "*"
        mut_star = "".join(sars2)
        res_star = map_full_spike_rbd(mut_star, "SARBECO_CLADE1B_SARS2", self.anchors)
        self.assertEqual(res_star.mapping_status, "REVIEW")
        self.assertIn("*", res_star.rbd_sequence)

    def test_short_truncated_spike_and_garbage_sequence_rejected(self) -> None:
        short = self.anchors["SARBECO_CLADE1B_SARS2"][:400]
        res_short = map_full_spike_rbd(short, "SARBECO_CLADE1B_SARS2", self.anchors)
        self.assertEqual(res_short.mapping_status, "REVIEW")
        self.assertIn("full_spike_too_short", res_short.status_reason)

        garbage = "A" * 1300
        res_bad = map_full_spike_rbd(garbage, "SARBECO_CLADE1B_SARS2", self.anchors)
        self.assertEqual(res_bad.mapping_status, "FAILED")

    def test_validate_sequence_rows_preserves_gisaid_quarantine_flag(self) -> None:
        base_row = {col: "" for col in SEQUENCE_METADATA_COLUMNS}
        base_row.update(
            {
                "record_id": "TEST-GISAID-01",
                "source_id": "SRC-W01",
                "virus_name": "RmYN02_EPI_ISL_412977",
                "accession_id": "EPI_ISL_412977",
                "accession_repository": "GISAID",
                "full_spike_or_fragment": "full_spike",
                "reference_anchor_id": "SARBECO_CLADE1B_SARS2",
                "record_status": "QUARANTINED",
                "status_reason": "DEC-10_gisaid_restricted_sequence_do_not_redistribute",
                "source_input_sequence": self.anchors["SARBECO_CLADE1B_SARS2"],
            }
        )
        validated, report = validate_sequence_rows([base_row], self.anchors)
        self.assertEqual(validated[0]["mapping_status"], "EXACT")
        # Must remain QUARANTINED under DEC-10 despite valid coordinate mapping
        self.assertEqual(validated[0]["record_status"], "QUARANTINED")
        self.assertEqual(report[0]["mapping_status"], "EXACT")

    def test_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            inp = tmp / "in.csv"
            out = tmp / "out.csv"
            rep = tmp / "rep.csv"
            with inp.open("w", encoding="utf-8", newline="") as handle:
                w = csv.DictWriter(handle, fieldnames=SEQUENCE_METADATA_COLUMNS)
                w.writeheader()
            out.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                validate_main(
                    [
                        "--raw-dir",
                        str(RAW_DIR),
                        "--input",
                        str(inp),
                        "--output",
                        str(out),
                        "--report",
                        str(rep),
                    ]
                )

    def test_clade_profiles_cover_all_anchors(self) -> None:
        self.assertEqual(set(CLADE_COORDINATE_PROFILES.keys()), set(REFERENCE_ANCHORS.keys()))


if __name__ == "__main__":
    unittest.main()
