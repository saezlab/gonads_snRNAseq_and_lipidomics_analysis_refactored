"""No live script may read the seventeen pre-deduplication Workflow 03 outputs.

25 December 2026. `results/current/01_.../lipidomic/` holds seventeen files last
written on 20 November 2026 on the 1,254-feature lipid matrix, beside their
22 December replacements on the deduplicated 1,069-feature panel. The refactored
Workflow 03 no longer writes any of them, and they cannot be deleted without
editing `docs/provenance/result_layout_20261120.csv`, whose 463 rows
`verify_repository_organization.py` requires to resolve.

This test is the quarantine: it fails if a script under `scripts/` reads one of
them, so the next re-run cannot silently pick a pre-deduplication number back up.
The reasons are set out in the folder's `SUPERSEDED_20261120.md`.

`gonade_type_ttop.csv` is from the same promotion but is deliberately kept as the
frozen COSMOS prior-knowledge-network universe, so it is allowed, and only in the
two files that declare it.
"""

import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FOLDER = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/lipidomic"

SUPERSEDED = (
    "tval_full_df.csv",
    "gonade_type_ttop_20.csv",
    "significant_lipids_network.csv",
    "significant_lipids_network_SIF.csv",
    "significant_lipids_network_ATT.csv",
    "PCA_sample_coord_lipid.csv",
    "lipid_weights_classes.csv",
    "factor_enrichment_long.csv",
    "top_20_deregulated_lipid_species.xlsx",
    "lipid_conv_network.cys",
    "lipidspecies_conv_network.cys",
    "enrichment/lipid_class_enrichment_heatmap.pdf",
    "insaturation_vs_tvalue_by_class.pdf",
    "insaturation_vs_tvalue_global.pdf",
    "TG_DGs.pdf",
    "top_5pos_5neg_3intermediate_lipids.pdf",
    "wild_type_validation/FigS1E_XYT_vs_XYT_WT.pdf",
)

# Deliberate, documented readers of the frozen COSMOS crosswalk universe.
FROZEN = FOLDER + "/gonade_type_ttop.csv"
FROZEN_READERS = {"scripts/pkn/map_lipids.py", "scripts/pkn/write_build_manifest.py"}

CODE = {".R", ".r", ".py", ".sh", ".Rmd"}
# The three top-level network files share their basenames with the current
# network/ copies, so the name must follow "lipidomic" directly. That also catches
# analysis_current("01_.../lipidomic/x.csv") and file.path(..., "lipidomic", "x.csv").
PATTERNS = {name: re.compile(r"""lipidomic["']?\s*[,/]\s*["']?""" + re.escape(name)) for name in SUPERSEDED}


def sources():
    for path in sorted((ROOT / "scripts").rglob("*")):
        if path.is_file() and path.suffix in CODE:
            yield path.relative_to(ROOT), path.read_text(encoding="utf-8", errors="replace")


class SupersededLipidomicOutputsTest(unittest.TestCase):
    def test_the_marker_lists_every_file_that_still_exists(self):
        for name in SUPERSEDED:
            self.assertTrue((ROOT / FOLDER / name).is_file(), f"{name} is gone; update the marker")
        marker = (ROOT / FOLDER / "SUPERSEDED_20261120.md").read_text(encoding="utf-8")
        for name in SUPERSEDED:
            self.assertIn(Path(name).name, marker, f"{name} is not named in SUPERSEDED_20261120.md")

    def test_the_patterns_catch_every_way_a_path_is_written(self):
        pattern = PATTERNS["significant_lipids_network.csv"]
        for text in (f'read.csv("{FOLDER}/significant_lipids_network.csv")',
                     'analysis_current("01_x/lipidomic/significant_lipids_network.csv")',
                     'file.path(root, "lipidomic", "significant_lipids_network.csv")'):
            self.assertTrue(pattern.search(text), text)
        self.assertFalse(pattern.search(f"{FOLDER}/network/significant_lipids_network.csv"))

    def test_no_script_reads_a_superseded_output(self):
        found = []
        for rel, text in sources():
            # A comment saying a path was abandoned is the point of the record.
            body = "\n".join(line for line in text.splitlines() if not line.lstrip().startswith("#"))
            for name, pattern in PATTERNS.items():
                if pattern.search(body):
                    found.append(f"{rel} reads {FOLDER}/{name}")
        self.assertEqual(found, [], "superseded pre-deduplication outputs are read by: " + "; ".join(found))

    def test_the_frozen_crosswalk_universe_has_only_its_declared_readers(self):
        readers = {str(rel) for rel, text in sources()
                   if FROZEN in "\n".join(l for l in text.splitlines() if not l.lstrip().startswith("#"))}
        self.assertEqual(readers, FROZEN_READERS,
                         "gonade_type_ttop.csv is the frozen 1,254-feature COSMOS universe; "
                         "a new reader needs a decision, not a default")


if __name__ == "__main__":
    unittest.main()
