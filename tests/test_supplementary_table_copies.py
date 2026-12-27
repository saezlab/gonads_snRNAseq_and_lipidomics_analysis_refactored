"""A supplementary-table file that copies a workflow result must still match it.

25 December 2026. Four supplementary-table files in this repository are byte
copies of a workflow result that lives somewhere else under `results/current/`.
Nothing writes the copy: it is promoted by hand. A re-run therefore refreshes one
side of the pair and leaves the other behind, and the submission export -- which
copies tracked files byte for byte and is right to -- ships the stale one.

That has now happened twice, to two different tables, from the same 22 December
deduplication re-run:

* Table S29's `TableS15_zonation_network_validation_scores.csv`, caught on
  23 December (`docs/provenance/table_s29_refresh_20261223.md`); all 865 scores
  differed and 122 changed sign.
* Table S18's `TableS9_global_knockdown_ULM.csv`, caught on 25 December
  (`docs/provenance/table_s18_refresh_20261225.md`) only after it had been
  exported for submission; all 3,800 shared scores differed, 376 changed sign,
  and the on-target Cyp2d9 score flipped from -0.4605 to +0.5145.

This test is the guard. It fails on the evening of the re-run, not at the next
export. Adding a pair here is cheap; `export_manifest.csv` lists every tracked
file the submission export reads, so a new copy is easy to spot.
"""

import csv
import hashlib
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S01 = "results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis"
S03 = "results/current/03_gonadal_sex_biased_regulatory_circuitry"
S05 = "results/current/05_sex_polarised_zonation_gene_lipid_interactions"

# (table, the workflow result that is the source, the promoted supplementary copy)
PAIRS = (
    ("S2",
     f"{S01}/lipidomic/gdxhr_t_table.csv",
     f"{S01}/supplementary_tables/TableS2_GDX_lipids.csv"),
    ("S16a",
     f"{S03}/mofa/networks/hepatocyte_TF_gene_lipid_network_full_SIF.csv",
     f"{S03}/supplementary_tables/TableS8_sparse_gene_lipid_TF_edges.csv"),
    ("S18b",
     f"{S03}/in_vitro_validation/global_network_validation_scores.csv",
     f"{S03}/supplementary_tables/TableS9_global_knockdown_ULM.csv"),
    ("S29",
     f"{S05}/fcg07/zonation_network_validation_scores.csv",
     f"{S05}/supplementary_tables/TableS15_zonation_network_validation_scores.csv"),
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class SupplementaryTableCopiesTest(unittest.TestCase):
    def test_every_promoted_copy_matches_its_workflow_result(self):
        behind = []
        for table, source, copy in PAIRS:
            s, c = ROOT / source, ROOT / copy
            self.assertTrue(s.is_file(), f"{table}: source missing, {source}")
            self.assertTrue(c.is_file(), f"{table}: promoted copy missing, {copy}")
            if sha(s) != sha(c):
                behind.append(f"Table {table}: {copy} no longer matches {source}")
        self.assertEqual(
            behind, [],
            "a promoted supplementary table has fallen behind the result it copies. "
            "Copy the source over the copy, update its row in "
            "docs/provenance/result_layout_20261120.csv, and record what moved, as "
            "docs/provenance/table_s18_refresh_20261225.md does. " + "; ".join(behind))

    def test_table_s30_lists_exactly_the_indexed_panels(self):
        # Figure S12B was added to the index on 25 December 2026 and Table S30 was not
        # regenerated, so its own assertion never ran and the published map lacked the panel.
        index = json.loads((ROOT / "docs/manuscript_index.json").read_text(encoding="utf-8"))
        indexed = {(f"Figure {figure}", letter) for figure, letters in index["figures"].items() for letter in letters}
        with (ROOT / S01 / "supplementary_tables/TableS30.csv").open(encoding="utf-8", newline="") as stream:
            listed = [(row["Figure"], row["Panel"]) for row in csv.DictReader(stream)
                      if row["Figure"].startswith("Figure ")]
        self.assertEqual(len(listed), len(set(listed)), "Table S30 lists a panel twice")
        self.assertEqual(set(listed), indexed, "Rerun scripts/workflows/30_table_s30.py")

    def test_table_s30_part_a_places_every_indexed_panel_under_a_dataset_of_one_cohort(self):
        # Part (a) is cohort -> dataset -> panels. The workflow asserts
        # this when it runs; the test holds the promoted copy to the index between runs.
        index = json.loads((ROOT / "docs/manuscript_index.json").read_text(encoding="utf-8"))
        indexed = {(figure, letter) for figure, letters in index["figures"].items() for letter in letters}
        with (ROOT / S01 / "supplementary_tables/TableS30_cohort_dataset_panels.csv").open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        placed = set()
        for row in rows:
            for column, supplementary in (("Main-figure panels", False), ("Supplementary-figure panels", True)):
                for chunk in filter(None, row[column].split("; ")):
                    figure, letters = re.fullmatch(r"(S?\d+)([A-Z].*)", chunk).groups()
                    self.assertEqual(figure.startswith("S"), supplementary, f"{chunk} is in the wrong column")
                    for run in letters.split(", "):
                        first, last = run[0], run[-1]
                        self.assertIn(len(run), (1, 3), f"cannot read the panel run {run!r} of {chunk}")
                        placed |= {(figure, chr(code)) for code in range(ord(first), ord(last) + 1)}
            self.assertTrue(row["Main-figure panels"] or row["Supplementary-figure panels"], f"{row['Dataset']} of {row['Cohort']} has no panel")
        self.assertEqual(placed, indexed, "Rerun scripts/workflows/30_table_s30.py")
        datasets = [(row["Cohort"], row["Dataset"]) for row in rows]
        self.assertEqual(len(datasets), len(set(datasets)), "a dataset is listed twice under one cohort")
        described = {}
        for row in rows:  # the cohort cells repeat on every dataset row of that cohort, and must agree
            cells = tuple(row[c] for c in ("Origin", "Strain or source", "Design and groups", "Animals or donors (n)"))
            self.assertEqual(described.setdefault(row["Cohort"], cells), cells, f"{row['Cohort']} is described in two ways")


if __name__ == "__main__":
    unittest.main()
