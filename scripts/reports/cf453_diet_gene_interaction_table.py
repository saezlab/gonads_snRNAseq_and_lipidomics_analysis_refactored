#!/usr/bin/env python3
"""Table S33: the per-gene diet x sex, diet x zone and diet x sex x zone
interactions of the chronic Western diet cohort (CF453), re-exported from the
saved Workflow 15 fit.

Run from the repository root, after Workflow 15:
    python3 -I scripts/reports/cf453_diet_gene_interaction_table.py --output=FRESH_DIRECTORY

Nothing is refitted. The estimates, standard errors, t statistics, p values,
confidence limits and BH q values are copied verbatim, as text, from
results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables/overview.csv,
so no digit is lost or changed. The script's work is to say what each contrast
is, to check that claim against the saved weight matrix, and to order the rows.

What the saved fit does and does not contain. It holds exactly the three
primary interaction contrasts of the Workflow 15 plan, which share one
Benjamini-Hochberg family over all genes x these three contrasts. It holds no
within-sex Western-diet-versus-standard-diet gene contrast, and no such gene
contrast exists anywhere in results/current (Workflow 47 plan, section 2.1).
Every row of this table is therefore an interaction: a statement about how one
difference changes with diet, never about induction within one sex.

Outputs, in a fresh --output directory (the promoted copy lives beside the fit,
in .../cf453_direct_diet/tables/):
TableS33_cf453_diet_gene_interactions.csv (one row per gene and contrast),
TableS33_contrast_definitions.csv (what each contrast is and what a positive
effect means) and TableS33_contrast_weights.csv (the eight-cell weight matrix
that defines them, copied from the fit and checked against those definitions).

Standard library only.
"""
import argparse
import csv
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
FIT = "results/current/06_western_diet_and_gene_lipid_circuitry/cf453_direct_diet/tables"
OVERVIEW = os.path.join(FIT, "overview.csv")
WEIGHTS = os.path.join(FIT, "primary_contrasts.csv")
FAMILY = "primary_direct_diet"

# Workflow 15 plan, "Inputs and model": positive sex is male minus female, positive zone is
# periportal minus pericentral, diet is Western minus standard. DS_z is the Western-minus-standard
# change in the male-minus-female difference within zone z; DZ_s is the Western-minus-standard
# change in the periportal-minus-pericentral difference within sex s.
DEFINITION = {
    "diet_sex": (
        "(DS_PC + DS_PP)/2",
        "diet x sex, averaged over the two zones",
        "the Western-minus-standard diet change is more positive in males than in females",
    ),
    "diet_zone": (
        "(DZ_female + DZ_male)/2",
        "diet x zone, averaged over the two sexes",
        "the Western-minus-standard diet change is more positive periportally than pericentrally",
    ),
    "diet_sex_zone": (
        "DS_PP - DS_PC = DZ_male - DZ_female",
        "diet x sex x zone",
        "the diet x sex interaction is more positive periportally than pericentrally",
    ),
}
ORDER = ["diet_sex", "diet_zone", "diet_sex_zone"]


def expected_weights():
    """The three contrasts written out over the eight sex x diet x zone cells."""
    sign = {"male": 1.0, "female": -1.0, "WD": 1.0, "SD": -1.0, "PP": 1.0, "PC": -1.0}
    cells = {}
    for sex in ("female", "male"):
        for diet in ("SD", "WD"):
            for zone in ("PC", "PP"):
                s, d, z = sign[sex], sign[diet], sign[zone]
                cells[f"{sex}_{diet}_{zone}"] = {
                    "diet_sex": s * d / 2.0,      # mean over zones of (M-F on WD) - (M-F on SD)
                    "diet_zone": z * d / 2.0,     # mean over sexes of (PP-PC on WD) - (PP-PC on SD)
                    "diet_sex_zone": s * d * z,   # DS_PP - DS_PC
                }
    return cells


def read_csv(path):
    with open(os.path.join(ROOT, path), newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def check_weights():
    saved = {row["cell"]: row for row in read_csv(WEIGHTS)}
    wanted = expected_weights()
    assert set(saved) == set(wanted), ("Saved contrast cells are not the eight expected cells", sorted(saved))
    for cell, weights in wanted.items():
        for contrast, weight in weights.items():
            assert float(saved[cell][contrast]) == weight, (
                "The saved weight matrix no longer matches the contrast definitions printed in this "
                "table; re-read the Workflow 15 plan before republishing", cell, contrast,
                saved[cell][contrast], weight)
    return saved


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    out = os.path.abspath(args.output)
    for protected in ("results/current", "results/figure_panels", "data", "scripts", "docs"):
        guarded = os.path.join(ROOT, protected)
        if out == guarded or out.startswith(guarded + os.sep):
            sys.exit(f"Refusing to write under {protected}; choose a fresh directory and promote by copy.")
    if os.path.exists(out):
        sys.exit(f"Choose a fresh output directory: {args.output}")

    saved_weights = check_weights()
    rows = read_csv(OVERVIEW)
    contrasts = {row["contrast"] for row in rows}
    assert contrasts == set(ORDER), (
        "The saved fit no longer holds exactly the three primary interaction contrasts", sorted(contrasts))
    assert {row["family"] for row in rows} == {FAMILY}, "Rows outside the primary BH family"
    genes = {row["gene"] for row in rows}
    assert len(rows) == len(genes) * len(ORDER), "The saved fit is not one row per gene and contrast"

    rows.sort(key=lambda row: (ORDER.index(row["contrast"]), float(row["q"]), float(row["p"]), row["gene"]))
    os.makedirs(out)
    numbers = ("effect", "se", "t", "p", "low", "high", "q")
    header = ["gene", "contrast", "contrast_formula", "effect_natural_log", "se", "t", "p",
              "ci_low", "ci_high", "bh_family", "q"]
    with open(os.path.join(out, "TableS33_cf453_diet_gene_interactions.csv"), "w", newline="",
              encoding="utf-8") as handle:
        writer = csv.writer(handle, quoting=csv.QUOTE_MINIMAL, lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            assert all(row[key] not in ("", "NA", "NaN") for key in numbers), ("Missing estimate", row["gene"])
            writer.writerow([row["gene"], row["contrast"], DEFINITION[row["contrast"]][0], row["effect"],
                             row["se"], row["t"], row["p"], row["low"], row["high"], row["family"], row["q"]])
    with open(os.path.join(out, "TableS33_contrast_definitions.csv"), "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, quoting=csv.QUOTE_MINIMAL, lineterminator="\n")
        writer.writerow(["contrast", "formula", "what_it_is", "a_positive_effect_means",
                         "genes_tested", "genes_at_bh_q_at_most_0.05"])
        for key in ORDER:
            formula, what, positive = DEFINITION[key]
            writer.writerow([key, formula, what, positive, len(genes),
                             sum(1 for row in rows if row["contrast"] == key and float(row["q"]) <= 0.05)])
    with open(os.path.join(out, "TableS33_contrast_weights.csv"), "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, quoting=csv.QUOTE_MINIMAL, lineterminator="\n")
        writer.writerow(["cell", "sex", "diet", "zone"] + ORDER)
        for cell in sorted(saved_weights):
            sex, diet, zone = cell.split("_")
            writer.writerow([cell, sex, diet, zone] + [saved_weights[cell][key] for key in ORDER])

    significant = {key: sum(1 for row in rows if row["contrast"] == key and float(row["q"]) <= 0.05)
                   for key in ORDER}
    print(f"{len(genes)} genes x {len(ORDER)} contrasts = {len(rows)} tests in one BH family "
          f"({FAMILY}); q <= 0.05: " + ", ".join(f"{key} {significant[key]}" for key in ORDER))
    print("Effects are natural-log normalized expression differences, not log2 fold changes "
          "(Workflow 15 plan). No within-sex diet contrast exists in the saved fit.")


if __name__ == "__main__":
    main()
