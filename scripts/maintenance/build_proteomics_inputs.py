#!/usr/bin/env python3
"""Build the two tables of data/proteomics/ from the proteomics facility's result files.

    python3 -I scripts/maintenance/build_proteomics_inputs.py --p3225=FOLDER --p4562=FOLDER [--output=FOLDER]

--p3225  folder with P3225_fractionated_protein.tsv and metadata.csv (TMT, 12 wild-type mice)
--p4562  folder with P4562_QuantUMS_PGlevel1_filtered_report_uniqueGenes_maxLFQ_matrix.tsv, metadata.csv
         and data_analysis_results_V1/Limma_results_V1.csv (DIA, 32 mice of the Cyp2c38 hetKO cohort)

Both folders are part of the PRIDE submission. Without --output the new tables are compared with the
committed ones and nothing is written. The values are copied as text, without rounding.

P4562 columns carry group and replicate numbers. Within a group the replicates follow the mouse
numbers of data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv; the facility named the third and
fourth male hetKO samples REP3 and REP3_2 (Cyp-11 and Cyp-12).
"""
import argparse
import csv
import io
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SAMPLES = ROOT / "data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv"
MATRIX = "P4562_QuantUMS_PGlevel1_filtered_report_uniqueGenes_maxLFQ_matrix.tsv"


def read(path, delimiter=","):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def text(header, rows):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return out.getvalue()


def wild_type(folder):
    names = {row["col.name"]: row["ID"] for row in read(folder / "metadata.csv")}
    rows = read(folder / "P3225_fractionated_protein.tsv", "\t")
    channels = [c for c in rows[0] if c.startswith("channel_")]
    if len(names) != 12 or not set(names) <= set(channels):
        sys.exit("P3225: metadata.csv does not name 12 channels of the protein table.")
    columns = {"protein": "Protein", "protein_id": "Protein ID", "gene": "Gene", "description": "Protein Description",
               "total_peptides": "Total Peptides", "unique_peptides": "Unique Peptides", "razor_peptides": "Razor Peptides"}
    columns.update({names.get(c, c.replace("channel_", "no_sample_")): c for c in channels})
    return text(columns, [[row[c] for c in columns.values()] for row in rows])


def hetko(folder):
    mice = sorted(read(SAMPLES), key=lambda r: int(r["mouse_id"].split("-")[1]))
    rows = read(folder / MATRIX, "\t")
    named = {}
    for group in ("Female_KO", "Female_WT", "Male_KO", "Male_WT"):
        columns = [c for c in rows[0] if c.startswith(f"Intensity_{group}_REP")]
        members = [m["sample_id"] for m in mice if m["group"] == group[0] + group[-3:]]
        if len(columns) != len(members):
            sys.exit(f"P4562: {len(columns)} columns for {len(members)} mice of {group}.")
        named.update(zip(members, columns))
    listed = {row["col.name"] for row in read(folder / "metadata.csv")}
    if listed != set(named.values()):
        sys.exit("P4562: metadata.csv and the matrix name different samples.")
    contrasts = {"female_KO_vs_WT": "Female_KO - Female_WT", "male_KO_vs_WT": "Male_KO - Male_WT"}
    fits = {(r["comparison"], r["Gene"], r["Protein.ID"]): r for r in read(folder / "data_analysis_results_V1/Limma_results_V1.csv")}
    header = ["gene", "protein_id", "description", "total_peptides", "unique_peptides", "razor_peptides"]
    header += [f"{name}_{value}" for name in contrasts for value in ("log2FC", "p", "fdr")] + [m["sample_id"] for m in mice]
    table = []
    for row in rows:
        values = [row[c] for c in ("Gene", "Protein.ID", "Protein.Description", "Total.Peptides", "Unique.Peptides", "Razor.Peptides")]
        for comparison in contrasts.values():
            fit = fits.get((comparison, row["Gene"], row["Protein.ID"]), {})
            values += [fit.get(c, "") for c in ("logFC", "pvalue", "fdr")]
        table.append(values + [row[named[m["sample_id"]]] for m in mice])
    return text(header, table)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--p3225", type=Path, required=True)
    parser.add_argument("--p4562", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    tables = {"wt_liver_proteomics.csv": wild_type(args.p3225), "cyp2c38ko_liver_proteomics.csv": hetko(args.p4562)}
    different = 0
    for name, content in tables.items():
        if args.output:
            args.output.mkdir(parents=True, exist_ok=True)
            (args.output / name).write_text(content, encoding="utf-8")
        same = (ROOT / "data/proteomics" / name).read_text(encoding="utf-8") == content
        different += not same
        print(f"{name}: {content.count(chr(10)) - 1} rows, {'identical to' if same else 'DIFFERS FROM'} the committed table")
    return int(different > 0)


if __name__ == "__main__":
    raise SystemExit(main())
