#!/usr/bin/env python3
"""Workflow 58: the plasma steroid LC-MS/MS workbooks, turned into tracked tables.

Six workbooks from the EMBL Metabolomics Core sit in
``data/metabolomics/plasma_steroids_lcms/raw``. This is the only script that reads them,
and every steroid number in the manuscript, the reviewer responses and Workflow 59 comes
from the two tables it writes. Nothing else parses an .xlsx.

WHAT EACH WORKBOOK IS. One sheet per analyte, plus ``Info`` (the LC-MS protocol),
``Internal Standards`` (the isotope-labelled standard's peak area per sample) and, in the
2023-05-21 book, ``Sequence`` (the injection order). A sheet's header row carries
``Sample``, ``Area`` and ``Area Ratio``, and -- only where the run was calibrated --
``Calculated Concentration``. ``n.d.`` means the peak was not detected; the workbooks give
NO numeric limit of detection anywhere, which is why Workflow 59 has to infer one.

    20230521_James_Steroids_Plasma_1.xlsx      FCG plasma, run 1. Androstenedione,
                                               corticosterone, DHT, progesterone,
                                               hydroxyprogesterone, testosterone.
    20230521_James_Steroids_Plasma_1_JC.xlsx   THE SAME RUN, re-saved. The two files are
                                               compared cell by cell here and every value
                                               of all nine sheets agrees; only the
                                               formatting differs. The "_JC" copy is the
                                               one used, and the unsuffixed original is
                                               kept so that the claim can be rechecked.
    20230525_James_Steroids_Plasma_2_JC.xlsx   FCG plasma, run 2: the same animals, adding
                                               estradiol, estrone and estriol.
    20231124_James_Steroids_Plasma_JC.xlsx     CF453, the standard/Western-diet cohort.
    20240716_EMBL_James_Steroids_Plasma.xlsx   CF459. That cohort left the paper on
                                               22 December 2026; extracted for the record,
                                               not analysed anywhere.
    20250727_EMBL_James_Steroids_Plasma_JPC.xlsx  CSB177, the gonadectomy / hormone
                                               replacement cohort (GDXHR), 44 animals.

Only ONE unsuffixed/suffixed pair exists (2023-05-21); the other four workbooks were
delivered in a single version each, so there is nothing to compare them against and this
script says so rather than implying a check it did not make.

THE GDXHR RUN HAS NO EXTERNAL CALIBRATION. Its sheets carry no Calculated Concentration
column at all, so every GDXHR value is a PEAK-AREA RATIO to the isotope-labelled internal
standard. Area ratios are comparable within that cohort and are NOT concentrations: they
must never be quoted in ng/mL, and they must never be compared in absolute terms with the
FCG or CF453 runs, which are calibrated. The per-analyte basis is recorded in the
inventory table so that no consumer has to remember this.

HYDROXYPROGESTERONE IS EMPTY IN EVERY WORKBOOK -- no animal, no run, has a value. It was
never measured in practice, whatever the sheet's presence suggests. It is kept in the long
table, fully censored, so that its absence is visible rather than silently dropped.

Outputs, both tracked:
  data/metabolomics/plasma_steroids_lcms/steroids_per_mouse_long.csv
      one row per animal x analyte across all five cohorts: value, the basis it is on,
      and whether it was a non-detect.
  data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv
      the GDXHR rows with what a censored analysis needs and the long table cannot carry:
      the raw peak area, the internal standard's peak area, the per-analyte detection
      limit in AREA units (the lowest detected area, an upper bound on the true limit) and
      the resulting per-animal limit in ratio units. Joined to the cohort roster, so the
      arm, the sex and the recorded pump status travel with every row.
  data/metabolomics/plasma_steroids_lcms/plasma_steroid_workbooks.csv
      the inventory: workbook, cohort, sheet, value basis, QC coefficient of variation,
      detected counts, sha256.

Run from the repository root:
    python3 scripts/workflows/58_plasma_steroid_extraction.py
    python3 scripts/workflows/58_plasma_steroid_extraction.py --check
``--check`` rebuilds everything in memory and fails if a tracked table would change, which
is what the test and CI use. See docs/workflow_plans/58_plasma_steroid_extraction.md.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
import re
import sys
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/metabolomics/plasma_steroids_lcms/raw"
OUT = ROOT / "data/metabolomics/plasma_steroids_lcms"
ROSTER = ROOT / "data/cohorts/gdx_hormone_replacement/gdx_hormone_roster_44mice_pump_status.csv"

# cohort, file, the sample-name pattern that marks a real animal (everything else on the
# sheet is a blank, a QC or a calibrant), and whether this file is the one used.
WORKBOOKS = [
    ("FCG", "20230521_James_Steroids_Plasma_1_JC.xlsx", r"^(\d{1,2}|M\d)$", True),
    ("FCG", "20230521_James_Steroids_Plasma_1.xlsx", r"^(\d{1,2}|M\d)$", False),
    ("FCG", "20230525_James_Steroids_Plasma_2_JC.xlsx", r"^(\d{1,2}|M\d)$", True),
    ("CF453", "20231124_James_Steroids_Plasma_JC.xlsx", r"^CF453-\d+$", True),
    ("CF459", "20240716_EMBL_James_Steroids_Plasma.xlsx", r"^CF459-\d+$", True),
    ("GDXHR", "20250727_EMBL_James_Steroids_Plasma_JPC.xlsx", r"^CSB177_\d+$", True),
]
# The 2023-05-21 pair: the used copy first, then the one it must equal.
DUPLICATE_PAIR = ("20230521_James_Steroids_Plasma_1_JC.xlsx", "20230521_James_Steroids_Plasma_1.xlsx")
GDXHR_WORKBOOK = "20250727_EMBL_James_Steroids_Plasma_JPC.xlsx"
NON_ANALYTE_SHEETS = {"Info", "Sequence", "Internal Standards"}
# Everything the workbooks use to mean "no usable value". An empty cell means the same.
# "< 0" appears once, in the 2023-05-25 estriol sheet: a calibrated concentration that came
# out below zero, i.e. below the lowest standard. It is a non-detect, not a measurement.
NOT_DETECTED = {"n.d.", "n.d", "N/A", "#VALUE!", "n.a.", "nd", "", "< 0", "<0"}
ANALYTE_ORDER = ["Androstenedione", "Corticosterone", "DHT", "Testosterone", "Progesterone",
                 "Hydroxyprogesterone", "Estradiol", "Estrone", "Estriol"]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def grid(sheet) -> list[list]:
    return [list(row) for row in sheet.iter_rows(values_only=True)]


def header_row(rows: list[list]) -> int | None:
    for index, row in enumerate(rows[:8]):
        if any(isinstance(v, str) and v.strip() == "Sample" for v in row):
            return index
    return None


def column(header: list[str], name: str) -> int | None:
    for index, value in enumerate(header):
        if value.lower().startswith(name.lower()):
            return index
    return None


def qc_cv(rows: list[list]) -> tuple[float | None, float | None]:
    """The "CV in QCs [%]" block: its label, then a sub-header row, then the values."""
    for index, row in enumerate(rows):
        if not any(isinstance(v, str) and v.strip().startswith("CV in QCs") for v in row):
            continue
        sub = rows[index + 1] if index + 1 < len(rows) else []
        values = rows[index + 2] if index + 2 < len(rows) else []
        area = ratio = None
        for position, label in enumerate(sub):
            if not isinstance(label, str) or position >= len(values):
                continue
            value = values[position]
            if not isinstance(value, (int, float)):
                continue
            if label.strip() == "Area":
                area = float(value)
            elif label.strip() == "Area Ratio":
                ratio = float(value)
        return area, ratio
    return None, None


def numeric(value) -> float | None:
    """A cell is a measurement only if it is a finite number; everything else is a non-detect."""
    if isinstance(value, (int, float)) and not isinstance(value, bool) and not math.isnan(value):
        return float(value)
    return None


def internal_standards(book) -> dict[str, dict[str, float]]:
    if "Internal Standards" not in book.sheetnames:
        return {}
    rows = grid(book["Internal Standards"])
    names = [v for v in rows[0][2:8] if isinstance(v, str)]
    out: dict[str, dict[str, float]] = {}
    for row in rows[2:]:
        if not isinstance(row[0], str):
            continue
        out[row[0].strip()] = {names[i]: numeric(row[2 + i]) for i in range(len(names))}
    return out


def standard_of(rows: list[list]) -> str | None:
    """The analyte's own internal standard, named in column A under "Internal Standard"."""
    first = [row[0] if row else None for row in rows]
    for index, value in enumerate(first):
        if value == "Internal Standard" and index + 1 < len(first):
            return first[index + 1]
    return None


def sequence_genotypes(book, cohort: str) -> dict[str, str]:
    """The FCG workbook's own genotype per sample, from its ``Sequence`` sheet.

    This is the label the assay was run under (XXF / XYF / XXM / XYM, F = ovaries,
    M = testes). Workflow 59 checks it against the repository's ``gonadal_type`` rather
    than trusting either on its own.
    """
    # Only the FCG books label a Four Core Genotypes genotype here; other cohorts' Sequence
    # sheets carry something else in that column and must not be read as one.
    if cohort != "FCG" or "Sequence" not in book.sheetnames:
        return {}
    out = {}
    for row in book["Sequence"].iter_rows(min_row=2, values_only=True):
        if row[1] is not None and row[2] is not None:
            out[str(row[1]).strip()] = str(row[2]).strip()
    return out


def read_workbook(cohort: str, filename: str, pattern: str, used: bool):
    book = openpyxl.load_workbook(RAW / filename, data_only=True)
    standards = internal_standards(book)
    genotypes = sequence_genotypes(book, cohort)
    measurements, inventory = [], []
    for sheet in book.worksheets:
        if sheet.title in NON_ANALYTE_SHEETS:
            continue
        rows = grid(sheet)
        head = header_row(rows)
        if head is None:
            raise SystemExit(f"{filename}/{sheet.title}: no header row carrying 'Sample'")
        header = [str(v).strip() if v is not None else "" for v in rows[head]]
        sample_col = column(header, "Sample")
        concentration_col = column(header, "Calculated Concentration")
        ratio_col = column(header, "Area Ratio")
        area_col = column(header, "Area")
        value_col, basis = ((concentration_col, "calculated_concentration_ng_per_mL")
                            if concentration_col is not None else (ratio_col, "area_ratio"))
        if value_col is None:
            raise SystemExit(f"{filename}/{sheet.title}: neither a concentration nor an area ratio")
        cv_area, cv_ratio = qc_cv(rows)
        standard = standard_of(rows)
        n = detected = 0
        for row in rows[head + 1:]:
            if sample_col >= len(row) or row[sample_col] is None:
                continue
            sample = str(row[sample_col]).strip()
            if not re.match(pattern, sample):
                continue
            raw_value = row[value_col] if value_col < len(row) else None
            value = numeric(raw_value)
            if isinstance(raw_value, str) and raw_value.strip() not in NOT_DETECTED:
                raise SystemExit(f"{filename}/{sheet.title}/{sample}: unexpected text {raw_value!r}")
            n += 1
            detected += value is not None
            measurements.append({
                "cohort": cohort, "workbook": filename, "sample": sample,
                "analyte": sheet.title, "value": value, "basis": basis,
                "censored": value is None, "workbook_genotype": genotypes.get(sample, ""),
                "area": numeric(row[area_col]) if area_col is not None and area_col < len(row) else None,
                "area_ratio": numeric(row[ratio_col]) if ratio_col is not None and ratio_col < len(row) else None,
                "internal_standard": standard,
                "internal_standard_area": standards.get(sample, {}).get(standard),
            })
        inventory.append({
            "cohort": cohort, "workbook": filename, "used": used, "analyte": sheet.title,
            "value_basis": basis, "internal_standard": standard, "n_animals": n,
            "n_detected": detected, "qc_cv_area_percent": cv_area, "qc_cv_ratio_percent": cv_ratio,
            "workbook_sha256": sha256(RAW / filename),
        })
    return measurements, inventory


def compare_duplicate() -> str:
    """Cell-by-cell equality of the 2023-05-21 pair. Reported, never assumed."""
    used, other = (openpyxl.load_workbook(RAW / name, data_only=True) for name in DUPLICATE_PAIR)
    if used.sheetnames != other.sheetnames:
        return f"DIFFERENT: sheet names {used.sheetnames} vs {other.sheetnames}"
    differences = 0
    cells = 0
    for name in used.sheetnames:
        a, b = grid(used[name]), grid(other[name])
        for row_a, row_b in zip(a, b):
            for value_a, value_b in zip(row_a, row_b):
                cells += 1
                if value_a != value_b:
                    differences += 1
        differences += abs(len(a) - len(b))
    return (f"identical in {cells} compared cells across {len(used.sheetnames)} sheets"
            if differences == 0 else f"DIFFERENT: {differences} cells")


def gdxhr_table(measurements: list[dict]) -> list[dict]:
    roster = {}
    with ROSTER.open(newline="") as handle:
        for row in csv.DictReader(handle):
            number = int(row["sequencing_name"].split("_")[-1])
            roster[f"CSB177_{number:02d}"] = row
    rows = [m for m in measurements if m["workbook"] == GDXHR_WORKBOOK]
    if any(m["basis"] != "area_ratio" for m in rows):
        raise SystemExit("The GDXHR run is uncalibrated; a concentration column has appeared")
    # The workbooks report no limit of detection. The lowest detected peak AREA is taken as
    # the limit, which is an upper bound on the true one; because the analysed quantity is a
    # ratio to the internal standard, each animal's limit in ratio units is its own.
    limits: dict[str, float] = {}
    for m in rows:
        if m["area"] is not None:
            limits[m["analyte"]] = min(limits.get(m["analyte"], m["area"]), m["area"])
    out = []
    for m in rows:
        entry = roster.get(m["sample"])
        if entry is None:
            raise SystemExit(f"{m['sample']} is not in the GDXHR roster")
        arm = entry["group"]
        limit = limits[m["analyte"]]
        out.append({
            "sample": m["sample"], "sequencing_name": entry["sequencing_name"], "arm": arm,
            "sex": "male" if arm[0] == "m" else "female",
            "gonad_status": "sham" if arm[2] == "s" else "gonadectomised",
            "pump": {"v": "vehicle", "t": "testosterone", "e": "estradiol"}[arm[4]],
            "pump_status": entry["pump_status"], "used_in_S8CD": entry["used_in_S8CD"],
            "hormone": m["analyte"], "internal_standard": m["internal_standard"],
            "area": m["area"], "internal_standard_area": m["internal_standard_area"],
            "ratio": m["area_ratio"], "censored": m["censored"],
            "detection_limit_area": limit,
            "detection_limit_area_ratio": (limit / m["internal_standard_area"]
                                           if m["internal_standard_area"] else None),
        })
    out.sort(key=lambda r: (ANALYTE_ORDER.index(r["hormone"]), r["arm"], r["sample"]))
    return out


def cell(value):
    """Booleans are written TRUE/FALSE, as the repository's other tracked tables do, so that
    R reads them as logical and not as text."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    return value


def as_csv(rows: list[dict], fields: list[str]) -> str:
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: cell(row.get(k)) for k in fields})
    return buffer.getvalue()


def build() -> dict[str, str]:
    measurements: list[dict] = []
    inventory: list[dict] = []
    for cohort, filename, pattern, used in WORKBOOKS:
        m, i = read_workbook(cohort, filename, pattern, used)
        inventory.extend(i)
        if used:
            measurements.extend(m)
    long_fields = ["cohort", "workbook", "sample", "workbook_genotype", "analyte", "value",
                   "basis", "censored"]
    gdxhr_fields = ["sample", "sequencing_name", "arm", "sex", "gonad_status", "pump",
                    "pump_status", "used_in_S8CD", "hormone", "internal_standard", "area",
                    "internal_standard_area", "ratio", "censored", "detection_limit_area",
                    "detection_limit_area_ratio"]
    inventory_fields = ["cohort", "workbook", "used", "analyte", "value_basis",
                        "internal_standard", "n_animals", "n_detected", "qc_cv_area_percent",
                        "qc_cv_ratio_percent", "workbook_sha256"]
    # Only the 2023-05-21 workbook has a Sequence sheet; the 2023-05-25 re-run of the same
    # animals has none, so its rows take the genotype of the same animal label.
    known = {r["sample"]: r["workbook_genotype"] for r in measurements
             if r["cohort"] == "FCG" and r["workbook_genotype"]}
    for r in measurements:
        if r["cohort"] == "FCG" and not r["workbook_genotype"]:
            r["workbook_genotype"] = known.get(r["sample"], "")
    measurements.sort(key=lambda r: (r["cohort"], r["sample"], r["analyte"]))
    return {
        "steroids_per_mouse_long.csv": as_csv(measurements, long_fields),
        "gdxhr_steroids_area_ratio.csv": as_csv(gdxhr_table(measurements), gdxhr_fields),
        "plasma_steroid_workbooks.csv": as_csv(inventory, inventory_fields),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true",
                        help="rebuild in memory and fail if a tracked table would change")
    args = parser.parse_args(argv)
    tables = build()
    print("2023-05-21 pair:", compare_duplicate())
    changed = []
    for name, text in tables.items():
        path = OUT / name
        if args.check:
            if not path.exists() or path.read_text() != text:
                changed.append(name)
        else:
            path.write_text(text)
        print(f"{name}: {text.count(chr(10)) - 1} rows")
    if args.check and changed:
        print("These tracked tables are out of date: " + ", ".join(changed), file=sys.stderr)
        return 1
    print("checked, unchanged" if args.check else f"wrote {len(tables)} tables to {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
