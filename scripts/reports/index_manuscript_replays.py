#!/usr/bin/env python3
"""Index completed manuscript panel and table runs without copying the outputs."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile
from urllib.parse import quote

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "maintenance"))
from repository_paths import panel_formats  # noqa: E402


ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / "results/runs"
INDEX = ROOT / "results/current_panels.md"
WORKFLOWS = ROOT / "docs/WORKFLOW_REFERENCE.md"
FIGURE = re.compile(r"Figure(S?\d+[A-Z])(?:_.*)?")
TABLE = re.compile(r"(TableS\d+)([a-z])?(?:_.*)?")
FORMATS = {".pdf", ".svg", ".png"}  # recognised in older runs; panel_formats() says which are kept
# Runs of Workflows 07, 24, 26 and later write their input hashes to
# input_provenance.csv (path, sha256) and their tables to tables/. Runs that
# use the input_sha256.csv ledger keep the supplementary_tables/ layout.
LEDGERS = ("input_sha256.csv", "input_provenance.csv")


def input_ledger(run):
    """The run's input-hash ledger; it must list a SHA-256 for every input."""
    for name in LEDGERS:
        path = run / name
        if path.is_file():
            with path.open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            if not rows or any(not row.get("path") or not re.fullmatch(r"[0-9a-f]{64}", row.get("sha256") or "")
                               for row in rows):
                raise ValueError(f"Input provenance without a SHA-256 per input: {path}")
            return path
    raise ValueError(f"Missing completed replay or input provenance in {run}")


def table_directories(run):
    return ("supplementary_tables",) if (run / "input_sha256.csv").is_file() else ("tables",)


def replay_entries(spec):
    entries = {}
    for entry in spec["entries"]:
        components = entry.get("replay_components")
        if components:
            parent, = entry["refs"]
            entries.update({ref: dict(entry, **component, parent_table=parent)
                            for ref, component in components.items()})
        else:
            entries.update({ref: entry for ref in entry["refs"]})
    return entries


def replay_reference(path, entries, table_dirs=("supplementary_tables",)):
    figure = FIGURE.fullmatch(path.stem)
    if figure and ((path.parent.name == "panels" and path.suffix in FORMATS)
                   or (path.parent.name == "source_data" and path.suffix == ".csv")):
        return "Fig" + figure[1]
    table = TABLE.fullmatch(path.stem)
    if table and path.parent.name in table_dirs and path.suffix == ".csv":
        component = table[1] + (table[2] or "")
        # Components exported by different workflows are told apart by file name.
        named = [ref for ref, entry in entries.items() if entry.get("parent_table") == table[1]
                 and entry.get("replay_file") and path.stem.startswith(entry["replay_file"])]
        if len(named) == 1:
            return named[0]
        return component if component in entries else table[1]
    return None


def read_replays(entries, runs):
    assets = {}
    for producer, run in runs:
        if not run.is_dir():
            raise ValueError(f"Missing completed replay or input provenance in {run}")
        input_ledger(run)
        for path in sorted(run.rglob("*")):
            ref = replay_reference(path, entries, table_directories(run))
            if ref is None or path.suffix in FORMATS and path.suffix[1:] not in panel_formats(ref):
                continue
            if ref not in entries or entries[ref]["producer"] != producer:
                raise ValueError(f"{path} is not assigned to {producer} in the manuscript index")
            root, files = assets.setdefault(ref, (run, []))
            if root != run or not path.is_file() or not path.stat().st_size:
                raise ValueError(f"Ambiguous, missing or empty replay artifact for {ref}: {path}")
            files.append(path)
    if set(entries) - assets.keys():
        raise ValueError("Missing replay output for " + ", ".join(ref for ref in entries if ref not in assets))
    for ref, (_, files) in assets.items():
        if ref.startswith("Fig"):
            graphics = [p.suffix[1:] for p in files if p.suffix in FORMATS]
            if sorted(graphics) != sorted(panel_formats(ref)):
                raise ValueError(f"Expected one file per format for {ref}: {sorted(panel_formats(ref))}")
            if not any(p.suffix == ".csv" for p in files) and not entries[ref].get("replay_source_tables"):
                raise ValueError(f"Missing source data for {ref}")
        for source in entries[ref].get("replay_source_tables", []):
            if source not in assets:
                raise ValueError(f"Missing source table {source} for {ref}")
    return assets


def write_index(destination, staging, spec, entries, assets, runs):
    def link(label, path, fragment=""):
        return f"[{label}]({quote(os.path.relpath(path, destination))}{fragment})"

    def workflow_links(entry):
        return ", ".join(link(w, WORKFLOWS, "#workflow-" + w.lower())
                         for w in (entry["producer"], *entry["workflows"]))

    def reference_row(ref, entry):
        paths = assets[ref][1]
        direct = [link(p.suffix[1:].upper() if p.suffix in FORMATS else p.stem, p) for p in paths]
        sources = []
        for source in entry.get("replay_source_tables", []):
            tables = assets[source][1]
            primary = next((p for p in tables if p.stem == source), tables[0])
            sources.append(link(source.replace("TableS", "Table S") + " source", primary))
        label = ref.replace("Fig", "Figure ").replace("TableS", "Table S")
        anchor = entry.get("parent_table", ref).lower()
        panels = [link(p.replace("Fig", "Figure "), INDEX, "#" + p.lower()) for p in entry.get("panels", [])]
        title = entry["title"] + (" (" + ", ".join(panels) + ")" if panels else "")
        return (f"| {link(label, INDEX, '#' + anchor)} | {title} | "
                f"{workflow_links(entry)} | {' · '.join(direct + sources)} |")

    table = ["| Reference | Analysis | Producer and related workflows | Replay files |",
             "| --- | --- | --- | --- |"]
    n_panels = sum(ref.startswith("Fig") for ref in entries)
    n_tables = len({entry.get("parent_table", ref) for ref, entry in entries.items() if ref.startswith("Table")})
    lines = ["# Manuscript replay outputs", "", f"**Manuscript revision** {spec['revision']}", "",
             f"{n_panels} panels and {n_tables} supplementary table groups.", "",
             "[File manifest and checksums](artifacts.csv) · " + link("Full manuscript index", INDEX)]
    for section in spec["sections"]:
        refs = [ref for ref, entry in entries.items() if section["id"] in entry["sections"]
                and entry.get("placement") != "Methods"]
        if refs:
            lines.extend(["", "## " + section["title"], "", *table,
                          *(reference_row(ref, entries[ref]) for ref in refs)])
    methods = [ref for ref, entry in entries.items() if entry.get("placement") == "Methods"]
    if methods:
        lines.extend(["", "## Methods", "", *table, *(reference_row(ref, entries[ref]) for ref in methods)])
    lines.extend(["", "## Run records", ""])
    for producer, run in runs:
        logs = [link(name, run / name) for name in ("README.md", "panel_manifest.csv", "run_manifest.json",
                *LEDGERS, "panel_inputs.csv", "sessionInfo.txt", "session_info.txt") if (run / name).is_file()]
        lines.append(f"- {producer} · {run.name} · " + " · ".join(logs))
    (staging / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with (staging / "artifacts.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("reference", "sections", "placement", "producer", "related_workflows",
                         "run_from_repo", "file_from_index", "sha256"))
        for ref, entry in entries.items():
            run, paths = assets[ref]
            for path in paths:
                with path.open("rb") as artifact:
                    digest = hashlib.file_digest(artifact, "sha256").hexdigest()
                writer.writerow((ref, " ".join(entry["sections"]), entry.get("placement", "Results"),
                                 entry["producer"], " ".join(entry["workflows"]), os.path.relpath(run, ROOT),
                                 os.path.relpath(path, destination), digest))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="append", nargs=2, metavar=("PRODUCER", "DIRECTORY"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    destination = args.output.resolve()
    if RUNS.resolve() not in destination.parents or destination.exists():
        parser.error("--output must be a fresh directory inside results/runs")
    runs = [(producer, Path(path).resolve()) for producer, path in args.run]
    run_paths = [run for _, run in runs]
    if len(run_paths) != len(set(run_paths)) or any(run in destination.parents for run in run_paths):
        parser.error("Supply distinct run directories separate from --output")
    spec = json.loads((ROOT / "docs/manuscript_index.json").read_text(encoding="utf-8"))
    producers = {producer for producer, _ in runs}
    # replay_export false: a saved result that no workflow run exports under its table number
    # (Tables S18 and S29); the catalog lists it without replay files.
    entries = {ref: e for ref, e in replay_entries(spec).items()
               if e.get("producer") in producers and e.get("replay_export") is not False}
    if {e["producer"] for e in entries.values()} != producers:
        parser.error("Use producer IDs from docs/manuscript_index.json")
    try:
        assets = read_replays(entries, runs)
    except ValueError as problem:
        parser.error(str(problem))
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".replay-index-", dir=destination.parent) as working:
        staging = Path(working) / "ready"
        staging.mkdir()
        write_index(destination, staging, spec, entries, assets, runs)
        if destination.exists():
            parser.error("--output already exists")
        staging.rename(destination)
    print(f"Indexed {len(entries)} manuscript references in {destination}")


if __name__ == "__main__":
    main()
