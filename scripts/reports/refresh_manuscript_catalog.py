#!/usr/bin/env python3
"""Refresh the current figure panels and the local manuscript catalog from a verified replay."""

import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile

from index_manuscript_replays import (FORMATS, ROOT, RUNS, input_ledger, replay_entries, panel_formats,
                                      replay_reference, table_directories)


MANUSCRIPT_SPEC = ROOT / "docs/manuscript_index.json"
WORKFLOW_SPEC = ROOT / "docs/workflow_dependencies.json"
PANEL_ROOT = ROOT / "results/figure_panels"
ASSEMBLED_SUPPLEMENT = "full_supp_figures"
# Rebuilt by their own scripts from the panels here, so they are carried across a refresh rather
# than regenerated: the supplementary proofs, and the six assembled main figures
# (scripts/reports/assemble_main_figures.py, 25 December 2026).
ASSEMBLED = (ASSEMBLED_SUPPLEMENT, "full_main_figures")
# Panels that left the main figures, with their own README; carried across a refresh as they are.
ORPHANED = "orphaned_panels"
CATALOG = RUNS / "manuscript_catalog.json"
PANEL_MANIFEST = "panel_manifest.csv"
# Beside the panels and their manifest: the connector pages of Figures 1, 3 and 4 with their ledger
# (scripts/reports/figure_connectors.R) and the measured main-figure layout. None is a panel, so
# none is in panel_manifest.csv, and all are kept when the shelf is rewritten.
CONNECTOR_MANIFEST = "connector_manifest.csv"
MAIN_LAYOUT = "main_figure_layout.csv"
SUPP_LAYOUT = "supp_figure_layout.csv"
GAP_CATEGORIES = ("missing_computational_results", "external_artwork", "pending_experimental_data")


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def repo_path(path):
    return os.path.relpath(path, ROOT)


def artifact(path, digest=None):
    return {"path": repo_path(path), "sha256": digest or sha256(path)}


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def read_replay(replay, entries):
    artifacts = {}
    seen = set()
    for row in read_csv(replay / "artifacts.csv"):
        ref = row["reference"]
        entry = entries.get(ref)
        source = (replay / row["file_from_index"]).resolve(strict=True)
        run = (ROOT / row["run_from_repo"]).resolve(strict=True)
        if (entry is None or row["producer"] != entry.get("producer")
                or row["sections"].split() != entry["sections"]
                or row["related_workflows"].split() != entry["workflows"]
                or row["placement"] != entry.get("placement", "Results")):
            raise ValueError(f"Replay and manuscript index disagree for {ref}")
        if (source in seen or replay_reference(source, entries, table_directories(run)) != ref or run not in source.parents
                or not source.is_file() or not source.stat().st_size):
            raise ValueError(f"Invalid or repeated replay artifact for {ref}: {source}")
        seen.add(source)
        digest = sha256(source)
        if digest != row["sha256"]:
            raise ValueError(f"Replay checksum changed for {ref}: {source}")
        recorded_run, files = artifacts.setdefault(ref, (run, []))
        if recorded_run != run:
            raise ValueError(f"Replay mixes different runs for {ref}")
        files.append((source, digest))
    return artifacts


def panel_paths(figures):
    return {f"Fig{figure}{letter}": Path(f"Figure{figure}") / f"Figure{figure}{letter}"
            for figure, letters in figures.items() for letter in letters}


def add_partial_sources(directories, entries, panels):
    for run in directories:
        if RUNS.resolve() not in run.parents or not read_csv(input_ledger(run)):
            raise ValueError(f"Expected a local source run with input provenance: {run}")
        source_run = repo_path(run)
        references = {"Fig" + row["panel"] for row in read_csv(run / "panel_inputs.csv")}
        found = set()
        for source in sorted(run.glob("*/source_data/*.csv")):
            ref = replay_reference(source, entries)
            panel = panels.get(ref)
            if (ref not in references or panel is None or panel["manuscript_state"] != "partial"
                    or panel["files"] or source.is_symlink() or run not in source.resolve().parents
                    or not source.is_file() or not source.stat().st_size
                    or panel.get("source_run", source_run) != source_run):
                raise ValueError(f"Invalid source-only output for {ref}: {source}")
            panel["source_run"] = source_run
            panel["source_data"].append(artifact(source))
            found.add(ref)
        if not found or found != references:
            raise ValueError(f"Source exports do not match the panel input ledger: {run}")


def get_assemblies(directory, figures, panels):
    """Link proofs whose ordered panel PDFs still match the canonical panels."""
    if directory is None:
        return {}, []
    grouped = {}
    for row in read_csv(directory / "panel_assembly.csv"):
        grouped.setdefault(row["figure"], []).append((row["reference"], row["printed_label"], row["source_sha256"]))
    matching, outdated = {}, []
    for figure, rows in grouped.items():
        refs = [f"Fig{figure}{letter}" for letter in figures.get(figure, "")]
        expected = [(ref, panels[ref]["letter"], panels[ref]["files"].get("pdf", {}).get("sha256")) for ref in refs]
        pdf = directory / f"Figure{figure}.pdf"
        if rows == expected and pdf.is_file() and pdf.stat().st_size:
            matching[figure] = artifact(pdf)
        else:
            outdated.append(figure)
    return matching, outdated


def describe(entry):
    return {"title": entry["title"], "sections": entry["sections"], "placement": entry.get("placement", "Results"),
            "producer": entry.get("producer"), "related_workflows": entry["workflows"],
            "manuscript_state": entry["state"], "repository_assets": entry.get("assets", []),
            "panels": entry.get("panels", []),
            "note": entry.get("note", "")}


def classify_panel_gaps(panels, entries):
    """Classify non-canon results independently of the legacy replay status."""
    groups = {key: [] for key in GAP_CATEGORIES}
    for ref, panel in panels.items():
        entry = entries[ref]
        category = entry.get("gap_category")
        action = entry.get("next_action")
        if entry["state"] in {"external", "partial"}:
            if category not in groups or not isinstance(action, str) or not action.strip():
                raise ValueError(f"{ref} needs a valid gap_category and next_action")
        elif category is not None or action is not None:
            raise ValueError(f"Remove stale gap metadata from {ref}")
        if panel["status"] in {"ready", "schematic"}:
            continue
        category = category or "missing_computational_results"
        groups[category].append(ref)
        panel.update(gap_category=category, next_action=action or
                     "Check the workflow output and include the verified export in the replay.")
    return groups


def catalog_entries(spec, entries, replays, paths):
    tables = {}
    for ref, entry in entries.items():
        if ref.startswith("Table"):
            run, files = replays.get(ref, (None, []))
            tables[ref] = dict(describe(entry), replay_run=repo_path(run) if run else None,
                               files=[artifact(path, digest) for path, digest in files])
            if entry.get("parent_table"):
                tables[ref]["parent_table"] = entry["parent_table"]
    for entry in spec["entries"]:
        components = list(entry.get("replay_components", {}))
        if components:
            parent, = entry["refs"]
            files = [file for component in components for file in tables[component]["files"]]
            runs = {tables[component]["replay_run"] for component in components}
            tables[parent] = dict(describe(entry), files=files, components=components,
                                  replay_run=next(iter(runs)) if len(runs) == 1 else None)
    panels = {}
    for ref, path in paths.items():
        entry = entries[ref]
        run, files = replays.get(ref, (None, []))
        graphics = {}
        data = []
        for source, digest in files:
            if source.suffix in FORMATS:
                fmt = source.suffix[1:]
                if fmt not in panel_formats(ref):
                    continue
                if fmt in graphics:
                    raise ValueError(f"Repeated {fmt} panel for {ref}")
                graphics[fmt] = dict(artifact(PANEL_ROOT / path.with_suffix(source.suffix), digest),
                                     replay_file=repo_path(source))
            else:
                data.append(artifact(source, digest))
        source_tables = entry.get("replay_source_tables", [])
        if run:
            if set(graphics) != panel_formats(ref):
                raise ValueError(f"Expected a verified file per format for {ref}: {sorted(panel_formats(ref))}")
            if any(not tables[table]["files"] for table in source_tables) or not (data or source_tables):
                raise ValueError(f"Missing replay source data for {ref}")
            if not data:
                for table in source_tables:
                    source_files = tables[table]["files"]
                    primary = [item for item in source_files if Path(item["path"]).stem == table]
                    data.extend(dict(item, table=table) for item in (primary or source_files))
            status = "ready"
        else:
            status = {"schematic": "schematic", "external": "external_handoff"}.get(entry["state"], "missing")
        figure, letter = ref[3:-1], ref[-1]
        panels[ref] = dict(describe(entry), figure=figure, letter=letter, status=status, files=graphics,
                           replay_run=repo_path(run) if run else None,
                           source_data=data, source_tables=source_tables, assembled_figure=None)
    figures = {figure: {"panels": [f"Fig{figure}{letter}" for letter in letters], "assembled_figure": None}
               for figure, letters in spec["figures"].items()}
    return panels, tables, figures


def retain_reviewed_artwork(panels, promote):
    """Keep the reviewed bytes for other panels, recording replay differences separately."""
    if not promote or not promote <= {ref for ref, p in panels.items() if p["files"]}:
        raise ValueError("Every selected panel must be present in the verified replay")
    existing = {row["file"]: row for row in read_csv(PANEL_ROOT / PANEL_MANIFEST)}
    for ref, panel in panels.items():
        if ref in promote:
            continue
        for fmt, file in panel["files"].items():
            path = Path(file["path"]).relative_to(PANEL_ROOT.relative_to(ROOT))
            row = existing.get(path.as_posix())
            if not row or row["reference"] != ref or row["format"] != fmt:
                raise ValueError(f"New artwork requires explicit promotion: {ref} ({fmt})")
            if file["sha256"] != row["sha256"]:
                file["replay_sha256"] = file["sha256"]
                file["sha256"] = row["sha256"]
                file["retained"] = True


def build_catalog(replay, assembly, partial_runs=(), promote=None):
    spec = json.loads(MANUSCRIPT_SPEC.read_text(encoding="utf-8"))
    workflow_spec = json.loads(WORKFLOW_SPEC.read_text(encoding="utf-8"))
    entries = replay_entries(spec)
    paths = panel_paths(spec["figures"])
    replays = read_replay(replay, entries)
    panels, tables, figures = catalog_entries(spec, entries, replays, paths)
    add_partial_sources(partial_runs, entries, panels)
    gaps = classify_panel_gaps(panels, entries)
    if promote is not None:
        retain_reviewed_artwork(panels, promote)
    assemblies, outdated = get_assemblies(assembly, spec["figures"], panels)
    for figure, proof in assemblies.items():
        figures[figure]["assembled_figure"] = proof
        for ref in figures[figure]["panels"]:
            panels[ref]["assembled_figure"] = proof
    workflows = {workflow["id"]: {key: workflow[key] for key in ("name", "entrypoints", "plan") if key in workflow}
                 for workflow in workflow_spec["workflows"]}
    for entry in (*panels.values(), *tables.values()):
        workflow_ids = [entry["producer"], *entry["related_workflows"]]
        if any(w is not None and w not in workflows for w in workflow_ids):
            raise ValueError(f"Unknown workflow in manuscript entry: {entry['title']}")
    inputs = {"manuscript_index": artifact(MANUSCRIPT_SPEC), "workflow_index": artifact(WORKFLOW_SPEC),
              "replay": artifact(replay / "artifacts.csv")}
    if assembly is not None:
        inputs["assembly"] = artifact(assembly / "panel_assembly.csv")
    run_ledgers = {}
    for run in sorted({run for run, _ in replays.values()}.union(partial_runs)):
        ledgers = {"input_provenance": artifact(input_ledger(run))}
        if (run / "panel_inputs.csv").is_file():
            ledgers["panel_inputs"] = artifact(run / "panel_inputs.csv")
        run_ledgers[repo_path(run)] = ledgers
    return {"schema_version": 2, "manuscript_revision": spec["revision"], "path_base": "repository_root",
            "inputs": inputs, "replay_runs": run_ledgers,
            "sections": {section["id"]: section for section in spec["sections"]},
            "workflows": workflows, "figures": figures, "panels": panels, "supplementary_tables": tables,
            "panel_gaps": gaps,
            "missing_result_panels": [ref for ref, item in panels.items() if "gap_category" in item],
            "outdated_assemblies": outdated}


def current_shelf_files(catalog):
    return {Path(file["path"]).relative_to(PANEL_ROOT.relative_to(ROOT)): (ref, fmt, file)
            for ref, panel in catalog["panels"].items() for fmt, file in panel["files"].items()}


def kept_beside_panels():
    """The connector pages named in their own ledger: not panels, but part of the shelf."""
    ledger = PANEL_ROOT / CONNECTOR_MANIFEST
    if not ledger.is_file():
        return set()
    return {Path(row["file"]) for row in read_csv(ledger)}


def check_existing_shelf(catalog, files):
    if not PANEL_ROOT.exists() and not PANEL_ROOT.is_symlink():
        return
    manifest = PANEL_ROOT / PANEL_MANIFEST
    if PANEL_ROOT.is_symlink() or not manifest.is_file():
        raise ValueError(f"Existing panel folder has no generated manifest: {PANEL_ROOT}")
    rows = read_csv(manifest)
    recorded = {Path(row["file"]): row for row in rows}
    if len(recorded) != len(rows) or any(path.is_absolute() or ".." in path.parts for path in recorded):
        raise ValueError(f"Invalid file paths in {manifest}")
    actual = {path.relative_to(PANEL_ROOT) for path in PANEL_ROOT.rglob("*")
              if (path.is_file() or path.is_symlink()) and path.name != ".DS_Store"
              and path.relative_to(PANEL_ROOT).parts[0] not in (*ASSEMBLED, ORPHANED)}
    extra = (actual - recorded.keys() - kept_beside_panels()
             - {Path("README.md"), Path(PANEL_MANIFEST), Path(CONNECTOR_MANIFEST), Path(MAIN_LAYOUT), Path(SUPP_LAYOUT)})
    if extra:
        raise ValueError("The panel folder also contains files outside the manifest: " + ", ".join(map(str, sorted(extra))))
    for path, row in recorded.items():
        existing = PANEL_ROOT / path
        if existing.is_symlink() or not existing.is_file() or sha256(existing) != row["sha256"]:
            raise ValueError(f"Existing canonical file differs from its manifest: {existing}")
        if path not in files and row["reference"] in catalog["panels"]:
            raise ValueError(f"Replay is missing an existing canonical panel: {row['reference']}")


def write_shelf(staging, catalog, files):
    lines = ["# Current figure panels", "",
             "These individual panels are ready for manual figure assembly and final polishing.",
             "The [manuscript index](../current_panels.md) links panels to analyses. The local catalog at",
             "`results/runs/manuscript_catalog.json` links plotted data and any matching assembled proofs.", "",
             "The script named in the Workflow column is the canonical producer: re-running it reproduces",
             "the file here exactly, page size included, and a change to a panel is made there and nowhere",
             "else. For Figures 1B, 1C and 1D that is `saved_manuscript_panels`",
             "(`scripts/reports/saved_panels_lipids.R`). `scripts/figures/figure_1.R` holds an earlier",
             "source block for the same three panels and drew them at other page sizes until the saved",
             "route took over their layouts; it is kept for reference only, and the",
             "page sizes here are the ones `FCGL_Fig1.ai` links at 100%.", "",
             "The lines, frames and heading that run between panels are three artboard-sized pages,",
             "`Figure1/Figure1_connectors.pdf`, `Figure3/Figure3_connectors.pdf` and `Figure4/Figure4_connectors.pdf`, drawn by",
             "`scripts/reports/figure_connectors.R` ([checksums](connector_manifest.csv)). Each is linked at",
             "100% with its top left corner on the artboard's, below the panels.", "",
             "`scripts/reports/assemble_main_figures.py` puts the panels, the connector pages and the",
             "artwork's own panel letters back on the artboard of `FCGL_Fig1.ai` ... `FCGL_Fig6.ai`, every panel at",
             "100%, from the geometry measured in [main_figure_layout.csv](main_figure_layout.csv).", "",
             "[Panel file checksums](panel_manifest.csv) · [Full supplementary figures](full_supp_figures/README.md)"
             " · [Full main figures](full_main_figures/README.md)"
             " · [Panels that left the main figures](orphaned_panels/README.md)", "", "| Panel | Formats | Workflow |", "| --- | --- | --- |"]
    with (staging / PANEL_MANIFEST).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("reference", "format", "file", "sha256"))
        for path, (ref, fmt, file) in files.items():
            target = staging / path
            target.parent.mkdir(parents=True, exist_ok=True)
            source = file["path"] if file.get("retained") else file["replay_file"]
            shutil.copyfile(ROOT / source, target)
            if sha256(target) != file["sha256"]:
                raise ValueError(f"Panel changed while copying {ref}: {source}")
            writer.writerow((ref, fmt, path.as_posix(), file["sha256"]))
    for ref, panel in catalog["panels"].items():
        if panel["files"]:
            links = " · ".join(f"[{fmt.upper()}]({Path(item['path']).relative_to(PANEL_ROOT.relative_to(ROOT)).as_posix()})"
                               for fmt, item in sorted(panel["files"].items()))
            workflow = panel["producer"]
            lines.append(f"| [{ref.removeprefix('Fig')}](../current_panels.md#{ref.lower()}) | {links} | "
                         f"[{workflow}](../../docs/WORKFLOW_REFERENCE.md#workflow-{workflow.lower()}) |")
    (staging / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def refresh(catalog):
    files = current_shelf_files(catalog)
    if not files:
        raise ValueError("The selected replay contains no verified panels")
    with (RUNS / ".figure_panels.lock").open("a") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        check_existing_shelf(catalog, files)
        with tempfile.TemporaryDirectory(prefix=".manuscript-catalog-", dir=RUNS) as local:
            pending = Path(local) / CATALOG.name
            work = Path(tempfile.mkdtemp(prefix=".figure-panels-", dir=RUNS))
            staged = work / "panels"
            previous = work / "previous"
            try:
                staged.mkdir()
                write_shelf(staged, catalog, files)
                # Assembled pages are rebuilt by assemble_supplementary_figures.py and
                # assemble_main_figures.py from the panels; keep them rather than drop them here.
                for folder in (*ASSEMBLED, ORPHANED):
                    if (PANEL_ROOT / folder).is_dir():
                        shutil.copytree(PANEL_ROOT / folder, staged / folder)
                # The connector pages and their ledger, and the measured main-figure layout, are not
                # panels and are not rewritten here, so they have to be carried across too.
                for name in sorted(kept_beside_panels() | {Path(CONNECTOR_MANIFEST), Path(MAIN_LAYOUT), Path(SUPP_LAYOUT)}):
                    if (PANEL_ROOT / name).is_file():
                        (staged / name).parent.mkdir(parents=True, exist_ok=True)
                        shutil.copyfile(PANEL_ROOT / name, staged / name)
                pending.write_text(json.dumps(catalog, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
                if PANEL_ROOT.exists():
                    PANEL_ROOT.rename(previous)
                staged.rename(PANEL_ROOT)
                pending.replace(CATALOG)
            except BaseException:
                if pending.exists():
                    if not staged.exists():
                        PANEL_ROOT.rename(staged)
                    if previous.exists():
                        previous.rename(PANEL_ROOT)
                raise
            finally:
                # Keep the previous files available if the filesystem also prevented recovery.
                if not previous.exists() or not pending.exists():
                    shutil.rmtree(work)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, required=True, help="Verified replay directory with artifacts.csv")
    parser.add_argument("--assembly", type=Path, help="Optional assembly directory with panel_assembly.csv")
    parser.add_argument("--partial-run", type=Path, action="append", default=[],
                        help="Link verified source CSVs while keeping their unfinished panels flagged")
    parser.add_argument("--promote-only", help="Comma-separated references (e.g. Fig2G,old_Fig3C). "
                        "Verify the complete replay and retain other reviewed graphics.")
    args = parser.parse_args()
    try:
        partial_runs = tuple(path.resolve() for path in args.partial_run)
        if len(set(partial_runs)) != len(partial_runs):
            raise ValueError("Supply each partial source run once")
        catalog = build_catalog(args.replay.resolve(), args.assembly.resolve() if args.assembly else None, partial_runs,
                                set(args.promote_only.split(",")) if args.promote_only is not None else None)
        refresh(catalog)
    except (KeyError, OSError, ValueError) as error:
        parser.error(str(error))
    total = sum(panel["status"] == "ready" for panel in catalog["panels"].values())
    print(f"Refreshed {total} individual panels in {PANEL_ROOT}")
    print(f"Wrote {CATALOG}")
    for reason, refs in catalog["panel_gaps"].items():
        print(f"{reason.replace('_', ' ').capitalize()} ({len(refs)})", ", ".join(refs))
    if catalog["outdated_assemblies"]:
        print("Older assembly proofs: " + ", ".join(catalog["outdated_assemblies"]))


if __name__ == "__main__":
    main()
