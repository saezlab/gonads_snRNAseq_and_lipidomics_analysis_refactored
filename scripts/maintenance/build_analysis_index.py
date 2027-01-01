"""Render the manuscript index from curated references to workflow outputs."""
import csv
import hashlib
import json
import os
from pathlib import Path
import re
from urllib.parse import quote

from repository_paths import ROOT, panel_formats


SPEC = ROOT / "docs/manuscript_index.json"
NAVIGATION = ROOT / "results/current_panels.md"
CANON = "results/figure_panels"
# Current renders of the panels that were assembled in Illustrator (moved here on 21 December 2026).
SUPERSEDED = "_illustrator_superseded/"
# Panels offered for a figure the manuscript does not yet carry; not canonical until taken up.
CANDIDATES = "_candidates/"
# Panels that left the main figures. They keep the label they had, as old_Fig2C in the file
# old_Figure2C.pdf, and are indexed under orphaned_panels in the spec. To move one here: git mv its
# files, move its entry there, drop its letter from "figures" and its rows from the manifest and the
# main-figure layout, and add its row to the README of the folder.
ORPHANED = "orphaned_panels/"
# Lines, frames and headings between the linked panels, one artboard-sized page per main figure
# (scripts/reports/figure_connectors.R). They are not panels, so they have their own ledger.
CONNECTORS = "connector_manifest.csv"
# Where each panel and connector page sits on the artboard of FCGL_Fig1.ai ... FCGL_Fig6.ai, measured
# from those files on 25 December 2026 and read by scripts/reports/assemble_main_figures.py. Layout,
# not a panel, so it is not in the panel manifest.
MAIN_LAYOUT = "main_figure_layout.csv"
# The same for supplementary figures that are not packed into rows, read by assemble_supplementary_figures.py.
SUPP_LAYOUT = "supp_figure_layout.csv"
ARTBOARD = (612.0, 792.0)
PAGE_HEIGHTS = {"6": 661.0}  # as in assemble_main_figures.py
STATES = {
    "output": "Workflow output",
    "saved": "Saved result",
    "partial": "Partial trace",
    "external": "External handoff",
    "schematic": "Manual schematic",
}


def anchor(reference):
    return reference.lower()


def label(reference):
    if reference.startswith("old_Fig"):
        return "Old Figure " + reference.removeprefix("old_Fig").replace("_", " ")
    if reference.startswith("Fig"):
        # A continuation page is not a panel letter, and must not read as one in a reference list.
        panel, _, suffix = reference.removeprefix("Fig").partition("_")
        if suffix and suffix != "connectors":
            return f"Figure {panel} (continued)"
        return "Figure " + reference.removeprefix("Fig")
    return "Table " + reference.removeprefix("Table")


def workflow_anchor(workflow):
    return f"workflow-{workflow.lower()}"


def check_connector_pages(inventory):
    """Return the recorded connector files after checking their names and checksums."""
    ledger = f"{CANON}/{CONNECTORS}"
    if ledger not in inventory:
        return set()
    recorded = {ledger}
    with (ROOT / ledger).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            path = f"{CANON}/{row['file']}"
            assert re.fullmatch(r"Figure([1-6])/Figure\1_connectors[.]pdf", row["file"]), (
                "Unexpected name of a connector page", row["file"]
            )
            assert path in inventory and path not in recorded and (ROOT / path).is_file(), (
                "Missing or duplicate connector page", path
            )
            assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == row["sha256"], (
                "Connector page checksum changed; rerun figure_connectors.R", path
            )
            recorded.add(path)
    return recorded


def check_panel_shelf(recorded):
    """The shelf README lists the same panel files as the manifest.

    scripts/reports/refresh_manuscript_catalog.py writes that README, and nothing here
    re-renders it, so a panel dropped from the manifest could leave its row behind: the row for
    Figure 4H survived ce013250, which removed the panel, until 25 December 2026.
    """
    linked = set()
    for line in (ROOT / f"{CANON}/README.md").read_text(encoding="utf-8").splitlines():
        if line.startswith("| ["):
            linked.update(f"{CANON}/{file}" for file in re.findall(r"\]\(([^)]+[.](?:pdf|svg))\)", line))
    assert linked == recorded, (
        "The panel shelf README disagrees with panel_manifest.csv; rerun refresh_manuscript_catalog.py",
        sorted(linked ^ recorded))


def continuation_panels(spec, panels):
    """The second page of a panel that does not fit on one.

    Declared in the index spec rather than inferred, so that a stray file cannot invent one. The
    name is the panel's own reference and a suffix, which keeps the pair together wherever
    references are sorted, and ties the page to a letter that must itself exist.
    """
    declared = set(spec.get("continuation_panels", []))
    for reference in sorted(declared):
        parent, _, suffix = reference.partition("_")
        assert suffix and parent in panels, (
            "A continuation page must be named after a panel that exists", reference)
    return declared


def check_main_figure_layout(spec, inventory):
    """Check the measured main-figure layout: every panel once, on the artboard, at 100%."""
    ledger = f"{CANON}/{MAIN_LAYOUT}"
    if ledger not in inventory:
        return
    expected = {f"Fig{figure}{letter}" for figure, letters in spec["figures"].items()
                if not figure.startswith("S") for letter in letters}
    expected |= {f"Fig{figure}_connectors" for figure in "134"}
    # A panel too tall for one page is laid out as two: the letter goes on the first, and the
    # second is a continuation page, which carries no letter of its own and names no new panel.
    expected |= continuation_panels(spec, expected)
    seen = set()
    with (ROOT / ledger).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            reference, path = row["reference"], f"{CANON}/{row['file']}"
            assert reference in expected and reference not in seen, (
                "Unknown or repeated reference in the main-figure layout", reference)
            assert path in inventory and (ROOT / path).is_file(), (
                "The main-figure layout names a file that is not here", path)
            assert float(row["scale"]) == 1, (
                "Every main-figure panel goes in at 100%; artwork_scale "
                "records what the .ai does", reference)
            left, top = float(row["left_pt"]), float(row["top_pt"])
            right, bottom = left + float(row["width_pt"]), top + float(row["height_pt"])
            assert 0 <= left and 0 <= top and right <= ARTBOARD[0] + 0.02 and bottom <= PAGE_HEIGHTS.get(row["figure"], ARTBOARD[1]) + 0.02, (
                "The main-figure layout puts something off the artboard", reference)
            seen.add(reference)
    assert seen == expected, ("The main-figure layout does not cover every panel",
                              sorted(expected - seen), sorted(seen - expected))


def check_orphaned_panels(spec, inventory):
    """Every panel in the folder is indexed and listed in its README, and nothing else is there."""
    folder = f"{CANON}/{ORPHANED}"
    expected = {f"{ref.replace('old_Fig', 'old_Figure', 1)}.pdf"
                for entry in spec.get("orphaned_panels", []) for ref in entry["refs"]}
    held = {path.removeprefix(folder) for path in inventory if path.startswith(folder)} - {"README.md"}
    # Connector pages have no index entry in the figures either.
    assert {name for name in held if not name.endswith("_connectors.pdf")} == expected, (
        "The index and the orphaned panels disagree", sorted(held ^ expected))
    if held:
        text = (ROOT / folder / "README.md").read_text(encoding="utf-8")
        listed = set(re.findall(r"^\| \[[^]]+\]\(([^)]+[.]pdf)\)", text, flags=re.MULTILINE))
        assert listed == held, ("The README of the orphaned panels disagrees with the folder", sorted(listed ^ held))


def check_canonical_panels(spec, inventory):
    """Validate the published panel shelf using only its files and the index."""
    entries = {ref: entry for entry in spec["entries"] for ref in entry["refs"]}
    stems = {f"Fig{figure}{letter}": f"Figure{figure}/Figure{figure}{letter}"
             for figure, letters in spec["figures"].items() for letter in letters}
    # A continuation page sits on the shelf beside the panel it continues, under the same name and
    # the suffix that distinguishes it, so the two cannot be separated by a rename of either.
    for reference in continuation_panels(spec, set(stems)):
        parent, _, suffix = reference.partition("_")
        stems[reference] = f"{stems[parent]}_{suffix}"
    ledger = f"{CANON}/panel_manifest.csv"
    recorded = set()
    panels = {}
    with (ROOT / ledger).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            ref, fmt = row["reference"], row["format"]
            assert ref in stems and entries[ref].get("producer"), (
                "Canonical panel requires an indexed workflow producer", ref
            )
            assert fmt in panel_formats(ref) and row["file"].removeprefix(SUPERSEDED) == f"{stems[ref]}.{fmt}", (
                "Canonical panel path or format disagrees with the manuscript label", row
            )
            path = f"{CANON}/{row['file']}"
            asset = ROOT / path
            assert path in inventory and path not in recorded and asset.is_file() and not asset.is_symlink(), (
                "Missing, duplicate or invalid canonical panel file", path
            )
            with asset.open("rb") as data:
                assert hashlib.file_digest(data, "sha256").hexdigest() == row["sha256"], (
                    "Canonical panel checksum changed; refresh its verified export", path
                )
            recorded.add(path)
            panels.setdefault(ref, set()).add(fmt)
    assert panels, "Canonical panel manifest is empty"
    # The loop above only checks the rows the manifest still has. Without this, a panel whose PDF and
    # manifest row are deleted together leaves the shelf silently: the check passed while
    # canonical_result_panels fell below manuscript_panel_labels (25 December 2026).
    assert set(panels) == set(stems), (
        "An indexed panel has no canonical panel file", sorted(set(stems) - set(panels)))
    assert all(available == panel_formats(ref) for ref, available in panels.items()), (
        "Canonical panels require a PDF, and an SVG for the panels in SVG_PANELS")
    check_panel_shelf(recorded)
    # Assembled supplementary proofs (scripts/reports/assemble_supplementary_figures.py) and assembled
    # main figures (scripts/reports/assemble_main_figures.py) are not panels, and neither are candidates:
    # panels offered for a figure the manuscript does not yet carry, which have no manuscript reference
    # to be indexed against until one is taken up.
    actual = {path for path in inventory if path.startswith(CANON + "/")
              and not path.startswith(CANON + "/full_supp_figures/")
              and not path.startswith(CANON + "/full_main_figures/")
              and not path.startswith(CANON + "/" + CANDIDATES)
              and not path.startswith(CANON + "/" + ORPHANED)}
    extra = actual - recorded - check_connector_pages(inventory) - {ledger, f"{CANON}/README.md", f"{CANON}/{SUPERSEDED}README.md",
                                 f"{CANON}/{CANDIDATES}README.md", f"{CANON}/{MAIN_LAYOUT}", f"{CANON}/{SUPP_LAYOUT}"}
    assert not extra, ("Canonical panel files missing from the manifest", sorted(extra))
    check_main_figure_layout(spec, inventory)
    check_orphaned_panels(spec, inventory)
    return {"canonical_result_panels": len(panels), "canonical_panel_files": len(recorded)}


CODE_ASSET_SUFFIXES = {".r", ".py", ".sh", ".rmd", ".qmd", ".ipynb"}
# Figure S4D reads data/RNA/fcg_pseudobulks.rds and data/RNA/gdx_pseudobulks.rds, which the RNA
# transport policy in .gitignore keeps out of the published tree, and writes no table of its own.
PANELS_WITHOUT_A_DATA_FILE = frozenset({"FigS4D"})


def build_manuscript_index(workflows, current_root, inventory=None):
    spec = json.loads(SPEC.read_text(encoding="utf-8"))

    def repository_asset(path, directory=False):
        if inventory is None:
            return (ROOT / path).is_dir() if directory else (ROOT / path).exists()
        path = Path(path).as_posix()
        return (not directory and path in inventory) or any(file.startswith(path + "/") for file in inventory)

    sections = {section["id"]: section for section in spec["sections"]}
    assert len(sections) == len(spec["sections"]), "Duplicate manuscript section"
    assert all(repository_asset(Path(current_root) / section["folder"], directory=True) for section in sections.values()), (
        "Missing manuscript results folder"
    )

    expected = {f"Fig{num}{letter}" for num, letters in spec["figures"].items() for letter in letters}
    expected |= continuation_panels(spec, expected)
    expected.update(f"TableS{num}" for num in range(1, spec["table_count"] + 1))
    components = set()
    for entry in spec["entries"]:
        declared = entry.get("replay_components", {})
        if declared:
            parent, = entry["refs"]
            assert parent.startswith("TableS") and entry.get("producer") in workflows, (
                "Table components require a supplementary table producer", parent
            )
            for ref, component in declared.items():
                # Optional: a component exported by another workflow names its own producer and
                # related workflows, the file-name prefix that identifies it, and its panels.
                optional = {"producer", "workflows", "replay_file", "panels"}
                assert (re.fullmatch(re.escape(parent) + "[a-z]", ref) and ref not in components
                        and {"title", "sections"} <= set(component) <= {"title", "sections"} | optional
                        and component["title"] and component["sections"]
                        and set(component["sections"]) <= set(entry["sections"])
                        and component.get("producer", entry["producer"]) in workflows
                        and all(w in workflows for w in component.get("workflows", []))
                        and all(p in expected for p in component.get("panels", []))
                        and str(component.get("replay_file", parent)).startswith(parent)), ("Invalid table component", ref)
                components.add(ref)
    seen = set()
    entries_by_section = {key: [] for key in sections}
    backlinks = {workflow: [] for workflow in workflows}
    support = {workflow: [] for workflow in workflows}
    for entry in spec["entries"]:
        refs = entry["refs"]
        assert refs and len(set(refs)) == len(refs), ("Duplicate or empty entry references", refs)
        assert set(refs) <= expected and not seen.intersection(refs), ("Unexpected or repeated reference", refs)
        assert entry.get("placement", "Results") in {"Results", "Methods"}, ("Unknown manuscript placement", refs)
        source_tables = entry.get("replay_source_tables", [])
        assert all(source.startswith("TableS") and (source in expected or source in components)
                   for source in source_tables), (
            "Unknown replay source table", refs, source_tables
        )
        seen.update(refs)
        section_ids = entry["sections"]
        assert section_ids and set(section_ids) <= sections.keys(), ("Unknown Results section", refs)
        entries_by_section[section_ids[0]].append(entry)
        assert entry["state"] in STATES, ("Unknown manuscript trace state", refs)
        producer = entry.get("producer")
        related = entry["workflows"]
        assert set(related) <= workflows.keys(), ("Unknown related workflow", refs)
        assets = entry.get("assets", [])
        partial_table = entry["state"] == "partial" and all(ref.startswith("TableS") for ref in refs)
        if entry["state"] == "output" or partial_table and producer is not None:
            assert producer in workflows and producer not in related and assets, (
                "Workflow output requires an identified producer and an artifact", refs
            )
        else:
            assert producer is None, ("Producer requires a workflow output or partial supplementary table", refs)
        if entry["state"] == "saved":
            assert assets, ("Saved external output requires an artifact", refs)
        for asset in assets:
            path = Path(asset)
            assert not path.is_absolute() and ".." not in path.parts and repository_asset(path), (
                "Unavailable repository artifact", refs, asset
            )
        # A figure panel whose only assets are scripts leaves results/current_panels.md with a
        # row of code and no numbers behind it, and nothing used to notice: on 25 December 2026
        # nineteen panels were in that state. A panel that genuinely has no repository data file
        # is named here, with the reason in its own note.
        if entry["state"] == "output" and any(ref.startswith("Fig") for ref in refs):
            assert (any(Path(asset).suffix.lower() not in CODE_ASSET_SUFFIXES for asset in assets)
                    or set(refs) <= PANELS_WITHOUT_A_DATA_FILE), (
                "Figure panel names no data file", refs
            )
        if producer:
            backlinks[producer].append(entry)
        for workflow in related:
            backlinks[workflow].append(entry)
    assert seen == expected, ("Missing manuscript references", sorted(expected - seen))

    orphaned = set()
    for entry in spec.get("orphaned_panels", []):
        refs = entry["refs"]
        assert refs and all(re.fullmatch(r"old_Fig[1-9][A-Z](_[a-z]+)?", ref) for ref in refs), (
            "A panel that left the figures is named old_Fig and the label it had", refs)
        assert not orphaned.intersection(refs), ("Repeated orphaned panel", refs)
        orphaned.update(refs)
        assert set(entry["sections"]) <= sections.keys() and entry["producer"] in workflows \
            and set(entry["workflows"]) <= workflows.keys(), ("Unknown section or workflow", refs)
        assert entry["assets"] and all(repository_asset(Path(asset)) for asset in entry["assets"]), (
            "Unavailable repository artifact", refs)
    for item in spec["support"]:
        assert set(item["workflows"]) <= workflows.keys(), ("Unknown supporting workflow", item)
        assert set(item["sections"]) <= sections.keys(), ("Unknown supporting Results section", item)
        for workflow in item["workflows"]:
            support[workflow].append(item)
    uncovered = [key for key in workflows if not backlinks[key] and not support[key]]
    assert not uncovered, ("Workflows without manuscript roles", uncovered)

    def section_link(key):
        return f"[{key}](#section-{key})"

    def artifact_link(asset):
        path = ROOT / asset
        target = quote(os.path.relpath(path, NAVIGATION.parent))
        return f"[{path.name}]({target})"

    def workflow_links(ids):
        return ", ".join(f"[{key}](../docs/WORKFLOW_REFERENCE.md#{workflow_anchor(key)})" for key in ids) or "—"

    def cell(value):
        return value.replace("|", r"\|")

    lines = [
        "# Manuscript to workflow index", "",
        f"Figure and table labels follow the **{spec['revision']}** revision. Results and source files use their saved names.",
        "Use the linked artifacts for estimates and the workflow reference for execution modes and dependencies.", "",
        "[Current individual figure panels](figure_panels/README.md) are available for manual figure assembly.", "",
        "Generated from [manuscript_index.json](../docs/manuscript_index.json). "
        "The [November release manifest](../docs/provenance/current_panel_manifest.csv) records the earlier export labels.", "",
        "| Trace | Meaning |", "| --- | --- |",
        "| Workflow output | The bold workflow produces the linked analysis or panel component. Other workflow links show upstream or supporting analyses. |",
        "| Saved result | The relevant assay or analysis result is retained. Read the note for replay status. |",
        "| Partial trace | The linked workflow or file provides an input, a component or related evidence. The note names the gap. |",
        "| External handoff | The current analysis or image needs a source from outside the maintained workflow. |",
        "| Manual schematic | The manuscript artwork depicts the linked study design or analysis. |", "",
        "| Results section | Producing workflows | Saved results |", "| --- | --- | --- |",
    ]
    for key, section in sections.items():
        target = quote(os.path.relpath(ROOT / current_root / section["folder"], NAVIGATION.parent))
        producers = dict.fromkeys(entry["producer"] for entry in entries_by_section[key] if "producer" in entry)
        lines.append(f"| [{section['title']}](#section-{key}) | {workflow_links(producers)} | "
                     f"[Section {key} results]({target}/) |")
    for key, section in sections.items():
        lines.extend(["", f'<a name="section-{key}"></a>', "", f"## {section['title']}", "",
                      "Relevant Methods subsections include " + ", ".join(section["methods"]) + ".", ""])
        groups = (("Main figure", "Fig"), ("Supplementary figures", "FigS"),
                  ("Supplementary tables", "TableS"), ("Methods sensitivity", None))
        for heading, prefix in groups:
            if prefix is None:
                group = [entry for entry in entries_by_section[key] if entry.get("placement") == "Methods"]
            else:
                group = [entry for entry in entries_by_section[key] if entry.get("placement") != "Methods"
                         and entry["refs"][0].startswith(prefix)
                         and (prefix != "Fig" or not entry["refs"][0].startswith("FigS"))]
            if not group:
                continue
            lines.extend([f"### {heading}", "",
                          "| Reference | Analysis | Trace | Workflow | Saved files and handoff |",
                          "| --- | --- | --- | --- | --- |"])
            for entry in group:
                refs = entry["refs"]
                ref_links = [f'<a name="{anchor(ref)}"></a>{label(ref)}' for ref in refs]
                details = []
                if entry.get("assets"):
                    details.append("<br>".join(artifact_link(asset) for asset in entry["assets"]))
                if entry.get("note"):
                    details.append(cell(entry["note"]))
                if len(entry["sections"]) > 1:
                    details.append("Also used in section " + ", ".join(section_link(s) for s in entry["sections"][1:]) + ".")
                workflows_for_row = []
                if entry.get("producer"):
                    workflows_for_row.append(f"**{workflow_links([entry['producer']])}**")
                if entry["workflows"]:
                    workflows_for_row.append(workflow_links(entry["workflows"]))
                lines.append(f"| {', '.join(ref_links)} | {cell(entry['title'])} | {STATES[entry['state']]} | "
                             f"{', '.join(workflows_for_row) or '—'} | {'<br>'.join(details) or '—'} |")
            lines.append("")
    if spec.get("orphaned_panels"):
        lines.extend(["## Panels that left the main figures", "",
                      "Kept in [orphaned_panels](figure_panels/orphaned_panels/README.md) under the labels they had.", "",
                      "| Reference | Analysis | Workflow | Saved files |", "| --- | --- | --- | --- |"])
        for entry in spec["orphaned_panels"]:
            ref_links = ", ".join(f'<a name="{anchor(ref)}"></a>{label(ref)}' for ref in entry["refs"])
            links = [f"**{workflow_links([entry['producer']])}**"]
            if entry["workflows"]:
                links.append(workflow_links(entry["workflows"]))
            lines.append(f"| {ref_links} | {cell(entry['title'])} | {', '.join(links)} | "
                         f"{'<br>'.join(artifact_link(asset) for asset in entry['assets'])} |")
        lines.append("")
    lines.extend(["## Supporting workflows", "",
                  "| Workflow | Related Results section | Role |", "| --- | --- | --- |"])
    for item in spec["support"]:
        lines.append(f"| {workflow_links(item['workflows'])} | {', '.join(section_link(k) for k in item['sections'])} | "
                     f"{cell(item['role'])} |")

    def index_target(fragment):
        return f"../results/{NAVIGATION.name}#{fragment}"

    def reference_links(entry):
        return ", ".join(f"[{label(ref)}]({index_target(anchor(ref))})" for ref in entry["refs"])

    inverse = {}
    for key in workflows:
        reverse = []
        section_keys = {section for item in backlinks[key] + support[key] for section in item["sections"]}
        if section_keys:
            linked_sections = [f"[{section['title']}]({index_target('section-' + code)})"
                               for code, section in sections.items() if code in section_keys]
            reverse.append("**Manuscript sections** — " + " · ".join(linked_sections))
        if backlinks[key]:
            reverse.append("**Manuscript references** — " + ", ".join(reference_links(entry) for entry in backlinks[key]) + ".")
        for item in support[key]:
            keys = item["sections"]
            links = ", ".join(f"[section {s}]({index_target('section-' + s)})" for s in keys)
            reverse.append(f"**Supporting role** — {item['role']}" + (f" See {links}." if links else ""))
        inverse[key] = reverse
    summary = {
        "manuscript_sections": len(sections),
        "manuscript_panel_labels": len(expected) - spec["table_count"],
        "manuscript_supplementary_tables": spec["table_count"],
    }
    return "\n".join(lines).rstrip() + "\n", inverse, summary


if __name__ == "__main__":
    from build_workflow_documentation import build

    build()
