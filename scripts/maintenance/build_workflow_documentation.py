"""Render and check the code-audited workflow contracts without running analyses."""
import argparse
import csv
import functools
import glob
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess

from build_analysis_index import NAVIGATION, SPEC as MANUSCRIPT_SPEC, build_manuscript_index, check_canonical_panels
from repository_paths import ROOT, release

SPEC = ROOT / "docs/workflow_dependencies.json"
REFERENCE = ROOT / "docs/WORKFLOW_REFERENCE.md"
CATALOG = ROOT / "docs/analysis_catalog.csv"
EDGES = ROOT / "docs/workflow_dependencies.csv"
CODE_SUFFIXES = {".r", ".py", ".sh", ".rmd", ".qmd", ".ipynb", ".sql", ".jl", ".nf"}
CONFIG_SUFFIXES = {".json", ".yml", ".yaml", ".toml", ".ini", ".cfg"}


def git_files(*flags):
    return set(filter(None, subprocess.check_output(
        ["git", "ls-files", "-z", *flags], cwd=ROOT).decode().split("\0")))


def code_snapshot(workflows, inventory):
    def is_source(path):
        return Path(path).suffix.lower() in CODE_SUFFIXES | CONFIG_SUFFIXES

    declared = {
        w["id"]: {source_reference(path)[0] for path in w["entrypoints"] + w.get("evidence", [])
                  if is_source(source_reference(path)[0])}
        for w in workflows
    }
    declared_paths = set().union(*declared.values())
    sources = {
        path for path in inventory
        if (path.startswith(("scripts/", ".github/")) and is_source(path)
            or path.startswith(("tests/", "data/", "support/")) and Path(path).suffix.lower() in CODE_SUFFIXES)
    } | declared_paths
    hashes = {path: hashlib.sha256((ROOT / path).read_bytes()).hexdigest() for path in sorted(sources)}

    def digest(paths):
        pairs = json.dumps([(path, hashes[path]) for path in sorted(paths)], separators=(",", ":"))
        return hashlib.sha256(pairs.encode()).hexdigest()

    shared = {}
    for path in sorted(sources - declared_paths):
        shared.setdefault(Path(path).parent.as_posix(), []).append(path)
    return {
        "workflows": {key: digest(declared[key]) for key in sorted(declared)},
        "shared_directories": {directory: digest(paths) for directory, paths in sorted(shared.items())},
    }, len(hashes)


def render_snapshot(manuscript, snapshot):
    # Update the generated value in place so hand-edited index entries keep their formatting.
    block = json.dumps(snapshot, indent=2).replace("\n", "\n  ")
    match = re.search(r'(?m)^  "code_snapshot":\s*', manuscript)
    if match:
        _, end = json.JSONDecoder().raw_decode(manuscript, match.end())
        return manuscript[:match.end()] + block + manuscript[end:]
    spec = json.loads(manuscript)
    if "code_snapshot" in spec:
        spec["code_snapshot"] = snapshot
        return json.dumps(spec, indent=2, ensure_ascii=False) + "\n"
    closing = manuscript.rindex("}")
    return manuscript[:closing].rstrip() + ',\n  "code_snapshot": ' + block + "\n" + manuscript[closing:]


def expand_braces(value):
    match = re.search(r"\{([^{}]+,[^{}]+)\}", value)
    if not match:
        return [value]
    return [result for item in match[1].split(",") for result in
            expand_braces(value[:match.start()] + item + value[match.end():])]


def declared_paths(item, registry):
    paths = list(item.get("paths", []))
    paths += [registry["paths"][key] for key in item.get("registry_keys", [])]
    return list(dict.fromkeys(paths))


@functools.lru_cache(maxsize=4)
def path_index(tracked):
    """Directories that hold tracked files, so a declared directory resolves without the disk."""
    directories = set()
    for path in tracked:
        parent = PurePosixPath(path).parent
        while parent.name and parent.as_posix() not in directories:
            directories.add(parent.as_posix())
            parent = parent.parent
    return frozenset(directories)


def tracked_under(name, tracked, directories):
    """Tracked paths a declaration covers, read from Git's record and from nothing else.

    A plain path resolves to itself or, when it names a directory, to everything
    Git holds beneath it. A pattern resolves with the same glob semantics the
    filesystem would apply, matched against the index instead of the checkout.
    """
    name = name.rstrip("/")
    if not name:
        return set()
    if not re.search(r"[*?\[]", name):
        if name in tracked:
            return {name}
        return {p for p in tracked if p.startswith(name + "/")} if name in directories else set()
    matches = re.compile(glob.translate(name, recursive=True)).fullmatch
    covered = {p for p in tracked if matches(p)}
    for directory in directories:
        if matches(directory):
            covered.update(p for p in tracked if p.startswith(directory + "/"))
    return covered


def manifest_payloads(path):
    """Payload files a tracked pseudobulk transport manifest stands for."""
    try:
        manifest = json.loads((ROOT / path).read_text())
        if manifest.get("format") != "pseudobulk_csv":
            return set()
        parent = PurePosixPath(path).parent
        return {(parent / entry["file"]).as_posix() for entry in manifest["files"]}
    except (OSError, ValueError, KeyError, TypeError):
        return set()


def availability(item, registry, tracked):
    """State what this repository ships for a declared input.

    The label is a property of the commit, not of the working directory. A
    declared path counts as shipped only when Git tracks it, so an ignored or
    untracked payload reads as local-only in every checkout, whether or not the
    one in hand happens to hold a copy. The only bytes read from disk belong to
    tracked transport manifests, which every checkout of a commit shares.
    """
    declarations = declared_paths(item, registry)
    if not declarations:
        return ("External package/resource" if item.get("resources") else "See contract"), []
    tracked = frozenset(tracked)
    directories = path_index(tracked)
    shipped, virtual, declared, unshipped = set(), False, 0, False
    for declaration in declarations:
        if any(token in declaration for token in ("<", ">", "${", "file.path(")):
            virtual = True
            continue
        for name in expand_braces(declaration):
            if PurePosixPath(name).is_absolute():
                virtual = True
                continue
            declared += 1
            covered = tracked_under(name, tracked, directories)
            # A pseudobulk manifest represents every declared payload, rather
            # than only the small JSON descriptor itself.
            payloads = set().union(*(manifest_payloads(p) for p in covered
                                     if p.rpartition("/")[2] == "manifest.json"))
            shipped |= covered | (payloads & tracked)
            if not covered or payloads - tracked:
                unshipped = True
    if not declared:
        state = "External / runtime-supplied"
    elif not unshipped:
        state = "Shipped in Git"
    elif shipped:
        state = "Mixed: some files are local-only"
    else:
        state = "Local-only; restore or regenerate"
    if virtual and declared:
        state += "; also runtime/external paths"
    return state, sorted(shipped)


def cell(value):
    return str(value or "").replace("|", "\\|").replace("\n", "<br>")


def source_reference(value):
    match = re.fullmatch(r"(.+?):(\d+)(?:[-–](\d+))?", value)
    if not match:
        return value, ""
    anchor = "#L" + match[2] + ("-L" + match[3] if match[3] else "")
    return match[1], anchor


def code_paths(values):
    return "<br>".join(f"`{cell(p)}`" for p in values) or "See mode notes"


def display_paths(item, registry):
    values = list(item.get("paths", []))
    values += [f"registry:{key} → {registry['paths'][key]}" for key in item.get("registry_keys", [])]
    values += [f"resource:{name}" for name in item.get("resources", [])]
    return code_paths(values)


def csv_text(rows, fields):
    import io
    stream = io.StringIO(newline="")
    w = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    w.writeheader(); w.writerows(rows)
    return stream.getvalue()


def render(spec, registry, tracked, manuscript_links, recorded_availability=None):
    workflows = spec["workflows"]
    lines = ["# Workflow execution and data reference", "",
             f"Code audit: **{spec['audited_on']}**, working tree based on commit `{spec['source_commit']}`.", "",
             "Generated from [workflow_dependencies.json](workflow_dependencies.json). "
             "Use [PIPELINE.md](../PIPELINE.md) for the short execution map, the linked per-workflow plans for methods and "
             "the [manuscript index](../results/current_panels.md) for section, panel and table lookup. "
             "This reference distinguishes reading an existing result from producing it, and orchestration from data flow.", "",
             "**Availability records what Git tracks at this commit, not what one working copy holds, "
             "and it is not a full execution guarantee.** A path Git does not track reads as local-only "
             "whether or not a given checkout happens to hold a copy, so these labels are the same in every "
             "clone. A shipped derived result can be consumed without rerunning its producer. Local model caches and "
             "private/external inputs must be regenerated or restored as stated. Validation flags have the exact scope "
             "shown below; none is a substitute for a scientific reproduction run.", "",
             "**Numbering is not execution order.** Workflows 05 and 14 read the current zonal inputs directly. "
             "Workflow 17 provides an optional batch run and retrospective audit.", "",
             "## Workflow index", "",
             "| ID | Role | Entry point | Detailed plan |", "| --- | --- | --- | --- |"]
    catalog, edges = [], []
    for w in workflows:
        entries = "<br>".join(f"[{Path(p).name}](../{p})" for p in w["entrypoints"])
        plan = w.get("plan", "")
        plan_link = f"[{Path(plan).name}]({str(Path(plan).relative_to('docs'))})" if plan else "See notes"
        lines.append(f"| [{w['id']}](#workflow-{w['id'].lower()}) | {cell(w['status'])} | {entries} | {plan_link} |")
    for w in workflows:
        lines += ["", f"## Workflow {w['id']}", "", f"**{w['name']} — {w['status']}**", "", w["purpose"], "",
                  "**Entry:** " + "; ".join(f"`{p}`" for p in w["entrypoints"]), ""]
        for link in manuscript_links[w["id"]]:
            lines.extend([link, ""])
        lines += ["**Validation:** " + w["validation"], "", "**Writes / overwrite behavior:** " + w["overwrite"], ""]
        if w.get("calls"):
            lines += ["**Invokes other entries/phases:** " + ", ".join(f"`{p}`" for p in w["calls"]) + ". These are control-flow calls, not additional cohorts.", ""]
        lines += ["| Required input / role | File or registry key | Producer / mode | Availability and action |",
                  "| --- | --- | --- | --- |"]
        for item in w.get("inputs", []):
            state = (availability(item, registry, tracked)[0] if recorded_availability is None
                     else next(recorded_availability, ""))
            note = item.get("availability_note", "")
            lines.append(f"| {cell(item['name'])}<br>{cell(item.get('role', ''))} | {display_paths(item, registry)} | "
                         f"{cell(item.get('producer', 'curated'))}<br>{cell(item.get('mode', 'all'))} | {cell(state)}<br>{cell(note)} |")
            edges.append(dict(consumer=w["id"], input=item["name"], producer=item.get("producer", "curated"),
                              mode=item.get("mode", "all"), role=item.get("role", ""),
                              paths="; ".join(item.get("paths", [])), registry_keys="; ".join(item.get("registry_keys", [])),
                              resources="; ".join(item.get("resources", [])), availability=state, action=note))
        lines += ["", "| Output | Location | Mode |", "| --- | --- | --- |"]
        for item in w.get("outputs", []):
            lines.append(f"| {cell(item['name'])} | {display_paths(item, registry)} | {cell(item.get('mode', 'all'))} |")
        if w.get("commands"):
            lines += ["", "**Command examples** (not executed by this documentation audit):", ""]
            for command in w["commands"]:
                lines += [command["effect"], "", "```sh", command["command"], "```", ""]
        if w.get("notes"):
            lines += ["**Important distinctions:**", ""] + ["- " + note for note in w["notes"]] + [""]
        if w.get("evidence"):
            lines += ["**Code checked:** " + ", ".join(f"[{p}](../{source_reference(p)[0]}{source_reference(p)[1]})" for p in w["evidence"]) + ".", ""]
        catalog.append(dict(id=w["id"], name=w["name"], status=w["status"], entry="; ".join(w["entrypoints"]),
                            inputs="; ".join(i["name"] for i in w.get("inputs", [])),
                            outputs="; ".join(" / ".join(declared_paths(o, registry)) for o in w.get("outputs", [])),
                            dependency_note="; ".join(w.get("notes", [])), plan=w.get("plan", "")))
    return {REFERENCE: "\n".join(lines).rstrip() + "\n",
            CATALOG: csv_text(catalog, ["id", "name", "status", "entry", "inputs", "outputs", "dependency_note", "plan"]),
            EDGES: csv_text(edges, ["consumer", "input", "producer", "mode", "role", "paths", "registry_keys", "resources", "availability", "action"])}


def check_spec(spec, registry, tracked, shared_inventory=None):
    workflows = spec["workflows"]
    workflow_ids = {w["id"] for w in workflows}
    assert len(workflow_ids) == len(workflows), "Duplicate workflow ID"
    producer_ids = workflow_ids | {"curated", "external", "frozen"}
    covered = set()
    for w in workflows:
        for key in ("id", "name", "entrypoints", "purpose", "status", "validation", "overwrite"):
            assert w.get(key), (w.get("id"), "Missing contract", key)
        for call in w.get("calls", []):
            assert call in workflow_ids, (w["id"], "Unknown called workflow ID", call)
        for p in w["entrypoints"] + w.get("evidence", []) + ([w["plan"]] if w.get("plan") else []):
            path = source_reference(p)[0]
            exists = (ROOT / path).is_file() if shared_inventory is None else path in shared_inventory
            assert exists, (w["id"], "Missing source/document", p)
        covered.update(w["entrypoints"])
        for item in w.get("inputs", []) + w.get("outputs", []):
            for key in item.get("registry_keys", []):
                assert key in registry["paths"], (w["id"], "Unknown registry key", key)
        for item in w.get("inputs", []):
            assert item.get("paths") or item.get("registry_keys") or item.get("resources"), (w["id"], "Input has no file or resource location", item)
            assert item.get("producer") and item.get("mode") and item.get("role"), (w["id"], "Incomplete input contract", item)
            assert item["producer"] in producer_ids, (w["id"], "Unknown producer ID", item["producer"])
            if shared_inventory is None:
                state, _ = availability(item, registry, tracked)
                if state != "Shipped in Git":
                    assert item.get("availability_note"), (w["id"], "Missing restoration/generation note", item["name"], state)
                    assert not item["availability_note"].startswith("Tracked"), (
                        w["id"], "Input described as tracked is not in Git; correct its path", item["name"], state)
    paths = (shared_inventory if shared_inventory is not None else
             (p.relative_to(ROOT).as_posix() for p in (ROOT / "scripts/workflows").rglob("*") if p.is_file()))
    entries = {p for p in paths if p.startswith("scripts/workflows/") and Path(p).suffix.lower() in CODE_SUFFIXES}
    assert not (entries - covered), "Undocumented workflow entries: " + ", ".join(sorted(entries - covered))
    return {"workflows": len(workflows), "workflow_entry_files": len(entries),
            "input_groups": sum(len(w.get("inputs", [])) for w in workflows),
            "output_groups": sum(len(w.get("outputs", [])) for w in workflows),
            "source_and_registry_contracts_checked": True}


def build(check=False, shared=False):
    spec = json.loads(SPEC.read_text())
    registry = release()
    tracked = git_files("--cached")
    inventory = (tracked | git_files("--others", "--exclude-standard")) - git_files("--deleted")
    private = sorted(path for path in tracked if path.startswith(("results/runs/", "manuscript/")))
    assert not private, ("Local run or manuscript files must stay outside Git", private)
    shared_inventory = inventory if shared else None
    summary = check_spec(spec, registry, tracked, shared_inventory)
    workflows = {workflow["id"]: workflow for workflow in spec["workflows"]}
    navigation, inverse, manuscript_summary = build_manuscript_index(
        workflows, registry["paths"]["current_root"], shared_inventory)
    manuscript_text = MANUSCRIPT_SPEC.read_text(encoding="utf-8")
    manuscript = json.loads(manuscript_text)
    # The snapshot is recorded in docs/manuscript_index.json, which is tracked, so it
    # must be reproducible from tracked content alone. Untracked work in progress is
    # deliberately excluded here: folding it in makes a local build disagree with CI,
    # which only ever sees what was committed.
    snapshot, source_count = code_snapshot(spec["workflows"], tracked - git_files("--deleted"))
    snapshot_changed = manuscript.get("code_snapshot") != snapshot
    if check:
        assert not snapshot_changed, (
            "Stale code snapshot in docs/manuscript_index.json. Review the manuscript links and run "
            "python3 scripts/maintenance/build_workflow_documentation.py."
        )
    summary.update(check_canonical_panels(manuscript, inventory))
    recorded_availability = None
    if shared:
        # The repository shares the recorded availability ledger. Only a full
        # local checkout can inspect external payloads and compute those labels.
        with EDGES.open(encoding="utf-8", newline="") as stream:
            recorded_availability = iter([row["availability"] for row in csv.DictReader(stream)])
    outputs = render(spec, registry, tracked, inverse, recorded_availability)
    outputs[NAVIGATION] = navigation
    summary.update(manuscript_summary)
    if check:
        stale = [p.relative_to(ROOT).as_posix() for p, text in outputs.items()
                 if not p.exists() or p.read_text() != text]
        assert not stale, "Stale generated documentation: " + ", ".join(stale)
    else:
        for p, text in outputs.items():
            p.write_text(text)
        if snapshot_changed:
            MANUSCRIPT_SPEC.write_text(render_snapshot(manuscript_text, snapshot), encoding="utf-8")
    print(json.dumps(dict(summary, generated_documents=len(outputs), indexed_source_files=source_count,
                          check_only=check, shared_checkout=shared, scientific_models_run=False), indent=2))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="Check the full local documentation build without writing")
    mode.add_argument("--check-shared", action="store_true", help="Check the shared index and canon from a sparse checkout")
    args = p.parse_args()
    build(check=args.check or args.check_shared, shared=args.check_shared)
