"""Resolve recorded repository paths without rewriting frozen provenance records."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

# Canonical panels are PDF. Figure 5D also has an SVG, because Illustrator splits its PDF labels.
# Keep in step with manuscript_svg_panels in scripts/reports/manuscript_panel_io.R.
SVG_PANELS: set[str] = set()  # Figure 5D SVG dropped 21 December 2026 (James)


def panel_formats(reference):
    return {"pdf", "svg"} if reference in SVG_PANELS else {"pdf"}


def release(root=ROOT):
    return json.loads((Path(root) / "scripts/config/analysis_release.json").read_text())


def analysis_path(key, root=ROOT):
    return Path(root) / release(root)["paths"][key]


def analysis_current(component="", root=ROOT):
    registry = release(root)
    branch, sep, suffix = str(component).partition("/")
    location = registry.get("current_components", {}).get(branch, branch)
    return Path(root) / registry["paths"]["current_root"] / (location + sep + suffix)


def resolve_recorded_path(recorded, root=ROOT):
    root = Path(root).resolve()
    path = Path(recorded)
    if path.is_absolute():
        try:
            relative = path.relative_to(root).as_posix()
        except ValueError:
            # Frozen records were created in this named checkout on another host.
            marker = "/gonads_snRNAseq_and_lipidomics_analysis_refactored/"
            if marker not in path.as_posix():
                return path
            relative = path.as_posix().split(marker, 1)[1]
    else:
        relative = path.as_posix().removeprefix("./")
    for move in sorted(release(root).get("relocations", []), key=lambda x: -len(x["from"])):
        before = move["from"].rstrip("/")
        if relative == before or relative.startswith(before + "/"):
            suffix = relative[len(before):]
            relative = move["to"].rstrip("/") + suffix
            if "fallback" in move and not (root / relative).exists():
                archived = move["fallback"].rstrip("/") + suffix
                if (root / archived).exists():
                    relative = archived
            break
    return root / relative


def resolve_manifest_path(recorded, base, root=ROOT):
    """Support both portable bundle-relative and original production paths."""
    path = Path(recorded)
    if not path.is_absolute() and (Path(base) / path).exists():
        return Path(base) / path
    return resolve_recorded_path(recorded, root)
