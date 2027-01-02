"""Stage the released atlas and whole-section FISH exports without rerunning the assays."""

import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import tempfile

from index_manuscript_replays import ROOT, RUNS, input_ledger, panel_formats


def stage(destination):
    if RUNS.resolve() not in destination.parents or destination.exists():
        raise ValueError("Use a fresh directory under results/runs/")
    canon = ROOT / "results/figure_panels"
    with (canon / "panel_manifest.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    current = ROOT / "results/current"
    releases = [
        ("atlas", current / "02_gonadal_sex_and_hepatocyte_gene_expression/fcg_atlas",
         "S3A S3B S3C S3D S3E S3F S3G S3H"),
        ("fish", current / "04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish", "S13H"),
    ]
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        for name, release, labels in releases:
            run = Path(tmp) / "snapshot" / name
            (run / "panels").mkdir(parents=True)
            (run / "source_data").mkdir()
            shutil.copyfile(input_ledger(release), run / "input_sha256.csv")
            shutil.copyfile(release / "README.md", run / "README.md")
            sources = release if name == "atlas" else release / "source_data"
            for label in labels.split():
                files = [r for r in rows if r["reference"] == "Fig" + label]
                data = list(sources.glob(f"Figure{label}_*.csv"))
                if not data or sorted(r["format"] for r in files) != sorted(panel_formats("Fig" + label)):
                    raise ValueError(f"Incomplete release for {label}")
                for path in data:
                    shutil.copy(path, run / "source_data")
                for row in files:
                    path = canon / row["file"]
                    if path.resolve().parent.parent != canon or hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
                        raise ValueError(f"Unexpected canon file for {label}")
                    shutil.copy(path, run / "panels")
        (Path(tmp) / "snapshot").rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    stage(parser.parse_args().output.resolve())
