"""Read view-by-factor variance and the sample count from the selected MOFA model."""

import argparse
import csv
import sys

import h5py


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model")
    args = parser.parse_args()
    with h5py.File(args.model, "r") as model:
        views = model["views/views"].asstr()[:]
        variance = model["variance_explained/r2_per_factor/single_group"][:]
        samples = model["samples/single_group"].asstr()[:]
        scores = model["expectations/Z/single_group"]
        if variance.shape != (len(views), scores.shape[0]) or scores.shape[1] != len(samples):
            raise ValueError("MOFA model views, factors and sample dimensions do not agree")
        if len(set(views)) != len(views) or len(set(samples)) != len(samples):
            raise ValueError("MOFA view names and sample IDs must be unique")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("view", "factor", "variance_percent", "n_samples"))
    for view, values in zip(views, variance):
        for index, value in enumerate(values, start=1):
            writer.writerow((view, f"Factor{index}", value, len(samples)))


if __name__ == "__main__":
    main()
