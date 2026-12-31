"""One-off preparation for Figure 4E: transcripts per 10 x 10 um bin in its two fields.

  python -s scripts/core/xenium/xenium_marker_density.py TRANSCRIPTS OUTDIR

TRANSCRIPTS is transcripts.parquet of BioImage Archive S-BIAD3448. The published table is
data/Xenium/image_panels/panel_data/marker_density.csv.gz; a redraw does not need this script. It needs pyarrow,
which scripts/core/xenium/environment.yml does not hold.

The bins are those of the Xenium Explorer density exports: 10 x 10 um from the slide origin, transcripts of quality
value 20 or more. The Aox3 counts
equal the colour steps of its two exports (data/Xenium/image_panels/source_images) in every bin.

  gene, sex, x_um, y_um     the bin's top left corner on the slide
  transcripts               bins without transcripts are left out
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.dataset as ds
import pyarrow.compute as pc

FIELDS = {"female": (8312.0, 1460.5, 1131.0, 1131.0), "male": (2344.0, 1460.5, 1131.0, 1131.0)}
GENES = ["Gls2", "Aox3"]
BIN_UM, MIN_QV = 10, 20


def density(transcripts, genes):
    data, out = ds.dataset(transcripts, format="parquet"), []
    x, y = pc.field("x_location"), pc.field("y_location")
    for sex, (x0, y0, w, h) in FIELDS.items():
        # whole bins, so that the bins cut by the edge of the field are counted in full
        a, b = (np.floor(v / BIN_UM) * BIN_UM for v in (x0, y0))
        c, d = (np.ceil(v / BIN_UM) * BIN_UM for v in (x0 + w, y0 + h))
        t = data.to_table(columns=["feature_name", "x_location", "y_location", "qv"],
                          filter=(x >= a) & (x < c) & (y >= b) & (y < d)).to_pandas()
        t["feature_name"] = [g.decode() if isinstance(g, bytes) else g for g in t.feature_name]
        t = t[(t.qv >= MIN_QV) & t.feature_name.isin(genes)]
        t = t.assign(gene=t.feature_name, sex=sex, x_um=(t.x_location // BIN_UM * BIN_UM).astype(int),
                     y_um=(t.y_location // BIN_UM * BIN_UM).astype(int))
        out.append(t.groupby(["gene", "sex", "x_um", "y_um"]).size().rename("transcripts").reset_index())
    return pd.concat(out).sort_values(["gene", "sex", "y_um", "x_um"], ignore_index=True)


if __name__ == "__main__":
    table = density(sys.argv[1], GENES)
    assert set(table.gene) == set(GENES), "a gene has no transcripts in the fields"
    table.to_csv(Path(sys.argv[2]) / "marker_density.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    print(table.groupby(["gene", "sex"]).transcripts.agg(["sum", "max"]))
