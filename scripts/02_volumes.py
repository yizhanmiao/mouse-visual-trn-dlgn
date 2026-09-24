"""Per-hemisphere and bilateral CCF v3 volumes of dLGN subdivisions, TRN and context structures.

Output: tables/volumes_ccf.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from common import load_annotation, load_structures, descendant_ids, VOX_MM3, TABLES

STRUCTS = ["LGd", "LGd-co", "LGd-sh", "LGd-ip", "RT", "LGv", "IGL", "LP", "TH"]

if __name__ == "__main__":
    ann, _ = load_annotation()
    S = load_structures()
    present = set(np.unique(ann).tolist())
    mid = ann.shape[2] // 2
    rows = []
    for acr in STRUCTS:
        ids = descendant_ids(S, acr, present)
        m = np.isin(ann, ids)
        L, R = int(m[:, :, :mid].sum()), int(m[:, :, mid:].sum())
        s = next(x for x in S if x["acronym"] == acr)
        rows.append(dict(acronym=acr, name=s["name"], id=s["id"], n_labels=len(ids),
                         vox_left=L, vox_right=R, vox_total=L + R,
                         mm3_left=L * VOX_MM3, mm3_right=R * VOX_MM3,
                         mm3_perhemi=(L + R) / 2 * VOX_MM3, mm3_bilateral=(L + R) * VOX_MM3))
    df = pd.DataFrame(rows)
    parts = df.set_index("acronym").loc[["LGd-co", "LGd-sh", "LGd-ip"], "vox_total"].sum()
    assert parts == df.set_index("acronym").loc["LGd", "vox_total"], "dLGN subdivisions do not sum to parent"
    df.to_csv(TABLES / "volumes_ccf.csv", index=False)
    print(df[["acronym", "mm3_perhemi", "mm3_bilateral"]].round(4).to_string(index=False))
