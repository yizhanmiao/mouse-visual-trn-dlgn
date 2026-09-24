"""Connectivity-defined visual TRN sector (winner-take-all over modality-specific projection density).

For each experiment in inputs/connectivity_sector_experiments.csv the projection density is divided by
the experiment's summed injection density and mirrored so the injection lies in the right hemisphere.
Maps are averaged within modality, smoothed (Gaussian sigma = 2 voxels = 50 um) and scaled to each
modality's 99th percentile inside the right TRN. A right-TRN voxel is visual when
max(visual cortex L6, dLGN) > max(somatosensory, auditory, motor) and > 0.10; the largest 6-connected
component is kept. Threshold-only variants (visual > t, no competitor) give the sensitivity range.

Outputs: masks/visual_trn_connectivity.nrrd, tables/connectivity_threshold_variants.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import nrrd
import pandas as pd
from scipy import ndimage as ndi

from common import (load_annotation, load_structures, region_mask, thalamus_box, write_volume, uncrop,
                    GRID, INPUTS, MASKS, TABLES, VOX_MM3)

VISUAL, NONVISUAL = ("visual_ctx_L6", "lgd_tc"), ("somato_ctx_L6", "aud_ctx_L6", "motor_ctx_L6")
FLOOR, SIGMA = 0.10, 2.0


def load_norm(eid, mid, box):
    p, _ = nrrd.read(str(GRID / f"{eid}_projection_density.nrrd"))
    q, _ = nrrd.read(str(GRID / f"{eid}_injection_density.nrrd"))
    ml = np.nonzero(q > 0.5)[2]
    right = (np.median(ml) >= mid) if ml.size else True
    if not right:
        p = p[:, :, ::-1]
    return p[box] / float(q.sum())


if __name__ == "__main__":
    ann, hdr = load_annotation()
    S = load_structures()
    present = set(np.unique(ann).tolist())
    mid = ann.shape[2] // 2
    box = thalamus_box(ann, S, present, margin=16)       # > 4 sigma, so smoothing inside TRN is unaffected
    rt = region_mask(ann, S, "RT", present)[box]
    exps = pd.read_csv(INPUTS / "connectivity_sector_experiments.csv")
    scaled = {}
    for mod, g in exps.groupby("modality"):
        m = np.mean([load_norm(e, mid, box) for e in g.experiment_id], axis=0)
        s = ndi.gaussian_filter(m, sigma=SIGMA)
        scaled[mod] = s / np.percentile(s[rt], 99)
    vis = np.maximum.reduce([scaled[k] for k in VISUAL])
    nonvis = np.maximum.reduce([scaled[k] for k in NONVISUAL])
    raw = rt & (vis > nonvis) & (vis > FLOOR)
    lab, n = ndi.label(raw)
    sizes = ndi.sum(raw, lab, range(1, n + 1))
    conn = lab == (int(np.argmax(sizes)) + 1)
    write_volume(MASKS / "visual_trn_connectivity.nrrd", uncrop(conn, box, ann.shape, np.uint8), hdr,
                 "visual TRN, connectivity winner-take-all (right hemisphere, CCF v3 25 um)", np.uint8)
    rows = [dict(variant="winner-take-all, largest component", vox=int(conn.sum()))]
    for t in (0.15, 0.25, 0.40):
        rows.append(dict(variant=f"threshold only, visual > {t}", vox=int((rt & (vis > t)).sum())))
    df = pd.DataFrame(rows)
    df["mm3_perhemi"] = df.vox * VOX_MM3
    df["frac_of_TRN"] = df.vox / rt.sum()
    df.to_csv(TABLES / "connectivity_threshold_variants.csv", index=False)
    print(df.round(4).to_string(index=False), f"\nlargest component = {sizes.max() / sizes.sum():.3f} of raw")
