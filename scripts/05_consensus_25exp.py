"""Integrate TRN labelling across the 25 Allen experiments with dLGN injections (inputs/lgd_injection_experiments.csv).

Per experiment: left-hemisphere injections (injection x-coordinate <= 5700 um) are mirrored to the right;
a right-TRN voxel is labelled if projection density > 0.01 and it is not an injection-site voxel
(injection density > 0.01, dilated by one voxel). Counting labelled experiments per voxel gives the
consensus maps. dLGN-specific subset: >= 70% of the injection inside LGd, no RT in the listed injection
structures, not a GABAergic (Gad2) Cre line. Terminal-only subset: product 36 (synaptophysin-EGFP).

Outputs
  maps/trn_dlgn_label_count_all25.nrrd          uint8 0-25   experiments labelling each voxel
  maps/trn_dlgn_label_count_dlgnspecific13.nrrd uint8 0-13
  maps/trn_dlgn_label_count_sypegfp4.nrrd       uint8 0-4
  maps/trn_dlgn_label_bits.nrrd                 uint32 bit i = experiment with bit=i in tables/lgd_experiments_key.csv
  maps/trn_dlgn_label_normmean_all25.nrrd       float32 mean of per-experiment density scaled to its TRN 99.5th pct
  maps/trn_dlgn_consensus_levels.nrrd           uint8 0 outside TRN, 1 unlabelled, 2 by 1-6/25, 3 by 7-12/25, 4 by >=13/25
  masks/visual_trn_consensus_all25.nrrd         >= 13 of 25 experiments
  masks/visual_trn_consensus_dlgnspecific13.nrrd >= 7 of 13 dLGN-specific experiments
  tables/lgd_experiments_key.csv, tables/consensus_levels.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import json
import re

import numpy as np
import nrrd
import pandas as pd
from scipy import ndimage as ndi

from common import (load_annotation, load_structures, region_mask, thalamus_box, write_volume, uncrop,
                    GRID, INPUTS, MAPS, MASKS, TABLES)

T_LABEL, T_INJ, MIDLINE_UM = 0.01, 0.01, 5700

if __name__ == "__main__":
    ann, hdr = load_annotation()
    S = load_structures()
    present = set(np.unique(ann).tolist())
    box = thalamus_box(ann, S, present, margin=8)
    rt = region_mask(ann, S, "RT", present)[box]
    lgd = region_mask(ann, S, "LGd", present)[box]

    X = pd.read_csv(INPUTS / "lgd_injection_experiments.csv")
    X["inj_acr"] = X["injection-structures"].apply(lambda s: re.findall(r'"abbreviation"=>"([^"]+)"', s))
    X["hemi"] = X["injection-coordinates"].apply(lambda s: "R" if json.loads(s)[2] > MIDLINE_UM else "L")

    B, P, rows = {}, {}, []
    for bit, r in X.iterrows():
        eid, line = int(r["id"]), r["transgenic-line"] if isinstance(r["transgenic-line"], str) else ""
        p, _ = nrrd.read(str(GRID / f"{eid}_projection_density.nrrd"))
        q, _ = nrrd.read(str(GRID / f"{eid}_injection_density.nrrd"))
        if r["hemi"] == "L":
            p, q = p[:, :, ::-1], q[:, :, ::-1]
        pc, qc = p[box].astype(np.float32), q[box].astype(np.float32)
        inj = ndi.binary_dilation(qc > T_INJ, iterations=1)
        B[eid] = (pc > T_LABEL) & rt & ~inj
        P[eid] = pc
        rows.append(dict(bit=bit, id=eid, line=line or np.nan, product=int(r["product-id"]), hemi=r["hemi"],
                         inj_vol_mm3=r["injection-volume"], inj_in_LGd=float(qc[lgd].sum() / max(qc.sum(), 1e-9)),
                         inj_RT="RT" in r["inj_acr"], gabaergic_line="Gad2" in line,
                         terminal_label=int(r["product-id"]) == 36,
                         rt_mean_density=float(pc[rt].mean()), rt_labelled_frac=float(B[eid][rt].mean())))
    K = pd.DataFrame(rows)
    K["lgd_specific"] = (K.inj_in_LGd >= 0.70) & ~K.inj_RT & ~K.gabaergic_line
    K["experiment_url"] = "https://connectivity.brain-map.org/projection/experiment/" + K.id.astype(str)
    K.to_csv(TABLES / "lgd_experiments_key.csv", index=False)

    ids_all = list(K.id); ids_spec = list(K.id[K.lgd_specific]); ids_syp = list(K.id[K.terminal_label])
    count = lambda ids: np.sum([B[e] for e in ids], axis=0).astype(np.uint8)
    c_all, c_spec, c_syp = count(ids_all), count(ids_spec), count(ids_syp)
    bits = np.zeros(rt.shape, np.uint32)
    for r in K.itertuples():
        bits |= B[r.id].astype(np.uint32) << np.uint32(r.bit)
    acc, n = np.zeros(rt.shape, np.float32), 0
    for e in ids_all:
        s = np.percentile(P[e][rt], 99.5)
        if s > 0:
            acc += np.clip(P[e] / s, 0, 1) * rt
            n += 1
    normmean = acc / n
    levels = np.zeros(rt.shape, np.uint8)
    levels[rt] = 1
    levels[rt & (c_all >= 1)] = 2
    levels[rt & (c_all >= 7)] = 3
    levels[rt & (c_all >= 13)] = 4

    sh = ann.shape
    out = [
        (MAPS / "trn_dlgn_label_count_all25.nrrd", c_all, np.uint8, "experiments (of 25) labelling each right-TRN voxel"),
        (MAPS / "trn_dlgn_label_count_dlgnspecific13.nrrd", c_spec, np.uint8, "dLGN-specific experiments (of 13) labelling each voxel"),
        (MAPS / "trn_dlgn_label_count_sypegfp4.nrrd", c_syp, np.uint8, "synaptophysin-EGFP experiments (of 4) labelling each voxel"),
        (MAPS / "trn_dlgn_label_bits.nrrd", bits, np.uint32, "bit i set if experiment bit=i (lgd_experiments_key.csv) labels the voxel"),
        (MAPS / "trn_dlgn_label_normmean_all25.nrrd", normmean, np.float32, "mean scaled projection density over 25 experiments"),
        (MAPS / "trn_dlgn_consensus_levels.nrrd", levels, np.uint8, "0 outside TRN; 1 unlabelled; 2 by 1-6/25; 3 by 7-12/25; 4 by >=13/25"),
        (MASKS / "visual_trn_consensus_all25.nrrd", rt & (c_all >= 13), np.uint8, "visual TRN, >=13 of 25 dLGN-injection experiments"),
        (MASKS / "visual_trn_consensus_dlgnspecific13.nrrd", rt & (c_spec >= 7), np.uint8, "visual TRN, >=7 of 13 dLGN-specific experiments"),
    ]
    for path, arr, dt, desc in out:
        write_volume(path, uncrop(arr, box, sh, dt), hdr, desc + " (right hemisphere, CCF v3 25 um)", dt)

    lev = [dict(set=name, level=q, min_experiments=int(np.ceil(q * n_)), frac_of_TRN=float(((c >= np.ceil(q * n_)) & rt).sum() / rt.sum()))
           for name, c, n_ in [("all25", c_all, 25), ("dlgnspecific13", c_spec, 13), ("sypegfp4", c_syp, 4)]
           for q in (0.25, 0.5, 0.75)]
    pd.DataFrame(lev).to_csv(TABLES / "consensus_levels.csv", index=False)
    print(f"experiments: {len(ids_all)} | dLGN-specific: {len(ids_spec)} | SypEGFP: {len(ids_syp)}")
    print(pd.DataFrame(lev).round(4).to_string(index=False))
