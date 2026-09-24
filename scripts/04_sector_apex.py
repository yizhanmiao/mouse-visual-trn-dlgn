"""Apex-landmark visual TRN sector (after Sokhadze, Campbell & Guido 2019, Eur J Neurosci 49:978-989).

In each coronal section the right-hemisphere TRN mask is skeletonised; skeleton pixels are ordered into
a path between the two geodesically most distant endpoints (double-sweep BFS, 8-connectivity); the path
is smoothed with a moving average (7 points) and discrete curvature is computed. The apex is the
curvature maximum within the central 60% of the path. TRN voxels dorsal to the apex are visual.

Outputs: masks/visual_trn_apex_landmark.nrrd          (sections caudal to bregma -0.85 mm; used in the paper)
         masks/visual_trn_apex_sokhadze_window.nrrd   (bregma -1.3 to -1.7 mm, sections sampled by Sokhadze et al.)
         masks/visual_trn_apex_all_sections.nrrd      (every TRN section; upper bound, includes non-visual rostral TRN)
         tables/trn_apex_per_section.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

from collections import deque

import numpy as np
import pandas as pd
from skimage.morphology import skeletonize

from common import load_annotation, load_structures, region_mask, write_volume, MASKS, TABLES, VOX_MM, BREGMA_AP_MM


def centerline(mask2d):
    pts = np.array(np.nonzero(skeletonize(mask2d))).T
    if len(pts) < 12:
        return None
    key = {tuple(p): i for i, p in enumerate(pts)}
    nb = [[key[(p[0] + dy, p[1] + dx)] for dy in (-1, 0, 1) for dx in (-1, 0, 1)
           if (dy or dx) and (p[0] + dy, p[1] + dx) in key] for p in pts]

    def bfs(s):
        d, par, q = {s: 0}, {s: None}, deque([s])
        while q:
            u = q.popleft()
            for v in nb[u]:
                if v not in d:
                    d[v], par[v] = d[u] + 1, u
                    q.append(v)
        return max(d, key=d.get), par

    a, _ = bfs(0)
    b, par = bfs(a)
    path, cur = [], b
    while cur is not None:
        path.append(cur)
        cur = par[cur]
    return pts[path[::-1]]


def apex(mask2d, smooth=7):
    cl = centerline(mask2d)
    if cl is None or len(cl) < 25:
        return None
    k = min(smooth, (len(cl) // 4) * 2 + 1)
    ker = np.ones(k) / k
    ys = np.convolve(cl[:, 0].astype(float), ker, mode="valid")
    xs = np.convolve(cl[:, 1].astype(float), ker, mode="valid")
    dy, dx = np.gradient(ys), np.gradient(xs)
    kappa = np.abs(dx * np.gradient(dy) - dy * np.gradient(dx)) / (dx * dx + dy * dy) ** 1.5
    lo, hi = int(0.2 * len(kappa)), int(0.8 * len(kappa))
    if hi - lo < 3:
        return None
    i = lo + int(np.argmax(kappa[lo:hi]))
    return float(ys[i]), float(xs[i]), float(kappa[i])


def bregma_to_ap(b):
    return int(round((BREGMA_AP_MM - b) / VOX_MM))


if __name__ == "__main__":
    ann, hdr = load_annotation()
    S = load_structures()
    present = set(np.unique(ann).tolist())
    mid = ann.shape[2] // 2
    rt = region_mask(ann, S, "RT", present)
    rows = []
    for ap in np.nonzero(rt.sum(axis=(1, 2)) > 40)[0]:
        a = apex(rt[ap])
        if a:
            rows.append(dict(ap_idx=int(ap), ap_ccf_mm=round(ap * VOX_MM, 3), bregma_mm=round(BREGMA_AP_MM - ap * VOX_MM, 3),
                             apex_dv_idx=round(a[0], 1), apex_depth_mm=round(a[0] * VOX_MM, 3),
                             apex_ml_from_midline_mm=round((a[1] - mid) * VOX_MM, 3),
                             curvature=round(a[2], 3), trn_voxels_in_section=int(rt[ap].sum())))
    T = pd.DataFrame(rows)
    T.to_csv(TABLES / "trn_apex_per_section.csv", index=False)
    apex_dv = dict(zip(T.ap_idx, T.apex_dv_idx))

    def sector(ap_lo, ap_hi):
        m = np.zeros_like(rt)
        for ap, dv in apex_dv.items():
            if ap_lo <= ap <= ap_hi:
                sl = rt[ap].copy()
                sl[int(round(dv)):, :] = False
                m[ap] = sl
        return m

    variants = {
        "visual_trn_apex_landmark.nrrd": (sector(bregma_to_ap(-0.85), bregma_to_ap(-1.90)),
                                          "visual TRN, apex landmark, sections caudal to bregma -0.85 mm"),
        "visual_trn_apex_sokhadze_window.nrrd": (sector(bregma_to_ap(-1.30), bregma_to_ap(-1.70)),
                                                 "visual TRN, apex landmark, bregma -1.3 to -1.7 mm only"),
        "visual_trn_apex_all_sections.nrrd": (sector(0, 10 ** 6),
                                              "visual TRN, apex landmark applied to every TRN section (upper bound)"),
    }
    for fn, (m, desc) in variants.items():
        write_volume(MASKS / fn, m, hdr, desc + " (right hemisphere, CCF v3 25 um)", np.uint8)
        print(f"{fn}: {int(m.sum())} voxels = {m.sum() / rt.sum():.3f} of right TRN")
