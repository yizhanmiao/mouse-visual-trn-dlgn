"""Volumes and overlaps of all visual-TRN definitions; combined sector bitmask.

Outputs: tables/visual_trn_sectors.csv, tables/apex_sector_coverage.csv,
         masks/visual_trn_all_definitions_bitmask.nrrd
           (uint8; bit 0 apex landmark, bit 1 connectivity, bit 2 consensus all25, bit 3 consensus dLGN-specific 13)
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import nrrd
import pandas as pd

from common import (load_annotation, load_structures, region_mask, write_volume, dice,
                    MASKS, MAPS, TABLES, VOX_MM3, BREGMA_AP_MM, VOX_MM)

DEFS = [
    ("apex_landmark", "visual_trn_apex_landmark.nrrd", "TRN dorsal to the apex, sections caudal to bregma -0.85 mm"),
    ("apex_sokhadze_window", "visual_trn_apex_sokhadze_window.nrrd", "apex landmark, bregma -1.3 to -1.7 mm only (lower bound)"),
    ("apex_all_sections", "visual_trn_apex_all_sections.nrrd", "apex landmark in every TRN section (upper bound)"),
    ("connectivity", "visual_trn_connectivity.nrrd", "visual > non-visual projection density, winner-take-all"),
    ("consensus_all25", "visual_trn_consensus_all25.nrrd", ">= 13 of 25 dLGN-injection experiments"),
    ("consensus_dlgnspecific13", "visual_trn_consensus_dlgnspecific13.nrrd", ">= 7 of 13 dLGN-specific experiments"),
]

if __name__ == "__main__":
    ann, hdr = load_annotation()
    S = load_structures()
    present = set(np.unique(ann).tolist())
    rt = region_mask(ann, S, "RT", present)
    M = {k: nrrd.read(str(MASKS / f))[0].astype(bool) for k, f, _ in DEFS}
    c_all = nrrd.read(str(MAPS / "trn_dlgn_label_count_all25.nrrd"))[0]
    c_syp = nrrd.read(str(MAPS / "trn_dlgn_label_count_sypegfp4.nrrd"))[0]
    extra = {"consensus_all25_ge25pct": (rt & (c_all >= 7), ">= 7 of 25 experiments (permissive)"),
             "sypegfp_ge3of4": (rt & (c_syp >= 3), ">= 3 of 4 terminal-only experiments")}
    rows = []
    for k, m, desc in [(k, M[k], d) for k, _, d in DEFS] + [(k, v[0], v[1]) for k, v in extra.items()]:
        rows.append(dict(definition=k, description=desc, vox_perhemi=int(m.sum()), mm3_perhemi=m.sum() * VOX_MM3,
                         mm3_bilateral=2 * m.sum() * VOX_MM3, frac_of_TRN=m.sum() / rt.sum(),
                         dice_vs_connectivity=dice(m, M["connectivity"]), dice_vs_apex=dice(m, M["apex_landmark"]),
                         frac_inside_apex=(m & M["apex_landmark"]).sum() / m.sum()))
    T = pd.DataFrame(rows)
    T.to_csv(TABLES / "visual_trn_sectors.csv", index=False)

    A = M["apex_landmark"]
    cov = []
    for k, m in [("consensus_all25_ge25pct", extra["consensus_all25_ge25pct"][0]), ("consensus_all25", M["consensus_all25"]),
                 ("consensus_dlgnspecific13", M["consensus_dlgnspecific13"]), ("sypegfp_ge3of4", extra["sypegfp_ge3of4"][0])]:
        miss = np.nonzero(A & ~m)[0]
        cov.append(dict(definition=k, frac_of_apex_sector_covered=(A & m).sum() / A.sum(),
                        frac_of_uncovered_rostral_to_bregma_minus1p2=float(((BREGMA_AP_MM - miss * VOX_MM) > -1.2).mean())))
    pd.DataFrame(cov).to_csv(TABLES / "apex_sector_coverage.csv", index=False)

    bm = (M["apex_landmark"].astype(np.uint8) | (M["connectivity"].astype(np.uint8) << 1)
          | (M["consensus_all25"].astype(np.uint8) << 2) | (M["consensus_dlgnspecific13"].astype(np.uint8) << 3))
    write_volume(MASKS / "visual_trn_all_definitions_bitmask.nrrd", bm, hdr,
                 "bit0 apex landmark, bit1 connectivity, bit2 consensus all25, bit3 consensus dLGN-specific13", np.uint8)
    print(T[["definition", "mm3_perhemi", "frac_of_TRN", "dice_vs_connectivity", "frac_inside_apex"]].round(3).to_string(index=False))
    print(pd.DataFrame(cov).round(3).to_string(index=False))
