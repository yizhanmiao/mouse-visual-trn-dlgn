"""Neuron numbers per hemisphere with Monte Carlo uncertainty (2 x 10^5 draws).

Counts = published totals x atlas volume fractions (never a density from one source times a volume
from another):
  dLGN total   21,193 +/- 2,264 SD (Evangelio et al. 2018, stereology, 10 hemispheres / 5 male C57BL/6)
  interneurons uniform 5.6% (direct GABA count, same study) to 10.4% (Blue Brain Cell Atlas v2)
  dLGN subdivisions: CCF v3 volume fractions, +/-10% (normal SD)
  TRN          Blue Brain Cell Atlas v2 density x CCF v3 right-TRN volume x correction c,
               c ~ U(1, 21,193 / atlas dLGN count on the atlas's own volume)
  visual share connectivity: U(threshold-only variants at 0.40 and 0.15, rounded to 3 dp)
               apex landmark: N(fraction, 10% SD); consensus sectors: triangular(75%, 50%, 25% agreement)
All definitions share the same draws for every other input.

Output: tables/neuron_estimates.csv (median, 5th and 95th percentile)
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from common import TABLES, RODARIE_XLSX, VOX_MM3

N_DLGN, SD_DLGN, F_IN_LO, F_IN_HI, NS = 21193.0, 2264.0, 0.056, 0.104, 200_000

if __name__ == "__main__":
    V = pd.read_csv(TABLES / "volumes_ccf.csv").set_index("acronym")
    sect = pd.read_csv(TABLES / "visual_trn_sectors.csv").set_index("definition")
    thr = pd.read_csv(TABLES / "connectivity_threshold_variants.csv").set_index("variant")
    lev = pd.read_csv(TABLES / "consensus_levels.csv").set_index(["set", "level"]).frac_of_TRN
    bb = pd.read_excel(RODARIE_XLSX, sheet_name="Densities BBCAv2")
    rt_row = bb[bb["Brain region"] == "Reticular nucleus of the thalamus"].iloc[0]
    lgd_row = bb[bb["Brain region"] == "Dorsal part of the lateral geniculate complex"].iloc[0]

    vh = V.mm3_perhemi
    rt_vol = V.loc["RT", "vox_right"] * VOX_MM3                       # right-hemisphere TRN, CCF v3
    calib = N_DLGN / (lgd_row["Neuron [mm^-3]"] * lgd_row["Volumes [mm^3]"] / 2)
    vc_lo = round(thr.loc["threshold only, visual > 0.4", "frac_of_TRN"], 3)
    vc_hi = round(thr.loc["threshold only, visual > 0.15", "frac_of_TRN"], 3)
    va = round(sect.loc["apex_landmark", "frac_of_TRN"], 3)

    rng = np.random.default_rng(20260924)
    c = rng.uniform(1.0, calib, NS)
    N_RT = rt_row["GAD67 [mm^-3]"] * rt_vol * c                        # TRN is fully GABAergic in the atlas
    N_dLGN = rng.normal(N_DLGN, SD_DLGN, NS)
    f_IN = rng.uniform(F_IN_LO, F_IN_HI, NS)
    f = {k: rng.normal(vh[k] / vh["LGd"], 0.10 * vh[k] / vh["LGd"], NS) for k in ("LGd-co", "LGd-sh", "LGd-ip")}
    f_vc = rng.uniform(vc_lo, vc_hi, NS)
    f_va = rng.normal(va, 0.1 * va, NS)
    rng2 = np.random.default_rng(20260925)
    f_c25 = rng2.triangular(lev[("all25", .75)], lev[("all25", .5)], lev[("all25", .25)], NS)
    f_c13 = rng2.triangular(lev[("dlgnspecific13", .75)], lev[("dlgnspecific13", .5)], lev[("dlgnspecific13", .25)], NS)
    TC = N_dLGN * (1 - f_IN)

    draws = {"dLGN total neurons": N_dLGN, "dLGN thalamocortical neurons": TC, "dLGN GABAergic interneurons": N_dLGN * f_IN,
             "dLGN-core thalamocortical neurons": TC * f["LGd-co"], "dLGN-shell thalamocortical neurons": TC * f["LGd-sh"],
             "dLGN-ip thalamocortical neurons": TC * f["LGd-ip"], "TRN total neurons": N_RT}
    sectors = {"apex landmark": f_va, "connectivity": f_vc, "25-experiment consensus": f_c25, "13 dLGN-specific consensus": f_c13}
    for k, fv in sectors.items():
        draws[f"visual TRN neurons ({k})"] = N_RT * fv
    for k, fv in sectors.items():
        draws[f"ratio visual TRN ({k}) : dLGN-core relay"] = N_RT * fv / (TC * f["LGd-co"])
        draws[f"ratio visual TRN ({k}) : whole-dLGN relay"] = N_RT * fv / TC
    est = pd.DataFrame([dict(quantity=k, median=np.median(v), p5=np.percentile(v, 5), p95=np.percentile(v, 95))
                        for k, v in draws.items()])
    est.to_csv(TABLES / "neuron_estimates.csv", index=False)
    print(f"atlas correction upper limit = {calib:.3f}; connectivity share U({vc_lo}, {vc_hi}); apex share {va}")
    print(est.to_string(index=False, float_format=lambda x: f"{x:,.3f}" if abs(x) < 10 else f"{x:,.0f}"))
