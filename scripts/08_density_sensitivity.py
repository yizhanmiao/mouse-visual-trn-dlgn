"""One-at-a-time sensitivity of the visual TRN : dLGN-core ratio (13 dLGN-specific sector) to density choices.

The central row uses the Monte Carlo medians (tables/neuron_estimates.csv). Each other row changes one
input and scales the central visual-TRN and dLGN-core values by the factor that change implies, so that
ratio = visual TRN neurons / dLGN-core relay neurons in every row.

Output: tables/density_sensitivity.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd

from common import TABLES, RODARIE_XLSX, VOX_MM3

if __name__ == "__main__":
    V = pd.read_csv(TABLES / "volumes_ccf.csv").set_index("acronym")
    est = pd.read_csv(TABLES / "neuron_estimates.csv").set_index("quantity")
    sect = pd.read_csv(TABLES / "visual_trn_sectors.csv").set_index("definition")
    bb = pd.read_excel(RODARIE_XLSX, sheet_name="Densities BBCAv2")
    rt = bb[bb["Brain region"] == "Reticular nucleus of the thalamus"].iloc[0]
    lg = bb[bb["Brain region"] == "Dorsal part of the lateral geniculate complex"].iloc[0]
    d_rt, d_lgd = float(rt["Neuron [mm^-3]"]), float(lg["Neuron [mm^-3]"])
    v_rt, v_lgd = V.loc["RT", "mm3_perhemi"], V.loc["LGd", "mm3_perhemi"]
    v_rt_bb, v_lgd_bb = float(rt["Volumes [mm^3]"]) / 2, float(lg["Volumes [mm^3]"]) / 2
    f_core0 = V.loc["LGd-co", "mm3_perhemi"] / v_lgd
    f_vis = sect.loc["consensus_dlgnspecific13", "frac_of_TRN"]
    N0, FIN0, NRT0 = 21193.0, 0.08, est.loc["TRN total neurons", "median"]
    c_ccf, c_bb = N0 / (d_lgd * v_lgd), N0 / (d_lgd * v_lgd_bb)
    RAT_TRN_DENSITY = 49680.0     # neurons/mm3, rat (Meyer et al. 2013, via Keller et al. 2018)

    def pt(nrt=NRT0, nlgd=N0, fin=FIN0, fcore=f_core0):
        return nrt * f_vis, nlgd * (1 - fin) * fcore
    cases = [
        ("central", "central estimate", {}),
        ("TRN density", "no atlas correction (x 1.00)", dict(nrt=d_rt * v_rt)),
        ("TRN density", f"atlas correction x {c_ccf:.2f}, CCF volumes throughout", dict(nrt=d_rt * v_rt * c_ccf)),
        ("TRN density", f"atlas correction x {c_bb:.2f}, atlas's own volumes", dict(nrt=d_rt * v_rt_bb * c_bb)),
        ("TRN density", "rat TRN density instead of atlas", dict(nrt=RAT_TRN_DENSITY * v_rt)),
        ("dLGN relay cells", "interneurons 5.6% (direct GABA count)", dict(fin=0.056)),
        ("dLGN relay cells", "interneurons 10.4% (cell atlas)", dict(fin=0.104)),
        ("dLGN relay cells", "interneurons 20% (older, non-stereological)", dict(fin=0.20)),
        ("dLGN relay cells", "dLGN total 19,900 (earlier stereology)", dict(nlgd=19900.0)),
        ("dLGN relay cells", "core share of relay cells -10%", dict(fcore=f_core0 * 0.9)),
        ("dLGN relay cells", "core share of relay cells +10%", dict(fcore=f_core0 * 1.1)),
        ("all at once", "every choice at its ratio-raising extreme", dict(nrt=d_rt * v_rt_bb * c_bb, fin=0.20, fcore=f_core0 * 0.9)),
        ("all at once", "every choice at its ratio-lowering extreme", dict(nrt=RAT_TRN_DENSITY * v_rt, fin=0.056, fcore=f_core0 * 1.1)),
    ]
    vis0, core0 = pt()
    VIS_MED = est.loc["visual TRN neurons (13 dLGN-specific consensus)", "median"]
    CORE_MED = est.loc["dLGN-core thalamocortical neurons", "median"]
    rows = []
    for grp, lab, kw in cases:
        v, c = pt(**kw)
        vis, core = VIS_MED * v / vis0, CORE_MED * c / core0
        rows.append(dict(group=grp, change=lab, visual_TRN_neurons=vis, dLGN_core_relay_neurons=core, ratio=vis / core))
    T = pd.DataFrame(rows)
    T["change_vs_central"] = T.ratio / T.ratio.iloc[0] - 1
    T.to_csv(TABLES / "density_sensitivity.csv", index=False)
    print(f"atlas under-count of dLGN: x{c_ccf:.3f} (CCF volumes), x{c_bb:.3f} (atlas volumes)")
    print(T.round(3).to_string(index=False))
