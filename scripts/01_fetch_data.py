"""Download all public inputs into ./data (about 250 MB). Existing files are skipped.

Sources
  - Allen CCF v3 annotation (ccf_2017, 25 um) and structure graph 1 (Allen Institute API)
  - Allen Mouse Brain Connectivity Atlas projection- and injection-density grids (25 um)
  - Rodarie et al. 2022 PLoS Comput Biol supplementary table S11 (Blue Brain Cell Atlas v2 densities),
    via the Europe PMC supplementary-files service (PMC9838873)
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import io
import json
import urllib.request
import zipfile

import pandas as pd

from common import ANNOTATION, STRUCTURES, GRID, RODARIE_XLSX, INPUTS

ANNOTATION_URL = ("https://download.alleninstitute.org/informatics-archive/current-release/"
                  "mouse_ccf/annotation/ccf_2017/annotation_25.nrrd")
STRUCTURES_URL = ("https://api.brain-map.org/api/v2/data/query.json?criteria=model::Structure,"
                  "rma::criteria,[graph_id$eq1],rma::options[num_rows$eq2000][order$eq%27structures.graph_order%27]")
GRID_URL = "https://api.brain-map.org/grid_data/download_file/{eid}?image={image}&resolution=25"
RODARIE_SUPP_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9838873/supplementaryFiles"


def fetch(url, path, timeout=900):
    if path.exists() and path.stat().st_size > 0:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    with urllib.request.urlopen(url, timeout=timeout) as r, open(tmp, "wb") as f:
        f.write(r.read())
    tmp.replace(path)
    print("downloaded", path.name)


def experiment_ids():
    conn = pd.read_csv(INPUTS / "connectivity_sector_experiments.csv").experiment_id.tolist()
    lgd = pd.read_csv(INPUTS / "lgd_injection_experiments.csv").id.tolist()
    return sorted(set(conn) | set(lgd))


if __name__ == "__main__":
    fetch(ANNOTATION_URL, ANNOTATION)
    if not STRUCTURES.exists():
        with urllib.request.urlopen(STRUCTURES_URL, timeout=300) as r:
            js = json.load(r)
        assert js.get("success"), "structure graph query failed"
        json.dump(js, open(STRUCTURES, "w"))
        print("downloaded", STRUCTURES.name)
    for eid in experiment_ids():
        for image in ("projection_density", "injection_density"):
            fetch(GRID_URL.format(eid=eid, image=image), GRID / f"{eid}_{image}.nrrd")
    if not RODARIE_XLSX.exists():
        with urllib.request.urlopen(RODARIE_SUPP_URL, timeout=600) as r:
            z = zipfile.ZipFile(io.BytesIO(r.read()))
        RODARIE_XLSX.write_bytes(z.read("pcbi.1010739.s011.xlsx"))
        print("downloaded", RODARIE_XLSX.name)
    print("all inputs present")
