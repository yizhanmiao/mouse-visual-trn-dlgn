"""Shared paths, constants and helpers for the visual-TRN analysis.

Coordinate conventions (Allen CCF v3, 2017 annotation, 25 um):
  array axes are (AP, DV, ML) = 528 x 320 x 456 voxels, NRRD space 'left-posterior-superior';
  AP index increases caudally, DV index increases ventrally, ML index increases to the right.
  The midline is ML index 228; the "right hemisphere" is ML index >= 228.
  Stereotaxic AP positions use bregma at CCF AP = 5.40 mm (bregma_mm = 5.40 - AP_index * 0.025).
"""
from pathlib import Path
import json
import numpy as np
import nrrd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"                      # download cache (not distributed)
INPUTS = ROOT / "inputs"
MASKS = ROOT / "masks"
MAPS = ROOT / "maps"
TABLES = ROOT / "tables"
for _d in (DATA, MASKS, MAPS, TABLES):
    _d.mkdir(parents=True, exist_ok=True)

VOX_MM = 0.025
VOX_MM3 = VOX_MM ** 3
BREGMA_AP_MM = 5.40
ANNOTATION = DATA / "annotation_25.nrrd"
STRUCTURES = DATA / "structures.json"
GRID = DATA / "grid"
RODARIE_XLSX = DATA / "rodarie2022_S11_densities.xlsx"


def load_annotation():
    ann, hdr = nrrd.read(str(ANNOTATION))
    return ann, hdr


def load_structures():
    return json.load(open(STRUCTURES))["msg"]


def descendant_ids(structures, acronym, present=None):
    """All structure ids at or below `acronym` in the CCF hierarchy (optionally only those present)."""
    sid = next(s["id"] for s in structures if s["acronym"] == acronym)
    ids = [s["id"] for s in structures if f"/{sid}/" in s["structure_id_path"]]
    return [i for i in ids if present is None or i in present]


def region_mask(ann, structures, acronym, present=None, hemisphere="right"):
    m = np.isin(ann, descendant_ids(structures, acronym, present))
    mid = ann.shape[2] // 2
    if hemisphere == "right":
        m[:, :, :mid] = False
    elif hemisphere == "left":
        m[:, :, mid:] = False
    return m


def thalamus_box(ann, structures, present=None, margin=8):
    """Bounding box of the right-hemisphere thalamus plus a margin (used to crop large volumes)."""
    th = np.nonzero(region_mask(ann, structures, "TH", present))
    return tuple(slice(max(0, th[i].min() - margin), min(ann.shape[i], th[i].max() + margin + 1)) for i in range(3))


def write_volume(path, arr, ref_header, description, dtype):
    hdr = {"space": ref_header["space"], "space directions": ref_header["space directions"],
           "encoding": "gzip", "content": description[:200]}
    if "space origin" in ref_header:
        hdr["space origin"] = ref_header["space origin"]
    nrrd.write(str(path), np.asarray(arr).astype(dtype), header=hdr)


def uncrop(arr, box, shape, dtype):
    full = np.zeros(shape, dtype)
    full[box] = arr.astype(dtype)
    return full


def dice(a, b):
    return float(2 * np.logical_and(a, b).sum() / (a.sum() + b.sum()))
