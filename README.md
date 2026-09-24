# Visual sector of the mouse thalamic reticular nucleus (TRN) and the dLGN core: masks, volumes and neuron numbers

Derived data and code for estimating the size of the visual TRN sector relative to the dorsal lateral
geniculate nucleus (dLGN) core in the adult mouse, in Allen Common Coordinate Framework v3 space.

> [!warning]
> All analysis is conducted through claude-science.
>
> Everything, including the generated manuscript, is not human reviewed (yet).


## Main results (per hemisphere)

| Population | Volume (mm³) | Neurons, median (5–95%) |
|---|---|---|
| dLGN, whole (relay neurons) | 0.361 | 19,494 (16,040–22,970) |
| dLGN core (relay neurons) | 0.209 | 11,241 (8,671–14,169) |
| dLGN shell (relay neurons) | 0.104 | 5,571 (4,292–7,011) |
| TRN, whole | 0.724 | 46,650 (41,246–52,076) |

| Visual TRN definition | Volume (mm³) | % of TRN | Neurons, median (5–95%) | Visual TRN per dLGN-core relay neuron |
|---|---|---|---|---|
| Consensus, 13 dLGN-specific experiments | 0.094 | 13.0 | 6,011 (4,201–7,960) | 0.53 (0.35–0.78) |
| Consensus, all 25 experiments | 0.099 | 13.6 | 6,444 (4,167–9,034) | 0.57 (0.35–0.88) |
| Connectivity (winner-take-all) | 0.101 | 13.9 | 5,991 (4,546–7,645) | 0.53 (0.37–0.76) |
| Apex landmark (upper bound) | 0.190 | 26.2 | 12,170 (9,807–14,826) | 1.08 (0.79–1.50) |

The three projection-based definitions agree, and each lies ≥ 98% inside the apex-landmark
sector. The apex sector is larger mainly because it extends into rostral dorsal TRN that dLGN injections rarely label.
Changing any single density assumption moves the dLGN-specific ratio within 0.41–0.64
(`tables/density_sensitivity.csv`).

## Contents

```
masks/    binary visual-TRN masks, uint8 (1 = inside), one per definition
maps/     per-voxel consensus maps from the 25 dLGN-injection experiments
tables/   volumes, sector statistics, experiment key, literature values, neuron estimates, sensitivity
figures/  summary figures (PNG) and an interactive 3D view (HTML, opens offline in a browser)
inputs/   experiment lists used by the scripts
scripts/  code that regenerates masks/, maps/ and tables/ from public data
references.bib  BibLaTeX entries for the works cited below
```

### Coordinate system (all NRRD files)

- Allen CCF v3 (2017 annotation), 25 μm isotropic, array shape 528 × 320 × 456 = (AP, DV, ML); NRRD space
  `left-posterior-superior`, same grid and header as the Allen `annotation_25.nrrd`. Files are gzip-encoded.
- AP index increases caudally, DV index ventrally, ML index to the right. **All masks and maps are in the right
  hemisphere** (ML index ≥ 228); left-hemisphere injections were mirrored before integration. To obtain the left
  hemisphere, flip along the last axis (`arr[:, :, ::-1]`).
- Stereotaxic AP positions assume bregma at CCF AP = 5.40 mm (bregma mm = 5.40 − 0.025 × AP index).
- Voxel volume 1.5625 × 10⁻⁵ mm³. Volumes in the tables are atlas-scale; they are not directly comparable with
  stereological volumes from fixed tissue (e.g. the atlas dLGN is ~30–60% larger than Cavalieri estimates).

### masks/

| File | Definition |
|---|---|
| `visual_trn_consensus_dlgnspecific13.nrrd` | TRN voxels labelled by ≥ 7 of the 13 dLGN-specific experiments |
| `visual_trn_consensus_all25.nrrd` | TRN voxels labelled by ≥ 13 of all 25 dLGN-injection experiments |
| `visual_trn_connectivity.nrrd` | visual (VISp layer-6 Ntsr1-Cre, dLGN) projection density exceeds somatosensory, auditory and motor layer-6 density and 0.10 of its 99th percentile; largest connected component |
| `visual_trn_apex_landmark.nrrd` | TRN dorsal to the apex of the reticular band (after Sokhadze et al. 2019), sections caudal to bregma −0.85 mm |
| `visual_trn_apex_sokhadze_window.nrrd` | same criterion, bregma −1.3 to −1.7 mm only (the sections sampled by Sokhadze et al.) |
| `visual_trn_apex_all_sections.nrrd` | same criterion in every TRN section; upper bound, includes non-visual rostral TRN |
| `visual_trn_all_definitions_bitmask.nrrd` | one file for the four main definitions: bit 0 apex landmark, bit 1 connectivity, bit 2 consensus all 25, bit 3 consensus dLGN-specific 13 |

### maps/

| File | Type | Content |
|---|---|---|
| `trn_dlgn_label_count_all25.nrrd` | uint8 0–25 | number of the 25 experiments labelling each TRN voxel |
| `trn_dlgn_label_count_dlgnspecific13.nrrd` | uint8 0–13 | same, 13 dLGN-specific experiments |
| `trn_dlgn_label_count_sypegfp4.nrrd` | uint8 0–4 | same, 4 synaptophysin-EGFP (presynaptic terminal) experiments |
| `trn_dlgn_label_bits.nrrd` | uint32 | bit *i* set if the experiment with `bit = i` in `tables/lgd_experiments_key.csv` labels the voxel; decode with `(bits >> i) & 1` |
| `trn_dlgn_label_normmean_all25.nrrd` | float32 0–1 | mean over experiments of projection density scaled to each experiment's TRN 99.5th percentile |
| `trn_dlgn_consensus_levels.nrrd` | uint8 | 0 outside TRN · 1 TRN unlabelled · 2 labelled by 1–6 of 25 · 3 by 7–12 (≥ 25%) · 4 by ≥ 13 (≥ 50%) |

A voxel counts as labelled by an experiment when its projection density exceeds 0.01 and it is not an injection-site
voxel of that experiment (injection density > 0.01, dilated by one voxel).

### tables/

| File | Content |
|---|---|
| `volumes_ccf.csv` | voxel counts and volumes (left, right, per hemisphere, bilateral) for dLGN, core, shell, ipsilateral zone, TRN, LGv, IGL, LP, thalamus |
| `visual_trn_sectors.csv` | volume, % of TRN and overlaps (Dice, fraction inside apex sector) for every definition |
| `apex_sector_coverage.csv` | fraction of the apex sector reached by each consensus, and where the uncovered part lies |
| `connectivity_threshold_variants.csv` | connectivity sector and threshold-only sensitivity variants |
| `consensus_levels.csv` | fraction of TRN at 25%, 50% and 75% agreement for each experiment set |
| `trn_apex_per_section.csv` | detected apex position and curvature in every coronal TRN section |
| `lgd_experiments_key.csv` | the 25 experiments: Cre line, product, hemisphere, injection purity in dLGN, flags, bit index, Allen URL |
| `literature_values.csv` | every published count or density considered, with source, DOI and how it was used |
| `neuron_estimates.csv` | Monte Carlo medians and 5th–95th percentiles for all populations and ratios |
| `density_sensitivity.csv` | one-at-a-time sensitivity of the dLGN-specific ratio to each density choice |

## How the neuron numbers were derived

1. **Governing rule.** A density is tied to the volume scale on which it was measured, so a density from one
   source is never multiplied by a volume from another. Counts come from the best source for each nucleus; the
   atlas supplies only scale-free *fractions* (the core's share of dLGN, the visual sector's share of TRN).
2. **dLGN.** 21,193 ± 2,264 (SD) neurons per hemisphere, from design-based stereology (optical fractionator,
   10 hemispheres from 5 male C57BL/6 mice aged 60–85 days; Evangelio et al. 2018). An earlier C57BL/6
   stereology reported 19,900 (as cited there). GABAergic interneurons were drawn uniformly between 5.6% (direct
   count) and 10.4% (cell atlas). Core, shell and ipsilateral-zone counts are proportional to CCF volume.
3. **TRN.** No design-based count of mouse TRN neurons was found. The Blue Brain Cell Atlas v2 density
   (56,161 neurons mm⁻³; Rodarie et al. 2022) is multiplied by the CCF v3 TRN volume and by a
   correction factor drawn between 1.00 and 1.30. The upper limit is the factor by which stereology exceeds the
   same atlas procedure for dLGN when the atlas's own volumes are used; on CCF v3 volumes the factor is 1.13. Using
   1.13 gives 46,066 TRN neurons, within 1.3% of the reported median.
4. **Uncertainty.** Monte Carlo with 2 × 10⁵ draws over all inputs above, the sensitivity range of each sector
   definition and ±10% on subdivision fractions; all definitions share the same draws (seeds fixed in
   `scripts/07_neuron_numbers.py`). The dLGN SD is between animals, so intervals describe a typical animal.

## Reproducing the analysis

Requires Python ≥ 3.10 and about 250 MB of downloads. Tested with Python 3.11.

```
pip install -r requirements.txt
cd scripts
python 01_fetch_data.py          # downloads CCF annotation, structure graph, 33 connectivity experiments, atlas densities into ../data
python 02_volumes.py
python 03_sector_connectivity.py
python 04_sector_apex.py
python 05_consensus_25exp.py
python 06_compare_sectors.py
python 07_neuron_numbers.py
python 08_density_sensitivity.py
```

The full pipeline runs in under two minutes on a laptop (peak memory about 2 GB). The regenerated outputs were
checked against the released files: all masks and maps are identical voxel for voxel, and all Monte Carlo
estimates agree to machine precision. The figures were produced separately and are not regenerated by these scripts.

## Caveats

- TRN density is a single nucleus-wide, model-derived value; any sector-specific difference in packing scales the
  visual count directly. This is the largest remaining uncertainty.
- 12 of the 25 injections place < 70% of their volume in dLGN, one uses a GABAergic Cre line (Gad2), and
  three include TRN in the injection. EGFP tracers also label thalamocortical axons passing through TRN. The
  dLGN-specific (13) and terminal-only (4) subsets address these points and agree with the full set, but are small.
- Relay-cell density is assumed equal in dLGN core and shell. The CCF shell is an anatomical parcellation and
  need not coincide with the functionally defined shell.
- Results are population ratios, not single-cell convergence, and dLGN counts are from adult male C57BL/6 only.

## Upstream data and terms

Built from public data: the Allen Mouse Brain Common Coordinate Framework v3 and the Allen Mouse Brain Connectivity
Atlas (Allen Institute for Brain Science), and the Blue Brain Cell Atlas densities published as supplementary data
of Rodarie et al. 2022 (PLoS Computational Biology, open access). The masks and maps are derivatives of these
resources; please check the Allen Institute's terms of use and cite the original resources when reusing them.

## References

- Wang Q. et al. (2020) The Allen Mouse Brain Common Coordinate Framework: a 3D reference atlas. *Cell* 181:936–953. doi:10.1016/j.cell.2020.04.007
- Oh S.W. et al. (2014) A mesoscale connectome of the mouse brain. *Nature* 508:207–214. doi:10.1038/nature13186
- Harris J.A. et al. (2014) Anatomical characterization of Cre driver mice for neural circuit mapping and manipulation. *Front Neural Circuits* 8:76. doi:10.3389/fncir.2014.00076
- Harris J.A. et al. (2019) Hierarchical organization of cortical and thalamic connectivity. *Nature* 575:195–202. doi:10.1038/s41586-019-1716-z
- Sokhadze G., Campbell P.W., Guido W. (2019) Postnatal development of cholinergic input to the thalamic reticular nucleus of the mouse. *Eur J Neurosci* 49:978–989. doi:10.1111/ejn.13942
- Campbell P.W., Govindaiah G., Guido W. (2024) Development of reciprocal connections between the dorsal lateral geniculate nucleus and the thalamic reticular nucleus. *Neural Dev* 19:6. doi:10.1186/s13064-024-00183-5
- Evangelio M., García-Amado M., Clascá F. (2018) Thalamocortical projection neuron and interneuron numbers in the visual thalamic nuclei of the adult C57BL/6 mouse. *Front Neuroanat* 12:27. doi:10.3389/fnana.2018.00027
- Rodarie D. et al. (2022) A method to estimate the cellular composition of the mouse brain from heterogeneous datasets. *PLoS Comput Biol* 18:e1010739. doi:10.1371/journal.pcbi.1010739
- Erö C. et al. (2018) A cell atlas for the mouse brain. *Front Neuroinform* 12:84. doi:10.3389/fninf.2018.00084
- Keller D., Erö C., Markram H. (2018) Cell densities in the mouse brain: a systematic review. *Front Neuroanat* 12:83. doi:10.3389/fnana.2018.00083
- Meyer H.S. et al. (2013) Cellular organization of cortical barrel columns is whisker-specific. *PNAS* 110:19113–19118. doi:10.1073/pnas.1312691110
