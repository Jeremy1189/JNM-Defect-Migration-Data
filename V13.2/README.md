# Local chemical coordination and defect-mediated paths to reordering in a multicomponent FCC/L1₂ alloy

## Reproducing the paper (V13.2)

Extract the full archive into a clean directory. Work on a copy because the scripts replace derived tables. All paths below are relative to the extracted directory. No GitHub login or electronic structure calculation is needed.

## Which paths enter each comparison?

The archive contains 947 candidates. Screening retained 657 vacancy and 170 interstitial paths. Of the 641 vacancy paths passing the mapping check, 258 involve Ti, Ta or Al (group G). Among these, 165 change the enrichment contrast D. Requiring a unique enriched sublattice leaves 116 oriented transfers. The matched comparison in Fig. 5 uses 19 parent–species contrasts in 15 parent cells. The window analysis in Fig. 6 uses all 258 paths in 35 cells.

## Quick check of Figs. 5–7 and Sections S23–S25

From microstudy/ run the following commands using the supplied shell.csv.

    python sym.py
    python joint.py
    python sensitivity.py

The sensitivity script prints the matched sample sizes, mean and leave-one-parent-out limits, the number of parents with window variation, both window slopes, the difference in their absolute magnitudes and its interval, then the matched mean interval. Expected values are −0.277 eV (omission range −0.313 to −0.245) and 0.127 eV per shared G atom (95% interval 0.029 to 0.173).

## Full microstudy workflow

In microstudy/ run raw.py, stats.py, cv.py, cross.py, sym.py, joint.py, sensitivity.py, plots13.py and overview.py in that order. The tested environment for these scripts was Python 3.8 with NumPy 1.22.4, pandas 1.4.2, SciPy 1.8.1 and Matplotlib 3.5.2. The regression scripts sym.py and joint.py were also tested with pandas 3.0.1.

| Paper | Script or table | Interpretation |
|---|---|---|
| Fig. 5, S23 | group.csv, sensitivity.py | Equal changes in D, matched by parent and migrating element |
| Fig. 6, S24 | sym.py, sym.csv | Endpoint shells and the four shared neighbours |
| Fig. 7, S25 | joint.py, joint.csv, proj.csv | Species contrasts and window geometry |
| S26 | cv.py, holdout.csv, cross.py | Prediction in omitted cells and interstitial checks |
| Figs. 5–7, 9 | plots13.py, overview.py | Data plots and a conceptual schematic |

In shell.csv, F and R are stored barriers, E = F − R and B = (F + R)/2. G1 and G2 are signed shell-count differences. Gw counts shared G neighbours. The orientation in group.csv points towards higher D. Use sym.csv for the reversal checks. The earlier stored-direction fits in stats.csv are exploratory.

## Base analyses and figure numbering

Follow README_environment.md from the archive root for the base analyses and their separate environment. The scripts retain their original output filenames. Figures 1–4 retain their numbers. Original outputs 5, 6, 7, 8, 9 and 10 correspond to Figs. S13, S14, S10, S11, S12 and 8, respectively. Supplementary outputs S1–S9 retain their numbers. The analysis/ folder contains earlier controls.

The source_data/ tables and microstudy/inputs/selected.zip contain the inputs for the supplied workflows. Full VASP outputs, cascade trajectories and experimental measurements are excluded.
