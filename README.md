# The role of the seasonal distribution of river discharge in freshwater storage and stratification on Arctic shelves

**Min Zhao, Diandian Bai and Huapeng Qin**

[Zenodo archive · v1.0.0](https://doi.org/10.5281/zenodo.25316533) · [Data and methods](DATA.md) · [Reference tables](data/reference)

This MATLAB package accompanies the study of discharge timing across the Mackenzie–Beaufort, Kolyma–East Siberian, Lena–Laptev and Ob–Yenisei–Kara shelves in 2010–2023. It covers Figures 1–12, Appendix Figures A1–A3 and Tables A1–A2.

## Reproduce the results

Download the archive, extract it and open the folder containing `run_all.m` in MATLAB. The bundled workflow was tested in MATLAB R2025b. No original NetCDF files, external map data or local configuration are needed for this workflow.

```matlab
run_all
verify_results
```

The first command writes 15 figures as 600 dpi PNGs and PDFs, 24 CSV tables and a gridded MAT product under `outputs/`. The second compares all CSVs against the release tables and checks that each image and PDF exists. Repeated runs replace generated files. Set the environment variable `OPENRESEARCH_OUTPUT_ROOT` to change the destination.

For a subset, use `run_figures(["3","8","10","11","A3"])`. Figure 3 writes Table A1. Running Figures 10 and 11 together writes Table A2. Figure 12 uses the compact layout. For the alternative layout, run `addpath('figures')` followed by `Figure12_Compact('annotated')`. This replaces the Figure 12 exports with the annotated version.

## What the scripts recalculate

| Figures | Bundled inputs | Calculations |
| --- | --- | --- |
| 1–2 | Projected map layers and grid-cell areas | Render the study area and sampling maps, count cells and sum shelf areas |
| 3–4 | September salinity anomalies and discharge volumes | Match years, calculate pixel contrasts, timing centroids and monthly runoff shares |
| 5–9 | Monthly shelf data and gridded freshwater content | Rebuild pairs, estimate monthly contrasts and timing responses, bootstrap intervals and compute spatial composites |
| 10–11, A3 | Integrated transport fields, profiles and discharge | Evaluate the transport budget and 20 m and 30 m storage partitions |
| 12 | Shelf data, winds, mixed-layer depth and sea ice | Estimate 144 unadjusted and adjusted contrasts with bootstrap and omitted-year diagnostics |
| A1–A2 | Stable cell areas, salinity summaries and river volumes | Test sampling radii and calculate annual associations |

The five editable map files retain the projected geography. Figures 3, 9 and 10 update their plotted results from the recalculated values. Other figures are drawn directly from the calculations. The reference CSVs are used only by the verification step.

## Rebuild from original products

Follow [DATA.md](DATA.md) to set up the original products, preparation files and mapping software. Then run `run_preprocessing`. This produces new intermediates and results in `outputs/rebuild/` and leaves the packaged inputs unchanged.

## Interpretation and quality checks

- Table A1 includes 61 pairs that pass the satellite salinity coverage tests. The discharge-only 5% cohort in Figure 4 has 63 pairs. See the [pair selection notes](DATA.md#pair-selection-and-uncertainty).
- Figure 12 reports the number of usable bootstrap draws in `ValidBoot`. The 30 adjusted Kolyma–East Siberian estimates have 3,918 valid draws out of 4,999 (78.4%). The script warns below 80% and retains the intervals.
- Table A2 reports full-precision values. Round once when preparing a display table. The September Mackenzie–Beaufort 10–20 m contrast is −8.9458586 km³, which rounds to −8.9 km³ at one decimal place.

## Citation and terms

Zhao, M., Bai, D., & Qin, H. (2026). *The role of the seasonal distribution of river discharge in freshwater storage and stratification on Arctic shelves (MATLAB code and derived data)* (Version 1.0.0) [Software]. Zenodo. [https://doi.org/10.5281/zenodo.25316533](https://doi.org/10.5281/zenodo.25316533)

The [MIT License](LICENSE) covers the authors’ MATLAB code. Please cite the original providers for the data used in your analysis. Their attribution and usage terms continue to apply.
