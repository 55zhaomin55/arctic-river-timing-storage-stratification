# Data and reproduction guide

## Start from derived inputs

`data/processed/` contains eight MAT files and five editable FIG files. The derived data cover 2010–2023 in chronological order. The four-system order is Mackenzie, Kolyma, Lena and the combined Ob–Yenisei system. Check the saved year, month and system fields before indexing arrays. To inspect a file in MATLAB, use `whos('-file','data/processed/ShelfMonthly.mat')`.

| File | Contents |
| --- | --- |
| `Figure2.mat` | Cell areas in km² for the four geographic domains. The study area and sampling layouts are in `Figure1.fig` and `Figure2.fig`. |
| `Figure3.mat` | May–August totals Q (km³), pixelwise September SSS anomalies A (PSU) and grid and coverage information G. Subtraction of a per-pixel mean preserves differences on common pixels. |
| `Figure4.mat` | Monthly discharge volumes by system and year, May–August (km³). |
| `ShelfMonthly.mat` | Monthly Qsystem (May–August, km³), SSS (PSU), FWV01 (0–10 m volume, km³) and HSI15 (s⁻²). Ocean arrays use year × month (April–September) × system. REG includes cell coordinates, masks, areas and FWC01 (m) in consecutive April–September blocks. |
| `Budget.mat` | D contains matched year indices, cumulative river inputs, interior storage and layer profiles. C contains the fixed mask and monthly convergence and transport fields. |
| `Figure12.mat` | System-level May ice concentration and mixed-layer depth (m), radial and tangential monthly winds (m s⁻¹) and coverage diagnostics. |
| `FigureA1.mat` | Stable cell distances and areas, September salinity series and pixel counts at four radii. |
| `FigureA2.mat` | Annual discharge, September salinity and coverage metrics for each system. |

The projected base layers in `Figure3.fig`, `Figure9.fig` and `Figure10.fig` use the study grid. Regenerate these layers from source products if the geographic domain changes. Differences in operating system, screen size or fonts may affect the exported canvas. The CSV checks compare numerical results independently of the rendered graphics.

## Pair selection and uncertainty

The principal analysis uses a maximum 10-year gap and a 5% threshold on the absolute difference between May–August volumes divided by their pair mean. The sensitivity analysis uses 10%. The discharge timing centroid weights each month by its runoff share and uses 30.4375 days per month. Later-minus-earlier differences use timing order. Table A1 presents years in calendar order.

The 5% discharge-only cohort contains 14, 10, 18 and 21 pairs across the four systems. Figure 3 also requires adequate September coverage and at least 12 common satellite pixels. This excludes Mackenzie 2012–2013 and Kolyma 2017–2018. Figure 3 and Table A1 therefore use 13, 9, 18 and 21 pairs.

Figures 5–6 show monthly differences. Figures 7–9 subtract each pair’s May difference. Figures 7 and 8 scale slopes by the timing interquartile range of the 5% cohort, including for the 10% sensitivity analysis. The shelf analysis uses 4,999 calendar-year bootstrap draws with seed 20261203. The transport and storage budgets use 3,000 draws with seed 4512. Figure 12 estimates mean differences and individual adjusted intercepts using 4,999 draws with seed 20261203 + 4513. Its HSI estimates are already scaled to 10⁻⁴ s⁻².

Table A2 combines the river and net-export terms from Figure 10 with the layers from Figure 11 on the ≥20 m domain. The upper layer on this domain differs from the interior storage series in Figure 10. The `CIExcludesZero` flags correspond to the 95% intervals. The depth sensitivity in Figure A3 uses cells reaching 30 m.

## Original products and preparation files

The following inputs are needed only for `run_preprocessing`. Obtain the source products from their providers and supply the study-specific preparation files for discharge and map outlines. This package does not distribute the original products.

- [Arctic Great Rivers Observatory](https://arcticgreatrivers.org/data/), daily discharge dataset version 20250327. Prepare a MAT file with strictly increasing MATLAB serial day numbers in `date`, daily m³ s⁻¹ values in an N × 6 array `discharge`, and a string or cell vector `river_names` ordered Mackenzie, Yukon, Kolyma, Lena, Yenisei, Ob. Yukon retains the source indexing. Preserve missing days and quality flags when available. Do not fill gaps. Include April–September in each study year.
- [ESA CCI Sea Surface Salinity](https://climate.esa.int/en/projects/sea-surface-salinity/), Northern Hemisphere monthly v5.5. Supply one September field for each year.
- [Copernicus Marine TOPAZ4B Arctic Ocean Physics Reanalysis](https://doi.org/10.48670/moi-00007). Supply monthly April–September model files with salinity, horizontal currents, depth, grid geometry, ice concentration and mixed-layer depth.
- [ERA5 monthly averaged data](https://doi.org/10.24381/cds.f17050d7). Supply the 10 m wind components u10 and v10 for the study years in one NetCDF file.
- Map inputs use [ArcticGRO basin outlines](https://arcticgreatrivers.org/data/#spatial-data), the prepared Arctic subset of [IHO Sea Areas v3](https://doi.org/10.14284/323), and [Natural Earth 1:10m rivers and lake centerlines](https://www.naturalearthdata.com/downloads/10m-physical-vectors/10m-rivers-lake-centerlines/). Each basin MAT contains a 2 × N longitude/latitude array named after its file stem. Retain the feature ordering used by the Natural Earth layer for Figure 1.

## Source workflow

Use MATLAB with Mapping Toolbox and add [M_Map](https://www.eoas.ubc.ca/~rich/map.html) and its bathymetry files for `m_etopo2` to the path. The full source run was tested with R2025b. By default the scripts look under `data/raw/`. Alternatively set `OPENRESEARCH_DATA_ROOT` or copy `openresearch_local_config.example.m` to `openresearch_local_config.m` and customize the paths. A local override takes precedence.

```text
data/raw/
├── ArcticGRO/discharge.mat
├── ESA_CCI/YYYY/*-YYYY0915-fv5.5.nc
├── TOPAZ4/YYYY/*_YYYYMM15_*.nc
├── wind/data_stream-moda_stepType-avgua.nc
├── basins/{maken,kolyma,lena,yenisei,ob}/{basin}.mat
└── shapefiles/
    ├── IHO/Arctic_Marginal_Seas.{shp,shx,dbf}
    └── NaturalEarth/ne_10m_rivers_lake_centerlines.{shp,shx,dbf}
```

```matlab
run_preprocessing
cfg = openresearch_config();
verify_results(fullfile(cfg.outputRoot,'rebuild','results'))
```

The source run creates `outputs/rebuild/processed/` and `outputs/rebuild/results/`. To test those intermediates without rereading the source products, set `ARCTIC_PROCESSED_ROOT` to the absolute path of the rebuilt processed folder, run `run_all`, then clear the override with `setenv('ARCTIC_PROCESSED_ROOT','')`. The original data and machine-specific configuration stay outside version control.
