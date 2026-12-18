# Input files and outputs

This notebook estimates the response of ERA5-Land extreme precipitation (P10,
called `TOP10TOT` in the file names) to vegetation greening using a 5 × 5
moving-window target-control comparison. It then summarizes the estimates by
IPCC WGI reference region.

## Before running

Edit `ROOT` in each code section to point to the directory containing the
prepared files. The example `D:\Desktop\...` locations are local paths
from the original analysis, not data download links. Run sections 1, 2 and 3
in that order. Sections 2 and 3 both read the output of section 1; section 3
does not depend on section 2.

**The notebook reads processed inputs, not raw downloaded source products.**

## Input Data

The input datasets required to run the code are available in the [Releases](../../releases) section of this repository. Download and extract the ZIP file before running the analysis.

### Required input files

| Variable / path in code | File contents | Required NetCDF variable or shapefile fields |
|---|---|---|
| `lai_path` | Multi-product ensemble-mean LAI change, 2016–2020 minus 2001–2005 | `delta_lai_mean`, LAI units |
| `pr_path` | ERA5-Land P10 change: difference in five-year means of the annual sum of the 10 wettest days | `delta_top10`, mm |
| `dem_path` | MERIT DEM elevation | `elevation`, `DEM` or `dem`, metres |
| `koppen_path` | Köppen climate class per grid cell (numeric class codes) | `climate`, `koppen` or `Koppen` |
| `lulc_path` | MODIS MCD12C1 multi-year modal land-cover class (numeric class codes) | `LULC`, `LULC1`, `lulc` or `landcover` |
| `shp_path` / `wgi_path` | Selected IPCC WGI reference-region polygons | `Continent`, `Type`, `Name`, `Acronym`, and geometry |

The main five inputs are NetCDF files with 2D spatial fields; accepted
dimensions are `lat/lon`, `latitude/longitude`, or `y/x`. The script changes
longitudes to −180…180 if necessary, sorts latitude ascending, and aligns the
non-precipitation layers to the ERA5-Land grid using nearest-neighbour
interpolation. The original processed layers are at approximately 0.1°
resolution. The WGI dataset is an ESRI shapefile: retain `.shp`, `.shx`,
`.dbf`, and `.prj` together. Its CRS must be defined; the code converts it to
EPSG:4326.

The code requires valid numeric values for LAI changes, precipitation
changes, elevation, Köppen class codes, and land-cover class codes. Do not
replace `delta_top10` with a raw daily precipitation product or a time series:
it must already represent the 2016–2020 minus 2001–2005 P10 difference.
Likewise, `delta_lai_mean` is a precomputed change field, not an annual LAI
series.

### Outputs

| Section | Output file | Contents |
|---|---|---|
| 1 | `moveWindow_ERA5Land_TOP10TOT_LAI_01D_Targets.csv` | Retained target pixels with coordinates, matched-control attributes, and sensitivity estimates |
| 1 | `moveWindow_ERA5Land_TOP10TOT_LAI_01D.nc` | Global maps of inputs, valid/target masks, sensitivity, matched-control statistics, and target/control differences |
| 2 | `WGI_statistics.csv` | WGI regional summaries, confidence intervals, and significance tests |
| 2 | `WGI_Sensitivity_statistics.png` | Diagnostic map of sensitivity statistics by region |
| 2 | `WGI_TargetControl_statistics.png` | Diagnostic map of paired target-control statistics |
| 3 | `WGI_statistics_ERA5Land.csv` | ERA5-Land WGI summaries, confidence intervals, and paired tests |

The output directories are created automatically. Section 1 needs the five
NetCDF inputs; sections 2 and 3 need its gridded output and the WGI shapefile.

## Libraries

`numpy`, `pandas`, `xarray`, `geopandas`, `scipy`, `matplotlib`, and a
compatible NetCDF backend (`netCDF4` is used if available). Library versions
were not pinned in the original notebook. A fully reproducible release should
record the package versions used in the environment.

## Matching settings in the code

Window size: 5 × 5 pixels; minimum matched controls: 3; target and control
LAI changes must be positive; target-minus-control LAI increase must be at
least 0.05; elevation difference must be no greater than 30 m; Köppen and
land-cover codes must match. The script uses the median of pairwise
P10-change-to-LAI-change ratios as its pixel-level sensitivity estimate.

The notebook documents the required processed data and produces outputs; it
does not contain the upstream scripts that generated those inputs.
