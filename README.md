# Moving-window analysis of vegetation greening and extreme precipitation

This repository provides the Python code used to estimate the sensitivity of ERA5-Land extreme precipitation to vegetation greening using a spatial moving-window difference-in-differences approach. The analysis compares changes between 2001–2005 and 2016–2020. Extreme precipitation (P10, also labelled TOP10TOT in the files) is defined as the annual sum of precipitation on the 10 wettest days.

## Code

The analysis is provided in two formats:

- **Python script (`.py`)** — runs the full analysis from top to bottom.
- **Jupyter Notebook (`.ipynb`)** — contains three code cells that can be run separately.

Both versions perform the same calculations:

1. **Moving-window matching:** identify target and control pixels and calculate P10 sensitivity to LAI change.
2. **WGI regional statistics and plots:** summarize sensitivities and matched target–control differences by IPCC WGI region.
3. **WGI statistics export:** generate an additional regional statistics table.

Run the script from top to bottom, or run the notebook's code cells in order. Cells 2 and 3 both require the output from Cell 1, but do not depend on each other.

## Input data

The prepared input datasets are available as downloadable files in the [Releases](https://github.com/zhaocheng0218/DID_moveWindow/releases) section of this repository. Download and extract the data archive before running the analysis. These are processed analysis inputs rather than the original daily precipitation or satellite products.

| Input file | Contents | NetCDF variable |
| --- | --- | --- |
| `delta_LAI_ensemble_stat_01D.nc` | Ensemble-mean LAI change between the two periods | `delta_lai_mean` |
| `delta_TOP10TOT_ERA5Land_5yr_01D.nc` | ERA5-Land P10 change between the two periods (mm) | `delta_top10` |
| `DEM_MERRIT_01D.nc` | MERIT DEM elevation (m) | `elevation`, `DEM`, or `dem` |
| `Koppen_Climate_01D.nc` | Köppen climate classification | `climate`, `koppen`, or `Koppen` |
| `LULC_MCD12C1_multiYear_Mode_01D.nc` | MODIS MCD12C1 land-cover classification | `LULC`, `LULC1`, `lulc`, or `landcover` |

For the WGI regional analyses, a shapefile of the selected IPCC WGI reference regions is also required (`WGI-selected.shp`, together with its `.shx`, `.dbf`, and `.prj` files). The shapefile should contain the region attributes `Continent`, `Type`, `Name`, and `Acronym`.

Input NetCDF files must contain spatial latitude and longitude coordinates. The script aligns the other input layers to the ERA5-Land grid using nearest-neighbour interpolation.

## Requirements

The analysis was performed using Python 3.13.9. Required packages include `numpy`, `pandas`, `xarray`, `scipy`, `geopandas`, `matplotlib`, and `netCDF4`. Jupyter is additionally required to run the `.ipynb` version.

Install the packages with:

```bash
pip install numpy pandas xarray scipy geopandas matplotlib netCDF4 jupyter
```

## Running the analysis

1. Download the `.py` or `.ipynb` code from this repository and the input-data archive from [GitHub Releases](https://github.com/zhaocheng0218/DID_moveWindow/releases).
2. Extract the input files to a local folder.
3. Update `ROOT` and the input/output paths in the code to match the local file locations. The original paths are Windows paths from the authors' computer; `ROOT` is defined in each of the three analysis parts.
4. Run the `.py` script, or open the `.ipynb` file in Jupyter and execute the three code cells in order.

The first part requires the five NetCDF input files. The second and third parts require the gridded output from the first part and the WGI shapefile. Output folders are created automatically.

## Outputs

- `moveWindow_ERA5Land_TOP10TOT_LAI_01D_Targets.csv`: matched target pixels and their sensitivity estimates.
- `moveWindow_ERA5Land_TOP10TOT_LAI_01D.nc`: gridded sensitivity estimates, target masks, and matched-control statistics.
- `WGI_statistics.csv`: WGI regional summaries and statistical tests.
- `WGI_Sensitivity_statistics.png` and `WGI_TargetControl_statistics.png`: regional diagnostic figures.
- `WGI_statistics_ERA5Land.csv`: additional ERA5-Land regional statistics.

## Notes

The code uses a 5 × 5 moving window, requires at least three matched control pixels, and matches climate class and land-cover type with an elevation difference of no more than 30 m. Both target and control pixels must show greening, with the target LAI increase exceeding the control by at least 0.05. Sensitivity is calculated as the median of the pairwise P10-change differences divided by the corresponding LAI-change differences.

This repository covers the ERA5-Land P10 sensitivity calculation and its WGI regional summaries. It does not include the upstream processing scripts used to create the input datasets or the full set of analyses presented in the manuscript.
