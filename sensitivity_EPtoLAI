# %% [markdown]
# Moving-window matching

# ERA5-Land P10 sensitivity to LAI change (5 x 5 moving window)
# Changes are calculated between 2001-2005 and 2016-2020.
# Both targets and controls must have positive LAI changes.
# Controls must share the target's Koppen class and land-cover type,
# have at least 0.05 less LAI increase, and differ in elevation by at most 30 m.
# Each target requires at least three controls. Sensitivity is the median
# of pairwise precipitation-change differences divided by LAI-change differences.
# Longitudes wrap at the dateline; the outer two latitude rows are skipped.
# No matching on baseline precipitation or LAI is applied.

import os
import numpy as np
import pandas as pd
import xarray as xr


# Input files and settings

# Input file notes:
# All five input NetCDF files should contain 2D spatial variables with
# latitude and longitude coordinates (or y/x dimensions).
# The script aligns these inputs to the ERA5-Land grid using nearest-neighbour
# interpolation. Prepare categorical climate/land-cover layers as numeric codes.
# Input files must be prepared beforehand; raw datasets are not read directly.
# See README_inputs.md for the expected files and execution order.

# Base folder for the prepared input datasets and model outputs.
# Replace this path with the corresponding folder on your computer.
ROOT = r"D:\Desktop\zcFiles\A_paper2_extrems_vegetation"

# Input NetCDF: ensemble-mean change in leaf area index (LAI).
# Required variable: delta_lai_mean (LAI units); later period minus earlier period.
lai_path = (
    ROOT
    + r"\Dynamic_vegetation\delta_LAI_ensemble_stat_01D"
    + r"\delta_LAI_ensemble_stat_01D.nc"
)

# Input NetCDF: ERA5-Land change in annual P10 (TOP10TOT).
# Required variable: delta_top10 (mm). P10 is the sum of the 10 wettest days per year.
# Change = mean P10 in 2016-2020 minus mean P10 in 2001-2005.
pr_path = (
    ROOT
    + r"\Data_preProcess\extremePrcp_delta_TOP10TOT_5yr_01D"
    + r"\delta_TOP10TOT_ERA5Land_5yr_01D.nc"
)

# Input NetCDF: MERIT DEM elevation in metres on the analysis grid.
# Required variable: elevation (alternatively DEM or dem).
dem_path = (
    ROOT
    + r"\Data_preProcess\DEM_MERRIT_01D"
    + r"\DEM_MERRIT_01D.nc"
)

# Input NetCDF: Koppen climate-zone classification (integer class codes).
# Required variable: climate (alternatively koppen or Koppen).
koppen_path = (
    ROOT
    + r"\Data_preProcess\Koppen_Climate_01D"
    + r"\Koppen_Climate_01D.nc"
)

# Input NetCDF: multi-year modal land-cover class from MODIS MCD12C1.
# Required variable: LULC (alternatively LULC1, lulc or landcover).
# Class codes are used for exact target-control matching.
lulc_path = (
    ROOT
    + r"\LULC_stability\LULC_stability_MCD12C1_01D"
    + r"\LULC_MCD12C1_multiYear_Mode_01D.nc"
)

# Output folder for matched-pixel tables and gridded results.
# The folder is created automatically if it does not exist.
output_dir = (
    ROOT
    + r"\moveWindow_extremePrcp_LAI"
    + r"\moveWindow_ERA5Land_TOP10TOT_LAI_01D"
)

os.makedirs(output_dir, exist_ok=True)

# Output CSV: one row per retained target pixel, with matched-control
# statistics, LAI/P10 changes, and estimated P10 sensitivity.
csv_path = os.path.join(
    output_dir,
    "moveWindow_ERA5Land_TOP10TOT_LAI_01D_Targets.csv"
)

# Output NetCDF: global maps of target masks, P10 sensitivities,
# control counts, and target/control differences. Used in sections 2 and 3.
nc_path = os.path.join(
    output_dir,
    "moveWindow_ERA5Land_TOP10TOT_LAI_01D.nc"
)

RADIUS = 2
MIN_CONTROLS = 3
MIN_DLAI_DIFF = 0.05
MAX_DEM_DIFF = 30.0


# Read data and standardize coordinates

def standardize_coords(da):
    rename = {}
    if "latitude" in da.dims:
        rename["latitude"] = "lat"
    if "longitude" in da.dims:
        rename["longitude"] = "lon"
    if "y" in da.dims:
        rename["y"] = "lat"
    if "x" in da.dims:
        rename["x"] = "lon"

    if rename:
        da = da.rename(rename)

    da = da.squeeze()

    if "lat" not in da.dims or "lon" not in da.dims:
        raise ValueError(f"Missing lat/lon dimensions: {da.dims}")

    if float(da.lon.max()) > 180:
        lon = ((da.lon.values + 180) % 360) - 180
        da = da.assign_coords(lon=lon).sortby("lon")

    if da.lat.values[0] > da.lat.values[-1]:
        da = da.sortby("lat")

    return da


def read_var(path, names):
    with xr.open_dataset(path) as ds:
        for name in names:
            if name in ds.data_vars:
                print(f"Read: {name}")
                return standardize_coords(ds[name].load())

        stripped = {v.strip(): v for v in ds.data_vars}
        for name in names:
            if name.strip() in stripped:
                real_name = stripped[name.strip()]
                print(f"Read: {real_name}")
                return standardize_coords(ds[real_name].load())

    raise ValueError(
        f"\nFile: {path}\n"
        f"Expected: {names}"
    )


P_da = read_var(pr_path, ["delta_top10"])
DLAI_da = read_var(lai_path, ["delta_lai_mean"])
DEM_da = read_var(dem_path, ["elevation", "DEM", "dem"])
KOPPEN_da = read_var(koppen_path, ["climate", "koppen", "Koppen"])
LULC_da = read_var(lulc_path, ["LULC", "LULC1", "lulc", "landcover"])

ref_lat = P_da["lat"]
ref_lon = P_da["lon"]

# Align all inputs with the ERA5-Land grid.
DLAI_da = DLAI_da.interp(lat=ref_lat, lon=ref_lon, method="nearest")
DEM_da = DEM_da.interp(lat=ref_lat, lon=ref_lon, method="nearest")
KOPPEN_da = KOPPEN_da.interp(lat=ref_lat, lon=ref_lon, method="nearest")
LULC_da = LULC_da.interp(lat=ref_lat, lon=ref_lon, method="nearest")


# Convert inputs to NumPy arrays

lat = ref_lat.values
lon = ref_lon.values

P = P_da.values.astype(np.float32)
DLAI = DLAI_da.values.astype(np.float32)
DEM = DEM_da.values.astype(np.float32)
KOPPEN = KOPPEN_da.values.astype(np.float32)
LULC = LULC_da.values.astype(np.float32)

nlat, nlon = DLAI.shape
shape = DLAI.shape

if not (
    P.shape == DLAI.shape == DEM.shape == KOPPEN.shape == LULC.shape
):
    raise ValueError("Input grids have different shapes.")

base_valid = (
    np.isfinite(P)
    & np.isfinite(DLAI)
    & np.isfinite(DEM)
    & np.isfinite(KOPPEN)
    & np.isfinite(LULC)
)

print("\n" + "=" * 70)
print("GLOBAL DATA CHECK")
print("=" * 70)
print(f"Valid pixels          = {np.sum(base_valid):,}")
print(f"Valid greening pixels = {np.sum(base_valid & (DLAI > 0)):,}")


# Allocate output arrays

candidate_mask = np.zeros(shape, dtype=np.uint8)
final_mask = np.zeros(shape, dtype=np.uint8)

sensitivity_map = np.full(shape, np.nan, dtype=np.float32)
n_controls_map = np.full(shape, np.nan, dtype=np.float32)

target_dlai_map = np.full(shape, np.nan, dtype=np.float32)
target_dp_map = np.full(shape, np.nan, dtype=np.float32)

control_dlai_map = np.full(shape, np.nan, dtype=np.float32)
control_dp_map = np.full(shape, np.nan, dtype=np.float32)
control_dem_map = np.full(shape, np.nan, dtype=np.float32)

matched_dp_map = np.full(shape, np.nan, dtype=np.float32)
median_dlai_diff_map = np.full(shape, np.nan, dtype=np.float32)
median_dem_diff_map = np.full(shape, np.nan, dtype=np.float32)


# 5. 5×5 Target-Control moving window

results = []
candidate_targets = 0

for i in range(RADIUS, nlat - RADIUS):

    if i % 50 == 0:
        print(f"Processing latitude row {i}/{nlat}")

    for j in range(nlon):

        # Keep valid pixels with positive LAI change as targets.
        if not base_valid[i, j] or DLAI[i, j] <= 0:
            continue

        target_dlai = DLAI[i, j]
        target_dp = P[i, j]
        target_dem = DEM[i, j]
        target_koppen = KOPPEN[i, j]
        target_lulc = LULC[i, j]

        candidate_targets += 1
        candidate_mask[i, j] = 1

        # Select the 5 x 5 neighborhood, wrapping longitudes.
        ii = np.arange(i - RADIUS, i + RADIUS + 1)
        jj = np.arange(j - RADIUS, j + RADIUS + 1) % nlon
        ix = np.ix_(ii, jj)

        local_dlai = DLAI[ix]
        local_dp = P[ix]
        local_dem = DEM[ix]
        local_koppen = KOPPEN[ix]
        local_lulc = LULC[ix]
        local_valid = base_valid[ix]

        # Apply the control-pixel criteria.
        control_mask = (
            local_valid
            & (local_dlai > 0)
            & (local_koppen == target_koppen)
            & (local_lulc == target_lulc)
        )

        # Exclude the target itself.
        control_mask[RADIUS, RADIUS] = False

        # Require at least 0.05 greater LAI increase in the target.
        dlai_diff = target_dlai - local_dlai
        control_mask &= (dlai_diff >= MIN_DLAI_DIFF)

        # Limit the elevation difference to 30 m.
        dem_diff = np.abs(target_dem - local_dem)
        control_mask &= (dem_diff <= MAX_DEM_DIFF)

        # Extract eligible controls.
        control_dlai = local_dlai[control_mask]
        control_dp = local_dp[control_mask]
        control_dem = local_dem[control_mask]

        selected_dlai_diff = dlai_diff[control_mask]
        selected_dem_diff = dem_diff[control_mask]

        if len(control_dlai) < MIN_CONTROLS:
            continue

        # Pairwise sensitivity
        slopes = (
            target_dp - control_dp
        ) / selected_dlai_diff

        valid = (
            np.isfinite(slopes)
            & np.isfinite(control_dlai)
            & np.isfinite(control_dp)
            & np.isfinite(control_dem)
        )

        slopes = slopes[valid]
        control_dlai = control_dlai[valid]
        control_dp = control_dp[valid]
        control_dem = control_dem[valid]
        selected_dlai_diff = selected_dlai_diff[valid]
        selected_dem_diff = selected_dem_diff[valid]

        if len(slopes) < MIN_CONTROLS:
            continue

        # Summarize the matched pairs for this target.
        sensitivity = float(np.median(slopes))

        control_dlai_median = float(np.median(control_dlai))
        control_dp_median = float(np.median(control_dp))
        control_dem_median = float(np.median(control_dem))

        matched_dp = float(target_dp - control_dp_median)
        median_dlai_diff = float(np.median(selected_dlai_diff))
        median_dem_diff = float(np.median(selected_dem_diff))

        # Store pixel-level results.
        final_mask[i, j] = 1
        sensitivity_map[i, j] = sensitivity
        n_controls_map[i, j] = len(slopes)

        target_dlai_map[i, j] = target_dlai
        target_dp_map[i, j] = target_dp

        control_dlai_map[i, j] = control_dlai_median
        control_dp_map[i, j] = control_dp_median
        control_dem_map[i, j] = control_dem_median

        matched_dp_map[i, j] = matched_dp
        median_dlai_diff_map[i, j] = median_dlai_diff
        median_dem_diff_map[i, j] = median_dem_diff

        # Target CSV
        results.append({
            "lat": float(lat[i]),
            "lon": float(lon[j]),
            "koppen": float(target_koppen),
            "lulc": float(target_lulc),

            "target_dLAI": float(target_dlai),
            "target_TOP10TOT_diff": float(target_dp),

            "matched_control_dLAI_median": control_dlai_median,
            "matched_control_TOP10TOT_diff_median": control_dp_median,
            "matched_control_DEM_median": control_dem_median,

            "matched_TOP10TOT_difference": matched_dp,
            "n_valid_controls": int(len(slopes)),
            "median_dLAI_difference": median_dlai_diff,
            "median_DEM_difference": median_dem_diff,

            "sensitivity": sensitivity,
            "sensitivity_per_01_LAI": sensitivity * 0.1
        })


# Save target-level results

df = pd.DataFrame(results)

retention = (
    len(df) / candidate_targets * 100
    if candidate_targets > 0
    else np.nan
)

print("\n" + "=" * 70)
print("MOVING-WINDOW FINISHED")
print("=" * 70)
print(f"Candidate Targets = {candidate_targets:,}")
print(f"Final Targets     = {len(df):,}")
print(f"Retention         = {retention:.2f}%")

df.to_csv(
    csv_path,
    index=False,
    encoding="utf-8-sig"
)

print(f"\nTarget CSV:\n{csv_path}")


# Create the global NetCDF dataset

ds_out = xr.Dataset(
    data_vars={
        "dLAI": (
            ("lat", "lon"),
            DLAI
        ),

        "TOP10TOT_diff": (
            ("lat", "lon"),
            P
        ),

        "DEM": (
            ("lat", "lon"),
            DEM
        ),

        "koppen": (
            ("lat", "lon"),
            KOPPEN
        ),

        "lulc": (
            ("lat", "lon"),
            LULC
        ),

        "valid_data_mask": (
            ("lat", "lon"),
            base_valid.astype(np.uint8)
        ),

        "candidate_target_mask": (
            ("lat", "lon"),
            candidate_mask
        ),

        "final_target_mask": (
            ("lat", "lon"),
            final_mask
        ),

        "target_dLAI": (
            ("lat", "lon"),
            target_dlai_map
        ),

        "target_TOP10TOT_diff": (
            ("lat", "lon"),
            target_dp_map
        ),

        "sensitivity": (
            ("lat", "lon"),
            sensitivity_map
        ),

        "sensitivity_per_01_LAI": (
            ("lat", "lon"),
            sensitivity_map * 0.1
        ),

        "n_valid_controls": (
            ("lat", "lon"),
            n_controls_map
        ),

        "matched_control_dLAI_median": (
            ("lat", "lon"),
            control_dlai_map
        ),

        "matched_control_TOP10TOT_diff_median": (
            ("lat", "lon"),
            control_dp_map
        ),

        "matched_control_DEM_median": (
            ("lat", "lon"),
            control_dem_map
        ),

        "matched_TOP10TOT_difference": (
            ("lat", "lon"),
            matched_dp_map
        ),

        "median_dLAI_difference": (
            ("lat", "lon"),
            median_dlai_diff_map
        ),

        "median_DEM_difference": (
            ("lat", "lon"),
            median_dem_diff_map
        )
    },

    coords={
        "lat": lat.astype(np.float32),
        "lon": lon.astype(np.float32)
    }
)


# Variable and dataset attributes

ds_out["dLAI"].attrs = {
    "long_name": "LAI ensemble mean change",
    "units": "LAI"
}

ds_out["TOP10TOT_diff"].attrs = {
    "long_name": "ERA5-Land TOP10TOT change",
    "units": "mm"
}

ds_out["sensitivity"].attrs = {
    "long_name": "Target-Control sensitivity of TOP10TOT change to LAI change",
    "units": "mm per LAI",
    "method": "Median of valid Target-Control pairwise slopes"
}

ds_out["sensitivity_per_01_LAI"].attrs = {
    "units": "mm per 0.1 LAI"
}

ds_out["median_DEM_difference"].attrs = {
    "units": "m"
}

ds_out.attrs = {
    "title": "Global LAI-TOP10TOT Target-Control moving-window analysis",
    "early_period": "2001-2005",
    "late_period": "2016-2020",
    "window": "5x5",

    "target_condition": "Delta LAI > 0",

    "control_condition": (
        "Delta LAI > 0; same Koppen; same LULC; "
        "Target-Control Delta LAI >= 0.05; "
        "DEM difference <= 30 m"
    ),

    "baseline_precipitation_matching": "Not used",
    "baseline_LAI_matching": "Not used",

    "minimum_controls": MIN_CONTROLS,
    "minimum_Delta_LAI_difference": MIN_DLAI_DIFF,
    "maximum_DEM_difference_m": MAX_DEM_DIFF,

    "candidate_targets": int(candidate_targets),
    "final_targets": int(len(df)),
    "retention_percent": float(retention)
}


# Save NetCDF with compression when available

try:
    import netCDF4  # noqa
    engine = "netcdf4"
except ImportError:
    engine = "scipy"

if engine == "netcdf4":

    encoding = {}

    for var in ds_out.data_vars:

        if ds_out[var].dtype == np.uint8:
            encoding[var] = {
                "dtype": "uint8",
                "zlib": True,
                "complevel": 4
            }

        else:
            encoding[var] = {
                "dtype": "float32",
                "zlib": True,
                "complevel": 4
            }

    ds_out.to_netcdf(
        nc_path,
        engine="netcdf4",
        encoding=encoding
    )

else:

    print(
        "\nWarning: netCDF4 not found, "
        "saving without compression."
    )

    ds_out.to_netcdf(
        nc_path,
        engine="scipy"
    )


print(f"\nNetCDF:\n{nc_path}")


# Summary

print("\n" + "=" * 70)
print("FINISHED")
print("=" * 70)

print("\nFinal method:")
print("5x5 moving window")
print("Target and Control: Delta LAI > 0")
print("Same Koppen + Same LULC")
print(f"Target-Control Delta LAI >= {MIN_DLAI_DIFF}")
print(f"DEM difference <= {MAX_DEM_DIFF} m")
print(f"Minimum Controls = {MIN_CONTROLS}")
print("Early precipitation matching = NOT USED")
print("Early LAI matching = NOT USED")

print("\nOutput files:")
print(csv_path)
print(nc_path)


# %%
# WGI regional statistics and diagnostic plots
# Tests: two-sided one-sample t-test of mean sensitivity against zero,
# and two-sided paired t-test of target vs. matched-control P10 changes.
# Significance threshold: p < 0.05.

import os
import warnings
import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
import matplotlib.pyplot as plt
from scipy import stats


# File paths

# Base folder containing the first-step output and WGI region shapefile.
ROOT = r"D:\Desktop\zcFiles\A_paper2_extrems_vegetation"

# Input NetCDF: gridded moving-window results produced by section 1.
# Required fields include final_target_mask, sensitivity, target_TOP10TOT_diff,
# matched_control_TOP10TOT_diff_median and n_valid_controls.
nc_path = (
    ROOT
    + r"\moveWindow_extremePrcp_LAI"
    + r"\moveWindow_ERA5Land_TOP10TOT_LAI_01D"
    + r"\moveWindow_ERA5Land_TOP10TOT_LAI_01D.nc"
)

# Input shapefile: selected IPCC WGI reference-region boundaries.
# Required attributes: Continent, Type, Name, Acronym and geometry.
# Keep the .shp file and its .shx/.dbf/.prj companion files together.
shp_path = (
    ROOT
    + r"\SHP\IPCC-WGI-reference-regions-v4"
    + r"\WGI_Selected\WGI-selected.shp"
)

# Output folder for WGI statistics and diagnostic figures.
output_dir = (
    ROOT
    + r"\moveWindow_extremePrcp_LAI"
    + r"\moveWindow_ERA5Land_TOP10TOT_LAI_01D"
)

os.makedirs(output_dir, exist_ok=True)

# Output CSV: WGI regional sensitivity summaries and target-control tests.
csv_path = os.path.join(
    output_dir,
    "WGI_statistics.csv"
)

# Output PNG: regional P10 sensitivity statistics and significance.
fig1_path = os.path.join(
    output_dir,
    "WGI_Sensitivity_statistics.png"
)

# Output PNG: regional paired target-control P10 comparison results.
fig2_path = os.path.join(
    output_dir,
    "WGI_TargetControl_statistics.png"
)


# Helper functions

def sig_label(p):
    if not np.isfinite(p):
        return "NA"
    return "*" if p < 0.05 else "NS"


def response_label(mean_value, p):
    """Label the response using its mean and two-sided p-value."""
    if not np.isfinite(mean_value) or not np.isfinite(p):
        return "NA"
    if p >= 0.05:
        return "NS"
    return "Positive" if mean_value > 0 else "Negative"


def fmt(x, n=2):
    return "NA" if not np.isfinite(x) else f"{x:.{n}f}"


def fmt_p(p):
    if not np.isfinite(p):
        return "NA"
    if p < 0.001:
        return f"{p:.1e}"
    return f"{p:.3f}"


def fmt_pct(x):
    return "NA" if not np.isfinite(x) else f"{x * 100:.1f}%"


def fmt_ci(low, high):
    if not np.isfinite(low) or not np.isfinite(high):
        return "NA"
    return f"[{low:.2f}, {high:.2f}]"


def mean_stats(x):
    """Return the sample size and summary statistics."""
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    n = len(x)

    if n == 0:
        return n, *(np.nan for _ in range(6))

    mean = np.mean(x)
    median = np.median(x)

    if n < 2:
        return n, mean, median, np.nan, np.nan, np.nan, np.nan

    sd = np.std(x, ddof=1)
    se = sd / np.sqrt(n)
    tcrit = stats.t.ppf(0.975, n - 1)

    ci_low = mean - tcrit * se
    ci_high = mean + tcrit * se

    return n, mean, median, sd, se, ci_low, ci_high


# Read WGI regions

wgi = gpd.read_file(shp_path)

wgi = wgi[
    ["Continent", "Type", "Name", "Acronym", "geometry"]
].copy()

if wgi.crs is None:
    raise ValueError("WGI shapefile has no CRS.")

wgi = wgi.to_crs("EPSG:4326").reset_index(drop=True)
wgi["region_id"] = np.arange(len(wgi))


# Read moving-window outputs

with xr.open_dataset(nc_path) as ds:

    lat = ds["lat"].values
    lon = ds["lon"].values

    final_mask = ds["final_target_mask"].values == 1
    sensitivity = ds["sensitivity"].values

    target_dp = ds["target_TOP10TOT_diff"].values
    control_dp = ds["matched_control_TOP10TOT_diff_median"].values

    n_controls = ds["n_valid_controls"].values
    median_dlai = ds["median_dLAI_difference"].values
    median_dem = ds["median_DEM_difference"].values


# Assign retained target pixels to WGI regions

rows, cols = np.where(final_mask)

targets = gpd.GeoDataFrame(
    {
        "lat": lat[rows],
        "lon": lon[cols],
        "sensitivity": sensitivity[rows, cols],
        "target_dp": target_dp[rows, cols],
        "control_dp": control_dp[rows, cols],
        "n_controls": n_controls[rows, cols],
        "median_dLAI_difference": median_dlai[rows, cols],
        "median_DEM_difference": median_dem[rows, cols]
    },
    geometry=gpd.points_from_xy(lon[cols], lat[rows]),
    crs="EPSG:4326"
)

targets = gpd.sjoin(
    targets,
    wgi[["region_id", "geometry"]],
    how="left",
    predicate="within"
)

print("\n" + "=" * 70)
print("WGI ASSIGNMENT")
print("=" * 70)
print(f"Final Targets    = {len(targets):,}")
print(f"Assigned to WGI = {targets['region_id'].notna().sum():,}")
print(f"Unassigned      = {targets['region_id'].isna().sum():,}")


# Calculate regional statistics

results = []

for _, region in wgi.iterrows():

    sub = targets[
        targets["region_id"] == region["region_id"]
    ]

    # A. Sensitivity

    s = sub["sensitivity"].to_numpy(dtype=float)
    s = s[np.isfinite(s)]

    (
        N,
        mean_s,
        median_s,
        sd_s,
        se_s,
        ci_low,
        ci_high
    ) = mean_stats(s)

    positive_fraction = np.mean(s > 0) if N > 0 else np.nan
    negative_fraction = np.mean(s < 0) if N > 0 else np.nan

    # Two-sided one-sample t-test against zero.
    if N >= 2:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            test = stats.ttest_1samp(
                s,
                popmean=0,
                alternative="two-sided"
            )

        sens_t = float(test.statistic)
        sens_p = float(test.pvalue)

    else:
        sens_t = np.nan
        sens_p = np.nan

    sens_response = response_label(
        mean_s,
        sens_p
    )


    # B. Target vs matched-Control ΔTOP10TOT

    target = sub["target_dp"].to_numpy(dtype=float)
    control = sub["control_dp"].to_numpy(dtype=float)

    valid = (
        np.isfinite(target)
        &
        np.isfinite(control)
    )

    target = target[valid]
    control = control[valid]

    diff = target - control

    (
        pair_N,
        diff_mean,
        diff_median,
        diff_sd,
        diff_se,
        diff_ci_low,
        diff_ci_high
    ) = mean_stats(diff)

    target_mean = np.mean(target) if pair_N > 0 else np.nan
    control_mean = np.mean(control) if pair_N > 0 else np.nan

    # Two-sided paired t-test for target and control changes.
    if pair_N >= 2:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            test = stats.ttest_rel(
                target,
                control,
                alternative="two-sided"
            )

        pair_t = float(test.statistic)
        pair_p = float(test.pvalue)

    else:
        pair_t = np.nan
        pair_p = np.nan

    pair_response = response_label(
        diff_mean,
        pair_p
    )


    # C. Matching diagnostics

    mean_controls = (
        sub["n_controls"].mean()
        if len(sub) > 0 else np.nan
    )

    median_controls = (
        sub["n_controls"].median()
        if len(sub) > 0 else np.nan
    )

    median_dlai_diff = (
        sub["median_dLAI_difference"].median()
        if len(sub) > 0 else np.nan
    )

    median_dem_diff = (
        sub["median_DEM_difference"].median()
        if len(sub) > 0 else np.nan
    )


    results.append({

        "region_id": region["region_id"],
        "Continent": region["Continent"],
        "Type": region["Type"],
        "Name": region["Name"],
        "Acronym": region["Acronym"],

        # Sensitivity
        "N": N,
        "Mean_sensitivity": mean_s,
        "Median_sensitivity": median_s,
        "SD_sensitivity": sd_s,
        "SE_sensitivity": se_s,
        "CI95_low": ci_low,
        "CI95_high": ci_high,

        "Positive_fraction": positive_fraction,
        "Negative_fraction": negative_fraction,

        "Sensitivity_t": sens_t,
        "Sensitivity_p": sens_p,
        "Sensitivity_sig": sig_label(sens_p),
        "Sensitivity_response": sens_response,

        # Target-Control
        "Pair_N": pair_N,
        "Target_dP_mean": target_mean,
        "Control_dP_mean": control_mean,

        "Target_Control_diff_mean": diff_mean,
        "Target_Control_diff_median": diff_median,
        "Target_Control_diff_SD": diff_sd,
        "Target_Control_diff_SE": diff_se,
        "Target_Control_CI95_low": diff_ci_low,
        "Target_Control_CI95_high": diff_ci_high,

        "Paired_t": pair_t,
        "Paired_t_p": pair_p,
        "Paired_t_sig": sig_label(pair_p),
        "Target_Control_response": pair_response,

        # Matching
        "Mean_controls": mean_controls,
        "Median_controls": median_controls,
        "Median_dLAI_difference": median_dlai_diff,
        "Median_DEM_difference": median_dem_diff
    })


# Save regional statistics

stats_df = pd.DataFrame(results)

stats_df = (
    stats_df
    .sort_values(["Continent", "Name"])
    .reset_index(drop=True)
)

stats_df.to_csv(
    csv_path,
    index=False,
    encoding="utf-8-sig"
)

print(f"\nWGI statistics saved:\n{csv_path}")


# Join statistics to region geometries

wgi_stats = wgi.merge(
    stats_df.drop(
        columns=["Continent", "Type", "Name", "Acronym"]
    ),
    on="region_id",
    how="left"
)

label_points = wgi_stats.geometry.representative_point()

plt.rcParams["font.family"] = "DejaVu Sans"


# Figure 1: Sensitivity statistics

fig, ax = plt.subplots(
    figsize=(28, 13),
    dpi=600
)

wgi_stats.plot(
    ax=ax,
    facecolor="white",
    edgecolor="black",
    linewidth=0.7
)

for idx, row in wgi_stats.iterrows():

    pt = label_points.loc[idx]

    text = (
        f"{row['Acronym']}\n"
        f"N={int(row['N']) if np.isfinite(row['N']) else 'NA'}\n"
        f"Mean±SE={fmt(row['Mean_sensitivity'])}"
        f"±{fmt(row['SE_sensitivity'])}\n"
        f"Median={fmt(row['Median_sensitivity'])}\n"
        f"SD={fmt(row['SD_sensitivity'])}\n"
        f"95%CI={fmt_ci(row['CI95_low'], row['CI95_high'])}\n"
        f"Positive={fmt_pct(row['Positive_fraction'])}\n"
        f"t={fmt(row['Sensitivity_t'])}\n"
        f"P={fmt_p(row['Sensitivity_p'])} "
        f"{row['Sensitivity_sig']}"
    )

    ax.text(
        pt.x,
        pt.y,
        text,
        ha="center",
        va="center",
        fontsize=6.3,
        linespacing=1.20,
        fontfamily="DejaVu Sans Mono",
        bbox=dict(
            facecolor="white",
            edgecolor="none",
            alpha=0.82,
            boxstyle="round,pad=0.18"
        )
    )

ax.set_title(
    "WGI Regional Statistics of LAI–TOP10TOT Sensitivity",
    fontsize=16
)

ax.set_axis_off()

fig.text(
    0.5,
    0.015,
    (
        "Two-sided one-sample t-test: "
        "H0 = mean sensitivity = 0; "
        "* P < 0.05; NS = not significant."
    ),
    ha="center",
    fontsize=10
)

plt.tight_layout(rect=[0, 0.03, 1, 0.98])

fig.savefig(
    fig1_path,
    dpi=600,
    bbox_inches="tight"
)

plt.show()


# Figure 2: Target-control differences

fig, ax = plt.subplots(
    figsize=(28, 13),
    dpi=600
)

wgi_stats.plot(
    ax=ax,
    facecolor="white",
    edgecolor="black",
    linewidth=0.7
)

for idx, row in wgi_stats.iterrows():

    pt = label_points.loc[idx]

    text = (
        f"{row['Acronym']}\n"
        f"N={int(row['Pair_N']) if np.isfinite(row['Pair_N']) else 'NA'}\n"
        f"Target={fmt(row['Target_dP_mean'])}\n"
        f"Control={fmt(row['Control_dP_mean'])}\n"
        f"Diff±SE={fmt(row['Target_Control_diff_mean'])}"
        f"±{fmt(row['Target_Control_diff_SE'])}\n"
        f"MedianDiff={fmt(row['Target_Control_diff_median'])}\n"
        f"95%CI={fmt_ci(row['Target_Control_CI95_low'], row['Target_Control_CI95_high'])}\n"
        f"t={fmt(row['Paired_t'])}\n"
        f"P={fmt_p(row['Paired_t_p'])} "
        f"{row['Paired_t_sig']}"
    )

    ax.text(
        pt.x,
        pt.y,
        text,
        ha="center",
        va="center",
        fontsize=6.3,
        linespacing=1.20,
        fontfamily="DejaVu Sans Mono",
        bbox=dict(
            facecolor="white",
            edgecolor="none",
            alpha=0.82,
            boxstyle="round,pad=0.18"
        )
    )

ax.set_title(
    "WGI Target–Control Differences in TOP10TOT Change",
    fontsize=16
)

ax.set_axis_off()

fig.text(
    0.5,
    0.015,
    (
        "Two-sided paired t-test: "
        "H0 = mean(Target - Control) = 0; "
        "* P < 0.05; NS = not significant."
    ),
    ha="center",
    fontsize=10
)

plt.tight_layout(rect=[0, 0.03, 1, 0.98])

fig.savefig(
    fig2_path,
    dpi=600,
    bbox_inches="tight"
)

plt.show()


# Print summary table

pd.set_option("display.max_rows", None)
pd.set_option("display.width", 250)

print("\n" + "=" * 150)
print("WGI RESULTS")
print("=" * 150)

print(
    stats_df[
        [
            "Acronym",
            "N",
            "Mean_sensitivity",
            "Median_sensitivity",
            "SE_sensitivity",
            "Positive_fraction",
            "Sensitivity_t",
            "Sensitivity_p",
            "Sensitivity_response",

            "Target_dP_mean",
            "Control_dP_mean",
            "Target_Control_diff_mean",
            "Paired_t",
            "Paired_t_p",
            "Target_Control_response"
        ]
    ].to_string(
        index=False,
        float_format=lambda x: f"{x:.4f}"
    )
)

print("\nOutput files:")
print(csv_path)
print(fig1_path)
print(fig2_path)


# %%
# ERA5-Land sensitivity and paired-test statistics by WGI region
# Exports regional sample sizes, sensitivity summaries, confidence intervals,
# and two-sided t-tests (p < 0.05).

import os
import warnings
import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
from scipy import stats


# File paths

# Base folder containing the first-step output and WGI region shapefile.
ROOT = r"D:\Desktop\zcFiles\A_paper2_extrems_vegetation"

# Input NetCDF: gridded moving-window results produced by section 1.
# Used to extract retained target pixels, sensitivities and P10 changes.
nc_path = (
    ROOT
    + r"\moveWindow_extremePrcp_LAI"
    + r"\moveWindow_ERA5Land_TOP10TOT_LAI_01D"
    + r"\moveWindow_ERA5Land_TOP10TOT_LAI_01D.nc"
)

# Input shapefile: selected IPCC WGI reference-region boundaries.
# Required attributes: Continent, Type, Name, Acronym and geometry.
# Keep all shapefile components (.shp, .shx, .dbf, .prj) together.
wgi_path = (
    ROOT
    + r"\SHP\IPCC-WGI-reference-regions-v4"
    + r"\WGI_Selected\WGI-selected.shp"
)

# Output folder for the regional statistics table.
output_dir = (
    ROOT
    + r"\moveWindow_extremePrcp_LAI"
    + r"\moveWindow_ERA5Land_TOP10TOT_LAI_01D"
)

os.makedirs(output_dir, exist_ok=True)

# Output CSV: ERA5-Land WGI regional sensitivity statistics,
# 95% confidence intervals and paired target-control t-tests.
csv_path = os.path.join(
    output_dir,
    "WGI_statistics_ERA5Land.csv"
)

ALPHA = 0.05


# Helper functions

def sig_label(p):
    if not np.isfinite(p):
        return "NA"
    return "Significant" if p < ALPHA else "NS"


def summary_stats(x):
    """Return N, mean, median, SE, SD, and the 95% confidence interval."""

    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]

    n = len(x)

    if n == 0:
        return 0, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan

    mean = np.mean(x)
    median = np.median(x)

    if n < 2:
        return n, mean, median, np.nan, np.nan, np.nan, np.nan

    sd = np.std(x, ddof=1)
    se = sd / np.sqrt(n)

    tcrit = stats.t.ppf(
        0.975,
        df=n - 1
    )

    ci_low = mean - tcrit * se
    ci_high = mean + tcrit * se

    return n, mean, median, se, sd, ci_low, ci_high


# Read WGI regions

wgi = gpd.read_file(wgi_path)

wgi = wgi[
    [
        "Continent",
        "Type",
        "Name",
        "Acronym",
        "geometry"
    ]
].copy()

if wgi.crs is None:
    raise ValueError("WGI shapefile has no CRS.")

wgi = (
    wgi
    .to_crs("EPSG:4326")
    .reset_index(drop=True)
)

wgi["region_id"] = np.arange(len(wgi))


# Read ERA5-Land moving-window outputs

with xr.open_dataset(nc_path) as ds:

    lat = ds["lat"].values
    lon = ds["lon"].values

    final_mask = (
        ds["final_target_mask"].values == 1
    )

    sensitivity = ds["sensitivity"].values

    target_dp = ds[
        "target_TOP10TOT_diff"
    ].values

    control_dp = ds[
        "matched_control_TOP10TOT_diff_median"
    ].values


# Assign retained target pixels to WGI regions

rows, cols = np.where(final_mask)

targets = gpd.GeoDataFrame(
    {
        "sensitivity":
            sensitivity[rows, cols],

        "target_dp":
            target_dp[rows, cols],

        "control_dp":
            control_dp[rows, cols]
    },

    geometry=gpd.points_from_xy(
        lon[cols],
        lat[rows]
    ),

    crs="EPSG:4326"
)

targets = gpd.sjoin(
    targets,
    wgi[["region_id", "geometry"]],
    how="left",
    predicate="within"
)

print("\n" + "=" * 70)
print("ERA5-Land — WGI STATISTICS")
print("=" * 70)
print(f"Final Targets    = {len(targets):,}")
print(f"Assigned to WGI = {targets['region_id'].notna().sum():,}")
print(f"Unassigned      = {targets['region_id'].isna().sum():,}")


# Calculate regional statistics

results = []

for _, region in wgi.iterrows():

    sub = targets[
        targets["region_id"] == region["region_id"]
    ]


    # A. Sensitivity summary

    s = sub[
        "sensitivity"
    ].to_numpy(dtype=float)

    s = s[np.isfinite(s)]

    (
        N,
        mean_s,
        median_s,
        se_s,
        sd_s,
        ci_low,
        ci_high
    ) = summary_stats(s)

    positive_percent = (
        np.mean(s > 0) * 100
        if N > 0
        else np.nan
    )


    # Test whether mean sensitivity differs from zero.
    if N >= 2:

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")

            test = stats.ttest_1samp(
                s,
                popmean=0,
                alternative="two-sided"
            )

        sensitivity_t = float(test.statistic)
        sensitivity_p = float(test.pvalue)

    else:

        sensitivity_t = np.nan
        sensitivity_p = np.nan


    # B. Target vs matched-Control

    target = sub[
        "target_dp"
    ].to_numpy(dtype=float)

    control = sub[
        "control_dp"
    ].to_numpy(dtype=float)

    valid = (
        np.isfinite(target)
        &
        np.isfinite(control)
    )

    target = target[valid]
    control = control[valid]


    # Test paired target-control differences.
    if len(target) >= 2:

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")

            test = stats.ttest_rel(
                target,
                control,
                alternative="two-sided"
            )

        paired_t = float(test.statistic)
        paired_p = float(test.pvalue)

    else:

        paired_t = np.nan
        paired_p = np.nan


    # Store regional results.

    results.append({

        "Continent":
            region["Continent"],

        "Type":
            region["Type"],

        "Name":
            region["Name"],

        "Acronym":
            region["Acronym"],

        "N":
            N,

        "Mean_sensitivity":
            mean_s,

        "Median_sensitivity":
            median_s,

        "SE_sensitivity":
            se_s,

        "SD_sensitivity":
            sd_s,

        "CI95_low":
            ci_low,

        "CI95_high":
            ci_high,

        "Positive_percent":
            positive_percent,

        "Sensitivity_t":
            sensitivity_t,

        "Sensitivity_p":
            sensitivity_p,

        "Sensitivity_sig":
            sig_label(sensitivity_p),

        "Paired_t":
            paired_t,

        "Paired_p":
            paired_p,

        "Paired_sig":
            sig_label(paired_p)
    })


# Save CSV

stats_df = pd.DataFrame(results)

stats_df = (
    stats_df
    .sort_values(
        [
            "Continent",
            "Name"
        ]
    )
    .reset_index(drop=True)
)

stats_df.to_csv(
    csv_path,
    index=False,
    encoding="utf-8-sig"
)

print("\n" + "=" * 70)
print("FINISHED")
print("=" * 70)

print(f"\nOutput:\n{csv_path}")

print("\nPreview:")
print(
    stats_df.to_string(
        index=False,
        float_format=lambda x: f"{x:.4f}"
    )
)
