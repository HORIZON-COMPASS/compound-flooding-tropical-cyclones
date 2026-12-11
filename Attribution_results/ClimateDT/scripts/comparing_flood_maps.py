#%% Use compass-wflow pixi environment
print("Loading packages")
import math
import os
from os.path import join
from pathlib import Path
import yaml
import pandas as pd
import platform
import xarray as xr
import numpy as np
import geopandas as gpd
from hydromt_sfincs import SfincsModel
from hydromt import DataCatalog
import matplotlib.ticker as mticker
import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects
from matplotlib import gridspec
import cartopy.crs as ccrs
from rasterio.features import shapes
from shapely.geometry import box, shape
import matplotlib.dates as mdates
import rioxarray as rxr  # Required for reading TIFF files
from rasterio.enums import Resampling
import warnings
warnings.filterwarnings('ignore')

print("Current working directory:", os.getcwd())

script_dir = Path(__file__).resolve().parent
os.chdir(script_dir)

print("New working directory:", os.getcwd())


def lat_formatter(x, pos):
    direction = 'N' if x >= 0 else 'S'
    return f"{abs(x):.1f}°{direction}"

def lon_formatter(x, pos):
    direction = 'E' if x >= 0 else 'W'
    return f"{abs(x):.1f}°{direction}"

if platform.system() == "Windows":
    root_dir = "p:/"
    datacat = ['../../../Workflows/03_data_catalogs/datacatalog_general.yml',
               '../../../Workflows/03_data_catalogs/datacatalog_CF_forcing.yml']
else:
    root_dir = "/p/"
    datacat = ['../../../Workflows/03_data_catalogs/datacatalog_general___linux.yml',
               '../../../Workflows/03_data_catalogs/datacatalog_CF_forcing___linux.yml']


#%%
# Snakemake config file path
config_file = join("..", "..", "..", "Workflows",  "01_config_snakemake", "config_general_MZB.yml")

with open(config_file, "r") as f:
    config = yaml.safe_load(f)

start_time = pd.Timestamp(config["runname_ids"]["Idai"]["start_time"])
end_time = pd.Timestamp(config["runname_ids"]["Idai"]["end_time"])
time_tuple = (str(start_time), str(end_time))

# Load data catalog
data_catalog = DataCatalog(data_libs = datacat)


##### SHAPEFILES #####
# Load model region and valid mask for plotting
model_region_gdf = gpd.read_file(join("..", "..", "data", "sfincs", "gis", "region.geojson")).to_crs("EPSG:4326") 

# GSWO dataset to mask permanent water by first geprojecting it to the subgrid of hmax
gdf_valid = gpd.read_file(join("..", "..", "data", "sfincs", "gis", "valid_mask.geojson")).to_crs("EPSG:4326")
gdf_valid_plot = gdf_valid.copy()
gdf_valid_plot["geometry"] = gdf_valid_plot.geometry.simplify(
    tolerance=0.001, preserve_topology=True)

# Load Wflow model region
wflow_bbox = gpd.read_file(
    join(root_dir,"11210471-001-compass/02_Models/sofala/Idai/wflow/staticgeoms/region.geojson")
    ).to_crs("EPSG:4326")
wflow_basins = gpd.read_file(
    join(root_dir,"11210471-001-compass/02_Models/sofala/Idai/wflow/staticgeoms/basins.geojson")
    ).to_crs("EPSG:4326")
buzi_basin = wflow_basins[wflow_basins['value'] == 67]
pungwe_basin = wflow_basins[wflow_basins['value'] == 42]
wflow_region = wflow_basins.dissolve()

#%%
print("Loading sfincs model results")

# define model and data catalog file paths
base_sfincs = join(root_dir, "11210471-001-compass/03_Runs/sofala/Idai/sfincs")
base_wflow = join(root_dir, "11210471-001-compass/03_Runs/sofala/Idai/wflow")

vertegaal_et_al_dir = {
    "F_old": join(base_sfincs,"event_tp_era5_hourly_zarr_CF0_GTSMv41_CF0_era5_hourly_spw_IBTrACS_CF0"),
    "CF_low_old": join(base_sfincs,"event_tp_era5_hourly_zarr_CF-4_GTSMv41_CF-0.05_era5_hourly_spw_IBTrACS_CF-1"),
    "CF_med_old": join(base_sfincs,"event_tp_era5_hourly_zarr_CF-8_GTSMv41_CF-0.1_era5_hourly_spw_IBTrACS_CF-5"),
    "CF_high_old": join(base_sfincs,"event_tp_era5_hourly_zarr_CF-16_GTSMv41_CF-0.15_era5_hourly_spw_IBTrACS_CF-10"),
    }

climatedt_dir = {
    "F_r1_tp": join(base_sfincs,"event_tp_ClimateDT_hist_r1_CF0_GTSMv41_CF0_era5_hourly_spw_IBTrACS_CF0"),
    "F_r2_tp": join(base_sfincs,"event_tp_ClimateDT_hist_r2_CF0_GTSMv41_CF0_era5_hourly_spw_IBTrACS_CF0"),
    }

wflow_forcing_file = {"F_old":       join(base_wflow, "event_precip_era5_hourly_zarr_CF0"),
                      "CF_low_old":  join(base_wflow,"event_precip_era5_hourly_zarr_CF-4"),
                      "CF_med_old":  join(base_wflow,"event_precip_era5_hourly_zarr_CF-8"),
                      "CF_high_old": join(base_wflow,"event_precip_era5_hourly_zarr_CF-16"),
                      "F_r1_tp":     join(base_wflow,"event_precip_ClimateDT_hist_r1_CF0"),
                      "F_r2_tp":     join(base_wflow,"event_precip_ClimateDT_hist_r2_CF0"),
                     }

#%%
# Load flood model results
#####  VERTEGAAL ET AL. (2026) #####
simple_approach_models = {}
for key, model_dir in vertegaal_et_al_dir.items():
    print(f"Loading model results: {key}")
    mod = SfincsModel(model_dir, data_libs=datacat, mode="r")

    hisfile = join(model_dir, "sfincs_his.nc")
    ds_his = xr.open_dataset(hisfile, engine="netcdf4")

    # Load downscaled flood map (masked for permanent water, threshold >= 0.05 m)
    flood_file = join(model_dir, "plot_output", "floodmap.tif")
    hmax = rxr.open_rasterio(flood_file)

    if "band" in hmax.dims:
        hmax = hmax.squeeze("band", drop=True)

    mod.results["hmax_masked"] = hmax

    simple_approach_models[key] = {"sfincs_model": mod,
                                   "hisfile": ds_his}
    del hmax  # Clean up to free memory


##### CLIMATEDT #####
climatedt_models = {}
for key, model_dir in climatedt_dir.items():
    print(f"Loading model results: {key}")
    mod = SfincsModel(model_dir, data_libs=datacat, mode="r")

    hisfile = join(model_dir, "sfincs_his.nc")
    ds_his = xr.open_dataset(hisfile, engine="netcdf4")

    # Load downscaled flood map (masked for permanent water, threshold >= 0.05 m)
    flood_file = join(model_dir, "plot_output", "floodmap.tif")
    hmax = rxr.open_rasterio(flood_file)

    if "band" in hmax.dims:
        hmax = hmax.squeeze("band", drop=True)

    mod.results["hmax_masked"] = hmax

    climatedt_models[key] = {"sfincs_model": mod,
                             "hisfile": ds_his}
    del hmax  # Clean up to free memory

# wflow forcing data for plotting
for key, forcing_file in wflow_forcing_file.items():
    ds_forcing = xr.open_dataset(join(forcing_file, "events/inmaps.nc"), engine="netcdf4")
    ds_static = xr.open_dataset(join(forcing_file, "staticmaps.nc"), engine="netcdf4")
    if key in simple_approach_models:
        simple_approach_models[key]["wflow_forcing"] = ds_forcing
        simple_approach_models[key]["wflow_static"] = ds_static
    elif key in climatedt_models:
        climatedt_models[key]["wflow_forcing"] = ds_forcing
        climatedt_models[key]["wflow_static"] = ds_static


# %%
print("Plotting factual hmax masked and timeseries for specific gauges/stations")
# Plot hmax masked
old_F = simple_approach_models["F_old"]["sfincs_model"]
climatedt_F_r1 = climatedt_models["F_r1_tp"]["sfincs_model"]
climatedt_F_r2 = climatedt_models["F_r2_tp"]["sfincs_model"]

r1_diff = climatedt_F_r1.results["hmax_masked"] - old_F.results["hmax_masked"]
r2_diff = climatedt_F_r2.results["hmax_masked"] - old_F.results["hmax_masked"]
climatedt_hmax_mean = (climatedt_models["F_r1_tp"]["sfincs_model"].results["hmax_masked"] + climatedt_models["F_r2_tp"]["sfincs_model"].results["hmax_masked"]) / 2
mean_diff = climatedt_hmax_mean - old_F.results["hmax_masked"]

# Reduce raster resolution by a factor of 5 for faster plotting
factor = 5

def downsample(da):
    return da.coarsen({dim: factor for dim in da.dims if dim in ("x", "y")},
                      boundary="trim").mean()

old_F_hmax_plot = downsample(old_F.results["hmax_masked"])
r1_F_hmax_plot = downsample(climatedt_F_r1.results["hmax_masked"])
r2_F_hmax_plot = downsample(climatedt_F_r2.results["hmax_masked"])

r1_diff_plot = downsample(r1_diff)
r2_diff_plot = downsample(r2_diff)
mean_diff_plot = downsample(mean_diff)

#%%
fig, axes = plt.subplots(2, 3, figsize=(10, 7), dpi=100, constrained_layout=True,
                   subplot_kw={"projection": ccrs.PlateCarree()}, sharex=True, sharey=True)

utm_crs = ccrs.UTM(zone=36, southern_hemisphere=True)
im1 = old_F_hmax_plot.plot.pcolormesh(
    ax=axes[0,0], cmap="viridis", vmin=0, vmax=3.5, add_colorbar=False, transform=utm_crs, rasterized=True)
im2 = r1_F_hmax_plot.plot.pcolormesh(
    ax=axes[0,1], cmap="viridis", vmin=0, vmax=3.5, add_colorbar=False, transform=utm_crs, rasterized=True)
im3 = r2_F_hmax_plot.plot.pcolormesh(
    ax=axes[0,2], cmap="viridis", vmin=0, vmax=3.5, add_colorbar=False, transform=utm_crs, rasterized=True)

# difference plots
im4 = r1_diff_plot.plot.pcolormesh(
    ax=axes[1,0], cmap="BrBG", vmin=-0.5, vmax=0.5, add_colorbar=False, transform=utm_crs, rasterized=True)
im5 = r2_diff_plot.plot.pcolormesh(
    ax=axes[1,1], cmap="BrBG", vmin=-0.5, vmax=0.5, add_colorbar=False, transform=utm_crs, rasterized=True)
im6 = mean_diff_plot.plot.pcolormesh(
    ax=axes[1,2], cmap="BrBG", vmin=-0.5, vmax=0.5, add_colorbar=False, transform=utm_crs, rasterized=True)


for i, ax in enumerate(axes.flat):
    row, col = divmod(i, axes.shape[1])

    gdf_valid_plot.plot(ax=ax, color='#E0E0E0', transform=ccrs.PlateCarree(), zorder=0)
    gdf_valid_plot.boundary.plot(ax=ax, edgecolor="#585858", linewidth=0.3, transform=ccrs.PlateCarree(), zorder=1)

    # Add model region
    model_region_gdf.boundary.plot(ax=ax, edgecolor='black', linewidth=0.3, transform=ccrs.PlateCarree())

    # Set extent (based on actual lat/lon coordinates)
    minx, miny, maxx, maxy = model_region_gdf.bounds.minx.item(), model_region_gdf.bounds.miny.item(), model_region_gdf.bounds.maxx.item(), model_region_gdf.bounds.maxy.item()
    ax.set_extent([minx, maxx, miny, maxy], ccrs.PlateCarree())

    gl = ax.gridlines(draw_labels=True, linewidth=0.5, color="gray", alpha=0.5, linestyle="--")
    gl.xlocator = mticker.FixedLocator(np.arange(minx - 0.3, maxx + 0.1, 0.2))
    gl.ylocator = mticker.FixedLocator(np.arange(miny, maxy + 0.1, 0.2))
    gl.xformatter = mticker.FuncFormatter(lon_formatter)
    gl.yformatter = mticker.FuncFormatter(lat_formatter)

    gl.left_labels = (col == 0)
    gl.bottom_labels = (row == axes.shape[0] - 1)
    gl.right_labels = False
    gl.top_labels = False

    gl.xlabel_style = {"size": 9}
    gl.ylabel_style = {"size": 9}

    # ==== Plot city and river names ====
    # Plot Beira location
    ax.plot(34.848, -19.832, marker='o', color='black', markersize=4, markeredgecolor='white', transform=ccrs.PlateCarree(), zorder=5)
    text = ax.text(34.852, -19.81, "Beira", transform=ccrs.PlateCarree(),
                        fontsize=8, color='black', zorder=5)
    text.set_path_effects([path_effects.Stroke(linewidth=3, foreground='white'), path_effects.Normal()])

    # Buzi River marker and label
    ax.plot(34.43, -19.89, marker='o', color='black', markersize=4, markeredgecolor='white', transform=ccrs.PlateCarree(), zorder=5)
    text2 = ax.text(34.44, -19.87, "Buzi River", transform=ccrs.PlateCarree(),
                    fontsize=8, color='black', zorder=5)
    text2.set_path_effects([path_effects.Stroke(linewidth=3, foreground='white'), path_effects.Normal()])
    # Pungwe River marker and label
    ax.plot(34.543, -19.545, marker='o', color='black', markersize=4, markeredgecolor='white', transform=ccrs.PlateCarree(), zorder=5)
    text3 = ax.text(34.554, -19.52, "Pungwe River", transform=ccrs.PlateCarree(),
                    fontsize=8, color='black', zorder=5)
    text3.set_path_effects([path_effects.Stroke(linewidth=3, foreground='white'), path_effects.Normal()])


# Colorbar for map
cbar = fig.colorbar(im1, ax=axes[0,2], orientation="vertical", shrink=0.6, pad=0.01)
cbar.set_label('Maximum flood depth (m)', labelpad=10, fontsize=9)
cbar.ax.tick_params(labelsize=9)

cbar = fig.colorbar(im4, ax=axes[1,2], orientation="vertical", shrink=0.6, pad=0.01)
cbar.set_label('Maximum flood depth (m)', labelpad=10, fontsize=9)
cbar.ax.tick_params(labelsize=9)

axes[0,0].set_title("Vertegaal et al. (2026) factual", fontsize=10)
axes[0,1].set_title("ClimateDT r1 factual", fontsize=10)
axes[0,2].set_title("ClimateDT r2 factual", fontsize=10)
axes[1,0].set_title("ClimateDT r1 - Vertegaal et al. (2026)", fontsize=10)
axes[1,1].set_title("ClimateDT r2 - Vertegaal et al. (2026)", fontsize=10)
axes[1,2].set_title("ClimateDT mean - Vertegaal et al.(2026)", fontsize=10)

fig.suptitle("Comparison of factual maximum flood depth", fontsize=12, fontweight='bold')
fig.savefig("../figures/flood_map_old_and_climdt_F_r1r2.png", bbox_inches='tight', dpi=100)



#%%
# Resample all forcing data to a common finer grid for fair comparison
# Use F_r1_tp as reference (ClimateDT is finer than ERA5)
print("\nUsing ClimateDT (F_r1_tp) as reference grid for resampling...")
ref_sfincs_precip = climatedt_models["F_r1_tp"]["sfincs_model"].forcing['precip_2d']

print(f"Reference SFINCS grid shape: {ref_sfincs_precip.shape}")

# Resample F_old to match ClimateDT resolution
print("\nResampling F_old (ERA5) to match ClimateDT grid...")
for key in simple_approach_models.keys():
    # Resample SFINCS precip_2d
    precip_2d = simple_approach_models[key]["sfincs_model"].forcing['precip_2d']
    precip_2d_resampled = precip_2d.rio.reproject_match(ref_sfincs_precip, resampling=Resampling.bilinear) #internally sfincs also uses bilinear resampling
    simple_approach_models[key]["sfincs_model"].forcing['precip_2d'] = precip_2d_resampled
    print(f"  {key} SFINCS precip_2d: {precip_2d.shape} → {precip_2d_resampled.shape}")
    
print("Resampling complete! All datasets now on common grid for fair comparison.")

#%%
fig, axes = plt.subplots(3, 2, figsize=(15, 10), dpi=300, constrained_layout=True,
                         sharex=True, sharey=False)
                   
# Compare model forcing and timeseries for specific gauges/stations
gauges_list   = [1,2]
stations_list = [5, 40]
colors = plt.get_cmap('tab10').colors  # Tuple of 10 colors


# Plotting timeseries
axes[0,0].plot(simple_approach_models["F_old"]["hisfile"].time, 
               ds_his['point_zs'].isel(stations=stations_list[0]), color=colors[0], 
               label=f'Factual - simple')
axes[0,1].plot(simple_approach_models["F_old"]["sfincs_model"].forcing['bzs'].time, 
               simple_approach_models["F_old"]["sfincs_model"].forcing['bzs'].sel(
                   index=stations_list[1]), color=colors[0], label=f'Factual: simple')
axes[1,0].plot(simple_approach_models["F_old"]["sfincs_model"].forcing['dis'].time,
               simple_approach_models["F_old"]["sfincs_model"].forcing['dis'].sel(
                   index=gauges_list[0]), color=colors[0], label=f'Factual: simple')
axes[1,1].plot(simple_approach_models["F_old"]["sfincs_model"].forcing['dis'].time,
               simple_approach_models["F_old"]["sfincs_model"].forcing['dis'].sel(
                   index=gauges_list[1]), color=colors[0], label=f'Factual: simple')
axes[2,0].step(simple_approach_models["F_old"]["sfincs_model"].forcing['precip_2d'].time,
               simple_approach_models["F_old"]["sfincs_model"].forcing['precip_2d'].sum(dim=["x", "y"]), 
               where='post', color=colors[0], label=f'Factual - simple')
axes[2,1].step(simple_approach_models["F_old"]["wflow_forcing"]['precip'].time,
               simple_approach_models["F_old"]["wflow_forcing"]['precip'].sum(dim=["latitude", "longitude"]),
               where='post', color=colors[0], label=f'Factual - simple')

for c, model_key in enumerate(["F_r1_tp", "F_r2_tp"], start=1):
    mod_sfincs = climatedt_models[model_key]["sfincs_model"]
    mod_wflow = climatedt_models[model_key]["wflow_forcing"]
    ds_his = climatedt_models[model_key]["hisfile"]

    axes[0,0].plot(ds_his.time, ds_his['point_zs'].isel(stations=stations_list[0]), 
                   color=colors[c], label=f'Factual - {model_key}')
    axes[0,1].plot(mod_sfincs.forcing['bzs'].time, mod_sfincs.forcing['bzs'].sel(
                       index=stations_list[1]), color=colors[c], label=f'Factual - {model_key}')
    axes[1,0].plot(mod_sfincs.forcing['dis'].time, mod_sfincs.forcing['dis'].sel(
                   index=gauges_list[0]), color=colors[c], label=f'Factual: {model_key}')
    axes[1,1].plot(mod_sfincs.forcing['dis'].time, mod_sfincs.forcing['dis'].sel(
                   index=gauges_list[1]), color=colors[c], label=f'Factual: {model_key}')
    axes[2,0].step(mod_sfincs.forcing['precip_2d'].time, mod_sfincs.forcing['precip_2d'].sum(dim=["x", "y"]), 
                   where='post', color=colors[c], label=f'Factual: {model_key}')
    axes[2,1].step(mod_wflow['precip'].time, mod_wflow['precip'].sum(dim=["latitude", "longitude"]),
                   where='post', color=colors[c], label=f'Factual: {model_key}')

for ax in axes.flatten():
    ax.grid(True, linestyle='--', alpha=0.6)
    ax.set_xlim(simple_approach_models["F_old"]["sfincs_model"].forcing['precip_2d'].time.min(), ds_his.time.max())
    ax.tick_params(axis="x")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %H:%M"))

axes[0,0].legend(fontsize=8, loc="upper right", markerscale=0.8)
axes[0,0].set_ylabel("Water level height \n [m]", fontsize=9)
axes[1,0].set_ylabel("Discharge \n [m³/s]", fontsize=9)
axes[2,1].set_ylabel("Accum. precipitation Wflow \n [mm/h]", fontsize=9)
axes[2,0].set_ylabel("Accum. precipitation SFINCS \n [mm/h]", fontsize=9)
axes[2,0].set_xlabel("Day in March 2019 and time (UTC)", fontsize=9)
axes[2,1].set_xlabel("Day in March 2019 and time (UTC)", fontsize=9)

fig.savefig("../figures/comparing_sfincs_forcing.png", bbox_inches='tight', dpi=100)

   

# %%
# Use the same simulation period for all datasets
start_wflow = start_time - pd.Timedelta(days=2)
end_wflow = end_time

sources = {
    "ERA5": "era5_hourly_zarr",
    "ClimateDT r1": "ClimateDT_hist_r1",
    "ClimateDT r2": "ClimateDT_hist_r2",
    "ClimateDT r3": "ClimateDT_hist_r3",
    "ClimateDT r4": "ClimateDT_hist_r4",
    "ClimateDT r5": "ClimateDT_hist_r5",
}

ncols = min(3, len(sources))
nrows = math.ceil(len(sources) / ncols)

fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 5 * nrows),
                         constrained_layout=True, sharex=True, sharey=True)

rainfall_maps = {}
for ax, (label, source) in zip(axes.flatten(), sources.items()):
    ds = data_catalog.get_rasterdataset(source, bbox=wflow_bbox.total_bounds,
                                        time_tuple=(start_wflow, end_wflow))

    precip = ds["precip"] if isinstance(ds, xr.Dataset) else ds

    # Clip to the Wflow model region
    precip = precip.raster.clip_geom(wflow_bbox, mask=True)

    # Sum precipitation over time
    rainfall_maps[label] = precip.sum(dim="time")
    im = rainfall_maps[label].plot(ax=ax, cmap="Blues", add_colorbar=False, zorder=0)

    # Ensure all geometries use the precipitation CRS
    crs = precip.raster.crs
    wflow_region_plot = wflow_region.to_crs(crs)
    sfincs_region_plot = model_region_gdf.to_crs(crs)
    
    # Wflow model boundary
    wflow_region_plot.boundary.plot(ax=ax, edgecolor="#333333", linewidth=1.2, zorder=5)

    # Wflow basin boundaries
    pungwe_basin.boundary.plot(ax=ax, edgecolor="#CC79A7", linewidth=1.2, zorder=5)
    buzi_basin.boundary.plot(ax=ax, edgecolor="#CC79A7", linewidth=0.7, zorder=7)

    # SFINCS model boundary
    sfincs_region_plot.boundary.plot(ax=ax, edgecolor="#D55E00", linewidth=1.5,
                                     linestyle="--", zorder=6)

    ax.set_title(label)
    ax.set_aspect("equal")

fig.colorbar(im, ax=axes, label="Accumulated precipitation (check units)", shrink=0.7)

fig.savefig("../figures/comparing_rainfall_maps.png", bbox_inches='tight', dpi=100)




# %%
#%%
# Define regions
minx, miny, maxx, maxy = wflow_bbox.to_crs("EPSG:4326").total_bounds
bbox_buffered = gpd.GeoDataFrame(geometry=[box(minx - 2, miny - 2, maxx + 2, maxy + 2)],
                                 crs="EPSG:4326")

regions = {
    "(a) Wflow bbox + 2°": bbox_buffered,
    "(b) Wflow region": wflow_region,
    "(c) Buzi basin": buzi_basin,
    "(d) Pungwe basin": pungwe_basin,
    "(e) SFINCS region": model_region_gdf
}

# Use already-resampled precip forcing from models (all on common grid)
model_precip = {
    "F_old (ERA5)": simple_approach_models["F_old"]["wflow_forcing"]['precip'],
    "F_r1_tp (ClimateDT)": climatedt_models["F_r1_tp"]["wflow_forcing"]['precip'],
    "F_r2_tp (ClimateDT)": climatedt_models["F_r2_tp"]["wflow_forcing"]['precip'],
}

fig, axes = plt.subplots(3, 2, figsize=(13, 10), constrained_layout=True, sharex=True)
colors = plt.get_cmap("tab10").colors
rainfall_timeseries = {}

for i, (label, precip) in enumerate(model_precip.items()):
    print(f"Processing {label} - shape: {precip.shape}")
    
    crs = precip.rio.crs
    rainfall_timeseries[label] = {}
    
    # Identify spatial dimensions (handle both lat/lon and y/x naming)
    spatial_dims = [d for d in precip.dims if d in ['latitude', 'longitude', 'y', 'x']]
    
    for ax, (region_name, region) in zip(axes.flat, regions.items()):
        region = region.to_crs(crs)

        # Clip precipitation to region
        precip_region = precip.raster.clip_geom(region, mask=True)

        # Spatial sum precipitation per timestep
        precip_mean = precip_region.sum(dim=spatial_dims, skipna=True)

        # Cumulative precipitation over time
        precip_cumulative = precip_mean.cumsum(dim="time")

        rainfall_timeseries[label][region_name] = precip_cumulative

        ax.plot(precip_cumulative.time, precip_cumulative, color=colors[i],
                label=label, linewidth=1.5)

# Format subplots
for ax, region_name in zip(axes.flat, regions):
    ax.set_title(region_name, fontsize=11)
    ax.set_ylabel("Cumulative precipitation [mm]")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.tick_params(axis="x")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d"))
    ax.set_xlim(start_wflow, end_wflow)
axes[2,0].set_xlabel("Day in March 2019", fontsize=9)
axes[2,1].set_xlabel("Day in March 2019", fontsize=9)

axes[2, 1].axis("off")

# Shared legend
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower right", bbox_to_anchor=(0.95, 0.12), fontsize=9)

fig.suptitle("Cumulative precipitation (all on common resampled grid)", fontsize=12, fontweight="bold")
fig.savefig("../figures/cumulative_precipitation_timeseries.png", bbox_inches='tight', dpi=100)


# %%
fig, axes = plt.subplots(3, 2, figsize=(13, 10), constrained_layout=True, sharex=True)

colors = plt.get_cmap("tab10").colors
rainfall_timeseries = {}

for i, (label, precip) in enumerate(model_precip.items()):
    print(f"Processing {label}")
    
    crs = precip.rio.crs
    rainfall_timeseries[label] = {}
    
    # Identify spatial dimensions
    spatial_dims = [d for d in precip.dims if d in ['latitude', 'longitude', 'y', 'x']]

    for ax, (region_name, region) in zip(axes.flat, regions.items()):
        region = region.to_crs(crs)

        # Clip precipitation to region
        precip_region = precip.raster.clip_geom(region, mask=True)

        # Sum precipitation across all grid cells (all on same grid now)
        precip_sum = precip_region.sum(dim=spatial_dims, skipna=True)/1000  # Convert to mm x10³

        rainfall_timeseries[label][region_name] = precip_sum

        ax.plot(precip_sum.time, precip_sum, color=colors[i], label=label, linewidth=1.5)

# Format subplots
for ax, region_name in zip(axes.flat, regions):
    ax.set_title(region_name, fontsize=11)
    ax.set_ylabel("Spatially aggregated precipitation [mm x10³]")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.tick_params(axis="x")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d"))
    ax.set_xlim(start_wflow, end_wflow)

axes[2,0].set_xlabel("Day in March 2019", fontsize=9)
axes[2, 1].axis("off")

# Shared legend
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower right", bbox_to_anchor=(0.95, 0.12), fontsize=9)

fig.suptitle("Spatially aggregated precipitation (all on common resampled grid)", fontsize=12, fontweight="bold")
fig.savefig("../figures/spatially_aggregated_precipitation_timeseries.png", bbox_inches='tight', dpi=100)


#%%
# Cumulative discharge from wflow for different gauges
gauges_list = [1, 2,
               3, 4, 5, 6, 7, 8, 9, 10               
               ]  # Adjust as needed

ncols = min(3, len(gauges_list))
nrows = math.ceil(len(gauges_list) / ncols)

fig, axes = plt.subplots(nrows, ncols, figsize=(3.5 * ncols, 3 * nrows), 
                         constrained_layout=True, sharex=True)
colors = plt.get_cmap("tab10").colors

# Collect discharge data
model_dis = {
    "F_old (ERA5)": simple_approach_models["F_old"]["sfincs_model"].forcing['dis'],
    "F_r1_tp (ClimateDT)": climatedt_models["F_r1_tp"]["sfincs_model"].forcing['dis'],
    "F_r2_tp (ClimateDT)": climatedt_models["F_r2_tp"]["sfincs_model"].forcing['dis'],
}

for gauge_idx, gauge in enumerate(gauges_list):
    ax = axes.flat[gauge_idx]
    
    for i, (label, dis) in enumerate(model_dis.items()):
        # Get discharge at specific gauge
        dis_gauge = dis.sel(index=gauge)
        
        # Cumulative discharge over time
        dis_cumulative = dis_gauge.cumsum(dim="time")
        
        ax.plot(dis_cumulative.time, dis_cumulative, color=colors[i],
                label=label, linewidth=1.5)
    
    ax.set_title(f'Gauge {gauge}', fontsize=11)
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d"))
    ax.tick_params(axis="x")
    ax.set_xlim(dis_cumulative.time.min(), dis_cumulative.time.max())

    if gauge_idx == 0:
        ax.legend(fontsize=9)

    if gauge_idx // ncols == nrows - 1:
        ax.set_xlabel("Day in March 2019", fontsize=9)

    if gauge_idx % ncols == 0:
        ax.set_ylabel("Cumulative discharge [m³]", fontsize=9)

for ax in axes.flat[len(gauges_list):]:
    ax.set_visible(False)


for ax in axes.flat[len(gauges_list):]:
    ax.set_visible(False)
fig.suptitle("Cumulative discharge from wflow for different gauges", fontsize=12, fontweight="bold")
fig.savefig("../figures/cumulative_discharge_timeseries.png", bbox_inches='tight', dpi=100)
plt.show()




# %%
sources = {
    "ERA5": "era5_hourly_zarr",
    "ClimateDT_F_r1": "ClimateDT_hist_r1",
    "ClimateDT_F_r2": "ClimateDT_hist_r2",
    "ClimateDT_F_r3": "ClimateDT_hist_r3",
    "ClimateDT_F_r4": "ClimateDT_hist_r4",
    "ClimateDT_F_r5": "ClimateDT_hist_r5",
    "ClimateDT_CF_past r1": "ClimateDT_cont_r1",
    "ClimateDT_CF_past r2": "ClimateDT_cont_r2",
    "ClimateDT_CF_past r3": "ClimateDT_cont_r3",
    "ClimateDT_CF_past r4": "ClimateDT_cont_r4",
    "ClimateDT_CF_past r5": "ClimateDT_cont_r5",
    "ClimateDT_CF_fut r1": "ClimateDT_Tplus2.0K_r1",
    "ClimateDT_CF_fut r2": "ClimateDT_Tplus2.0K_r2",
    "ClimateDT_CF_fut r3": "ClimateDT_Tplus2.0K_r3",
    "ClimateDT_CF_fut r4": "ClimateDT_Tplus2.0K_r4",
    "ClimateDT_CF_fut r5": "ClimateDT_Tplus2.0K_r5",        
}

precip_all_scenarios = {}
for label, source in sources.items():
    print(f"Processing {label}")
    ds = data_catalog.get_rasterdataset(source, bbox=wflow_bbox.total_bounds,
                                        time_tuple=(start_wflow, end_wflow))
    precip_all_scenarios[label] = ds["precip"] if isinstance(ds, xr.Dataset) else ds

print("\nUsing ClimateDT_F_r1 as reference grid for resampling...")
ref_precip = precip_all_scenarios["ClimateDT_F_r1"]
print(f"Reference grid shape: {ref_precip.shape}")
# Resample F_old to match ClimateDT resolution
print("\nResampling ERA5 to match ClimateDT grid...")
# Resample SFINCS precip_2d
precip = precip_all_scenarios["ERA5"]
precip_resampled = precip.rio.reproject_match(ref_precip, resampling=Resampling.bilinear) #internally sfincs also uses bilinear resampling
precip_all_scenarios["ERA5"] = precip_resampled

print("Resampling complete! All datasets now on common grid for fair comparison.")

#%%

fig, axes = plt.subplots(3, 2, figsize=(13, 10), constrained_layout=True, sharex=True)
colors = plt.get_cmap("tab10").colors
rainfall_timeseries = {}

scenario_colors = {
    "ERA5": colors[0],
    "hist": colors[1],
    "cont": colors[2],
    "Tplus2.0K": colors[3],
}

def get_scenario(label):
    source_name = sources[label]
    if source_name == "era5_hourly_zarr":
        return "ERA5"
    for scenario in ("hist", "cont", "Tplus2.0K"):
        if source_name.startswith(f"ClimateDT_{scenario}_"):
            return scenario
    raise ValueError(f"Unknown precipitation source: {source_name}")

for label, precip in precip_all_scenarios.items():
    print(f"Processing {label}")
    scenario = get_scenario(label)
    rainfall_timeseries[label] = {}

    spatial_dims = [d for d in precip.dims if d in ["latitude", "longitude", "y", "x"]]

    for ax, (region_name, region) in zip(axes.flat, regions.items()):
        precip_region = precip.raster.clip_geom(region.to_crs(precip.rio.crs), mask=True)
        precip_sum = precip_region.sum(dim=spatial_dims, skipna=True)
        rainfall_timeseries[label][region_name] = precip_sum

        ax.plot(precip_sum.time, precip_sum, color=scenario_colors[scenario],
                alpha=1 if scenario == "ERA5" else 0.6,
                label="ERA5" if scenario == "ERA5" else "_nolegend_",
                linewidth=1)

# Plot the mean of the realizations for each scenario and region.
for scenario in ("hist", "cont", "Tplus2.0K"):
    labels = [
        label for label in rainfall_timeseries
        if get_scenario(label) == scenario
    ]
    for ax, region_name in zip(axes.flat, regions):
        members = [rainfall_timeseries[label][region_name] for label in labels]
        mean = xr.concat(members, dim="realization", join="exact").mean(
            dim="realization", skipna=False
        )
        ax.plot(
            mean.time, mean,
            color=scenario_colors[scenario],
            label=f"{scenario} mean",
            linewidth=1.5,
        )

# Format subplots
for ax, region_name in zip(axes.flat, regions):
    ax.set_title(region_name, fontsize=11)
    ax.set_ylabel("Cumulative precipitation [mm]")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.tick_params(axis="x")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d"))
    ax.set_xlim(start_wflow, end_wflow)
axes[2,0].set_xlabel("Day in March 2019", fontsize=9)
axes[2,1].set_xlabel("Day in March 2019", fontsize=9)

axes[2, 1].axis("off")

# Shared legend
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower right", bbox_to_anchor=(0.95, 0.12), fontsize=9)

fig.suptitle("Spatially aggregated precipitation", fontsize=12, fontweight="bold")
fig.savefig("../figures/all_storylines_precipitation_timeseries.png", bbox_inches='tight', dpi=100)



# %%
# Calculate RMSE and correlation 
# Calculate different delta change factors for each scenario and region
