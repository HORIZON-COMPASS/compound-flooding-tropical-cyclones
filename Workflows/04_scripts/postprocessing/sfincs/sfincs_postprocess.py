#%% 
# Load modules
import os
import numpy as np
import matplotlib.pyplot as plt
import xarray as xr
from os.path import join
from hydromt_sfincs import SfincsModel, utils

#%%
# We read the snakemake parameters
if "snakemake" in locals():
    mapfile              = snakemake.input.mapout
    outfile              = snakemake.output.figure
    floodmap             = snakemake.output.floodmap
    dir_model_no_forcing = snakemake.params.dir_model_no_forcing
    dir_run              = snakemake.params.dir_run
    datacat              = snakemake.params.datacat
else:
    region               = "sofala"
    tc_name              = "Idai"
    wind_forcing         = 'spw_IBTrACS'
    precip_forcing       = 'era5_hourly'
    tidemodel            = 'GTSMv41opendap' # tidemodel: FES2014, FES2012, EOT20, GTSMv4.1, GTSMv4.1_opendap, tpxo80_opendap
    datacat              = [
        '../../../03_data_catalogs/datacatalog_general.yml',
        '../../../03_data_catalogs/datacatalog_SFINCS_obspoints.yml',
        '../../../03_data_catalogs/datacatalog_SFINCS_coastal_coupling.yml',
        '../../../03_data_catalogs/datacatalog_CF_forcing.yml'
        ]
    coastal_ts           = 'gtsm_codec_reanalysis_hourly_v3'
    model_name           = f"event_{precip_forcing}_{coastal_ts}"
    dir_run            = f"p:/11210471-001-compass/03_runs/{region}/{tc_name}/sfincs/{model_name}"
    mapfile              = f"{dir_run}/sfincs_map.nc"
    outfile              = f"{dir_run}/plot_output/sfincs_basemap.png"
    floodmap             = f"{dir_run}/plot_output/floodmap.tif"

#%%
print("------- Checking what we got ------")
print("Model run directory: ", dir_run)
print("mapfile: ", mapfile)
print("Output figure basemap: ", outfile)
#%%
# select the model and datacatalog
sfincs_root = dir_run
mod = SfincsModel(sfincs_root, data_libs=datacat, mode="r")

#%%
# mod.data_catalog.from_yml(datacat)
#mod.data_catalog.from_yml(datacat,root='p:/') # ---> FOR WINDOWS
#%%
# select our highest-resolution elevation dataset: the subgrid topography if the model has
# one, otherwise the regular grid elevation (model built without subgrid.create)
depfile = join(dir_run, "subgrid", "dep_subgrid.tif")
has_subgrid = os.path.isfile(depfile)
if has_subgrid:
    da_dep = mod.data_catalog.get_rasterdataset(depfile)
else:
    print(f"No {depfile}; using regular grid elevation (dep) for flood maps")
    da_dep = mod.grid.data["dep"]

# read global surface water occurance (GSWO) data to mask permanent water
# v1: model.region component is gone; use the grid component's region geometry
gswo = mod.data_catalog.get_rasterdataset("gswo", geom=mod.grid.region, buffer=1000)

# reading in the model results directly from sfincs_map.nc. mod.output.read() also parses
# sfincs_his.nc, which crashes when SFINCS writes a his file without observation points
# (only weir/structure info and zero time steps).
ds_map, _ = utils.read_sfincs_map_results(mapfile, ds_like=mod.grid.mask)

# Guard against a stale/mismatched dep_subgrid.tif (e.g. left over from an older build):
# its per-cell minimum must equal the bed level (zb = subgrid zmin) the simulation used,
# otherwise the downscaled flood map does not represent this model run.
if has_subgrid:
    da_zb = ds_map["zb"]
    da_dep_cellmin = da_dep.raster.reproject_like(da_zb, method="min")
    valid = da_zb.notnull() & da_dep_cellmin.notnull()
    frac_mismatch = float((abs(da_dep_cellmin - da_zb) > 0.01).where(valid).mean())
    if frac_mismatch > 0.01:
        raise ValueError(
            f"{depfile} does not match the subgrid used by this run "
            f"({frac_mismatch:.1%} of cells differ from zb in sfincs_map.nc). "
            "Rebuild the model / copy the dep_subgrid.tif that belongs to sfincs_subgrid.nc."
        )

#%%
### PLOT BASEMAP
fig, ax = mod.plot_basemap(
    fn_out=os.path.join(os.path.abspath(os.path.dirname(outfile)),os.path.basename(outfile)), 
    plot_geoms=True, 
    figsize=(8, 6))

#%%
### PLOT FORCING
_ = mod.plot_forcing(
    fn_out = os.path.join(os.path.abspath(os.path.dirname(outfile)),'sfincs_forcing.png'))

#%%
### PLOT MAX INUNDATION
# compute the maximum water level over all time steps
da_zsmax = ds_map["zsmax"].max(dim="timemax")

# we set a threshold to mask minimum flood depth
hmin = 0.05

# Downscale the floodmap
da_hmax = utils.downscale_floodmap(
    zsmax=da_zsmax,
    dep=da_dep,
    hmin=hmin,
    floodmap_fn=floodmap,  # Keep this for Snakemake
    reproj_method="bilinear")  # And add this for better quality

# we use the GSWO dataset to mask permanent water by first reprojecting it to the subgrid of hmax
gswo_mask = gswo.raster.reproject_like(da_hmax, method="max")

# permanent water where water occurence > 5%
da_hmax_masked = da_hmax.where(gswo_mask <= 5)

# basemap plot the masked hmax on top
fig, ax = mod.plot_basemap(
    fn_out=None,
    figsize=(8, 6),
    variable=da_hmax_masked,
    plot_bounds=False,
    plot_geoms=False,
    bmap="sat",
    zoomlevel=11,
    vmin=0,
    vmax=2.5,
    cbar_kwargs={"shrink": 0.6, "anchor": (0, 0)},
)

tstart = np.datetime_as_string(ds_map['zs'].time.values[0],'m').replace('T',' ')
tend = np.datetime_as_string(ds_map['zs'].time.values[-1],'m').replace('T',' ')
ax.set_title(f"SFINCS masked maximum water depth \n Period: {tstart} to {tend}")
fig.savefig(os.path.join(os.path.abspath(os.path.dirname(outfile)),f'sfincs_output_hmax_AllTime.png'))
del da_zsmax

# save as raster
da_hmax_masked.raster.to_raster(os.path.join(os.path.abspath(os.path.dirname(outfile)),'sfincs_output_hmax_AllTime.tif'))
da_hmax_masked.raster.to_raster(floodmap)  # This creates the expected floodmap.tif

### PLOT MAX INUNDATION PER TIMEMAX TIMESTAMP
# repeat the same steps as above, but for individual timesteps of timemax variable
for ii,timestamp in enumerate(ds_map['zsmax'].timemax.values):
    da_zsmax = ds_map["zsmax"].isel(timemax=ii)
    da_hmax = utils.downscale_floodmap(
        zsmax=da_zsmax,
        dep=da_dep,
        hmin=hmin)
    
    # permanent water where water occurence > 5%
    da_hmax_masked = da_hmax.where(gswo_mask <= 5)

    # basemap plot the masked hmax on top
    fig, ax = mod.plot_basemap(
        fn_out=None,
        figsize=(8, 6),
        variable=da_hmax_masked,
        plot_bounds=False,
        plot_geoms=False,
        bmap="sat",
        zoomlevel=11,
        vmin=0,
        vmax=2.5,
        cbar_kwargs={"shrink": 0.6, "anchor": (0, 0)},
    )
    if ii==0:
        tstart = np.datetime_as_string(ds_map['zs'].time.values[0],'m').replace('T',' ')
    else:
        tstart = np.datetime_as_string(ds_map['zsmax'].timemax.values[ii-1],'m').replace('T',' ')
    tend = np.datetime_as_string(ds_map['zsmax'].timemax.values[ii],'m').replace('T',' ')
    ax.set_title(f"SFINCS masked maximum water depth \n Period: {tstart} to {tend}")

    figname_ext = f'period_{tstart}_to_{tend}'
    for r in ((":", ""), (" ", "_"), ("-", "")):
        figname_ext = figname_ext.replace(*r)
    fig.savefig(os.path.join(os.path.abspath(os.path.dirname(outfile)),f'sfincs_output_hmax_{figname_ext}.png'))

    # save as raster
    da_hmax_masked.raster.to_raster(os.path.join(os.path.abspath(os.path.dirname(outfile)),f'sfincs_output_hmax_{figname_ext}.tif'))


### PLOT TIMESERIES OUTPUT POINTS
hisfile = os.path.join(dir_run, "sfincs_his.nc")
ds_his = xr.open_dataset(hisfile) if os.path.exists(hisfile) else None
if ds_his is not None and "point_zs" in ds_his and ds_his.sizes.get("time", 0) > 0:
    if "station_id" in ds_his:
        station_ids = ds_his["station_id"].values.astype(int)
    else:
        station_ids = np.arange(1, ds_his.sizes["stations"] + 1)

    for ii,loc_id in enumerate(station_ids):
        fig, ax = plt.subplots(1,1,figsize=(10,5))
        ax.plot(ds_his.time,ds_his['point_zs'].isel(stations=ii),color='r',label=f'')
        ax.grid()
        ax.set_title(f"Timeseries of water levels \n Location: {loc_id}")
        ax.set_ylabel("Inundation height [m]")
        fig.savefig(os.path.join(os.path.abspath(os.path.dirname(outfile)),f'sfincs_output_TS_loc_{loc_id}.png'))
else:
    print("No observation-point timeseries in sfincs_his.nc. Skipping timeseries plots.")