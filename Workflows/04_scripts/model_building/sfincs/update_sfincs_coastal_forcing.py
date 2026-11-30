# %%
# Add event forcing (precip / coastal water level / wind / discharge / obs points) to a SFINCS
# base model — HydroMT v1 / hydromt_sfincs v2. Migrated from the v0 setup_*/opt API: forcing is
# now applied as a `steps` list of component methods via mod.update(steps=...).
from datetime import datetime as datetime
from os.path import basename, join, exists
import logging
import shutil
import os
import numpy as np
import hydromt
from hydromt.data_catalog import DataCatalog
from hydromt_sfincs import SfincsModel

# v1: hydromt.log.setuplog is removed; use stdlib logging so the existing logger.info calls work
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("compass")

# %%
if "snakemake" in locals():
    tc_name                 = snakemake.params.tc_name
    sfincs_mod_no_forcing   = snakemake.params.dir_run_no_forcing
    sfincs_mod_with_forcing = snakemake.params.dir_run_with_forcing
    data_cats               = snakemake.params.data_cats
    wind_forcing            = snakemake.params.wind_forcing
    start_time              = snakemake.params.start_time
    end_time                = snakemake.params.end_time
    precip_forcing          = snakemake.wildcards.precip_forcing
    use_dfm                 = snakemake.params.use_dfm
    use_waves               = snakemake.params.get('use_waves', False)
    coastal_ts              = snakemake.params.coastal_ts
    dfm_output              = snakemake.params.dfm_output
    utmzone                 = snakemake.params.utmzone
    obs_points              = snakemake.params.sfincs_obs_points
    skip_coastal_forcing    = snakemake.params.get('skip_coastal_forcing', False)
    skip_discharge_forcing  = snakemake.params.get('skip_discharge_forcing', False)
    skip_precip_forcing     = snakemake.params.get('skip_precip_forcing', False)
    dtmapout                = float(snakemake.params.get('sfincs_dtmapout', 3600))
else:
    region                  = "durban"
    utmzone                 = '36s'
    tc_name                 = "Durban_April2022"
    wind_forcing            = 'no_wind'
    precip_forcing          = 'era5_hourly'
    dfm_res                 = "450"
    bathy                   = "gebco2024_MZB"
    tidemodel               = 'GTSMv41opendap'
    coastal_ts              = "gtsm_codec_reanalysis_hourly_v3"
    data_cats               = [
        '../../../03_data_catalogs/datacatalog_general_v1___linux.yml',
        '../../../03_data_catalogs/datacatalog_SFINCS_obspoints_v1___linux.yml',
        '../../../03_data_catalogs/datacatalog_SFINCS_coastal_coupling_v1___linux.yml',
        '../../../03_data_catalogs/datacatalog_CF_forcing_v1___linux.yml',
    ]
    start_time = "20220410 000000"
    end_time = "20220413 000000"
    use_dfm                 = False
    use_waves               = False
    skip_coastal_forcing    = True
    skip_discharge_forcing  = True
    skip_precip_forcing     = False
    dtmapout                = 3600
    sfincs_mod_no_forcing   = f"/p/11210471-001-compass/02_Models/{region}/Durban2022/sfincs"
    sfincs_mod_with_forcing = f"/p/11210471-001-compass/03_Runs/{region}/Durban2022/sfincs/event_{precip_forcing}_{coastal_ts}"
    obs_points              = "/p/11210471-001-compass/01_Data/sfincs_obs_points/obs_locs_durban.geojson"


# %%
data_cat = DataCatalog(data_cats)

if not exists(sfincs_mod_with_forcing):
    os.makedirs(sfincs_mod_with_forcing)

# %%
# Build the v1 steps list. Order matters: config first, then the forcing components.
steps = []

# SFINCS only creates sfincs_map.nc when dtmapout > 0, and zsmax (dtmaxout) is written into
# that file, so dtmapout=0 would lose the max flood maps. Use a large value to thin the output.
if dtmapout <= 0:
    raise ValueError(
        f"sfincs_dtmapout={dtmapout}: must be > 0, otherwise SFINCS writes no sfincs_map.nc "
        "(and so no zsmax). Use a large interval (e.g. 86400) to reduce the map output size."
    )

# Base config (replaces setup_config): time + output settings
config_data = {
    'dtmapout': dtmapout,  # snapshot interval in sfincs_map.nc; run config key sfincs_dtmapout (v2 ignores the old 'dtout' alias)
    'dtmaxout': 86400,   # 24-h zsmax windows; sfincs_postprocess.py plots one map per window
    'dthisout': 3600,
    'storemeteo': 1,
    'utmzone': utmzone,
    'tref': start_time,
    'tstart': start_time,
    'tstop': end_time,
}

# Rainfall forcing (setup_precip_forcing_from_grid -> precipitation.create)
if skip_precip_forcing:
    logger.info("Skipping precipitation forcing on the SFINCS grid (skip_precip_forcing=True)")
else:
    precip_name = precip_forcing
    steps.append({"precipitation.create": dict(precip=precip_name, aggregate=False)})

# Coastal water level forcing (setup_waterlevel_forcing -> water_level.create)
if not skip_coastal_forcing:
    if use_dfm and use_waves:
        logger.info(f"Adding coastal water level forcing from D-FM with waves: {dfm_output}_waves")
        steps.append({"water_level.create": dict(geodataset=f'{dfm_output}_waves', buffer=1000, merge=False)})
    elif use_dfm:
        logger.info(f"Adding coastal water level forcing from D-FM: {dfm_output}")
        steps.append({"water_level.create": dict(geodataset=dfm_output, buffer=1000, merge=False)})
    else:
        logger.info(f"Adding coastal water level forcing from time series: {coastal_ts}")
        steps.append({"water_level.create": dict(geodataset=coastal_ts, buffer=1000, merge=False)})
else:
    logger.info("Skipping coastal water level forcing (skip_coastal_forcing=True)")

# Observation points (setup_observation_points -> observation_points.create)
if exists(obs_points):
    try:
        import json
        with open(obs_points, 'r') as f:
            obs_data = json.load(f)
        if obs_data.get('features') and len(obs_data['features']) > 0:
            steps.append({"observation_points.create": dict(locations=obs_points, merge=False)})
            logger.info(f"Adding {len(obs_data['features'])} observation points from {obs_points}")
        else:
            logger.info(f"Skipping observation points (empty GeoJSON file: {obs_points})")
    except Exception as e:
        logger.warning(f"Could not read observation points file {obs_points}: {e}")
else:
    logger.info(f"Skipping observation points (file not found: {obs_points})")

# Wind forcing (spiderweb via config.spwfile, or gridded via wind.create)
wind_forcing_str = str(wind_forcing).lower() if wind_forcing is not None else "none"
SKIP_WIND_KEYWORDS = ["no_wind", "none", "false", ""]
if wind_forcing_str not in SKIP_WIND_KEYWORDS:
    logger.info(f"Adding wind forcing using: {wind_forcing}")
    if 'spw' in wind_forcing_str:  # spiderweb file
        logger.info(f"Setting up SPIDERWEB wind forcing for: {wind_forcing}")
        spw_input = data_cat.get_source(wind_forcing).uri   # v1: .path -> get_source().uri
        spw_file = os.path.basename(spw_input)
        spw_copy = os.path.join(sfincs_mod_with_forcing, spw_file)
        shutil.copyfile(spw_input, spw_copy)
        config_data["spwfile"] = os.path.basename(spw_file)
        logger.info(f"Set SFINCS config: spwfile='{os.path.basename(spw_file)}', meteotype='spiderweb'")
    else:  # gridded wind (e.g. ERA5)
        logger.info(f"Setting up gridded wind forcing using data catalog entry: {wind_forcing}")
        steps.append({"wind.create": dict(wind=wind_forcing)})
else:
    logger.info(f"Skipping wind forcing based on configuration value: '{wind_forcing}'")

# Discharge forcing from gridded data (setup_discharge_forcing_from_grid ->
# discharge_points.create_from_grid)
if not skip_discharge_forcing:
    if "snakemake" in locals():
        discharge_forcing = snakemake.params.get('discharge_forcing', None)
        discharge_uparea = snakemake.params.get('discharge_uparea', 'glofas_uparea')
    else:
        discharge_forcing = 'glofas_v4_durban_apr2022'
        discharge_uparea = 'glofas_uparea'
    if discharge_forcing:
        logger.info(f"Adding discharge forcing from gridded data: {discharge_forcing}")
        steps.append({"discharge_points.create_from_grid": dict(
            discharge=discharge_forcing,
            uparea=discharge_uparea,
            wdw=1,
            rel_error=0.1,
            abs_error=100,
        )})
    else:
        logger.info("No discharge_forcing specified, skipping discharge forcing")
else:
    logger.info("Skipping discharge forcing (skip_discharge_forcing=True)")

# config.update goes first in the steps list
steps.insert(0, {"config.update": config_data})

# %%
# Read the base model and apply the forcing steps. We write=False here so the precip can be
# sanitised (see below) before anything hits disk.
mod = SfincsModel(root=sfincs_mod_no_forcing, data_libs=data_cats, mode="r")
mod.update(
    model_out=sfincs_mod_with_forcing,
    write=False,
    forceful_overwrite=True,
    steps=steps,
)

# The CEH-GEAR netCDFs flag missing (offshore) cells with the netCDF default fill value
# 9.96921e+36 but do not declare a `_FillValue`/`missing_value` attribute, so hydromt reads them
# as real rainfall. precipitation.create only does .fillna(0), which does not catch the sentinel,
# so it survives into sfincs_netampr.nc and overflows to +inf once written as float32. SFINCS then
# either blows up or floods the whole domain. Replace the sentinel with 0 mm/hr; genuine NaN
# (outside the data extent) is left untouched.
if not skip_precip_forcing:
    precip_var = "precip_2d" if "precip_2d" in mod.precipitation.data else "precip"
    precip = mod.precipitation.data[precip_var]
    bad = np.isinf(precip) | (precip > 1e5)  # NaN compares False in both, so NaN is preserved
    n_bad = int(bad.sum())
    if n_bad:
        print(f"Replacing {n_bad} non-physical precip values (fill-value overflow) with 0 mm/hr")
        mod.precipitation.set(precip.where(~bad, 0.0), name=precip_var)

# The base model carries river source points (sfincs.src) and a placeholder sfincs.dis, normally
# overwritten by the Wflow coupling. Without discharge forcing, drop them so SFINCS gets no inflow.
if skip_discharge_forcing:
    mod.discharge_points.clear()

mod.write()
mod.plot_forcing()

# %%
# Copy the subgrid folder from the base model to the event model for result postprocessing.
# Always overwrite: a stale dep_subgrid.tif from an earlier build would no longer match
# sfincs_subgrid.nc and give misleading downscaled flood maps.
# Models built without subgrid.create have no subgrid folder; nothing to copy then.
subgrid_src = os.path.join(sfincs_mod_no_forcing, 'subgrid')
if os.path.isdir(subgrid_src):
    shutil.copytree(subgrid_src,
                    os.path.join(sfincs_mod_with_forcing, 'subgrid'),
                    dirs_exist_ok=True)

# %%
