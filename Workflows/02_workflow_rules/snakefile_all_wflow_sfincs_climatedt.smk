### Import some useful python libraries
import os
from snakemake.io import Wildcards
from os.path import join
from itertools import product

curdir = os.getcwd()

include: 'snakefile_sfincs_build.smk'
include: 'snakefile_wflow_climatedt.smk'
include: 'snakefile_sfincs_update_climatedt.smk'

if os.name == 'nt': #Running on windows
    root_dir = join("p:/",config['root_dir'])
elif os.name == "posix": #Running on linux
    root_dir = join("/p", config['root_dir'])
dir_runs = config['dir_runs']

# Generate all combinations of runs based on config parameters
run_combinations = []
include_uncertainty_bounds = config.get('include_uncertainty_bounds', False)

for runname, value in config['runname_ids'].items():
    region         = value['region']
    tidemodel      = value['tidemodel']
    wind_forcing   = value['wind_forcing']

    # Support both single precip_forcing (string) and multiple (list)
    precip_forcings = value['precip_forcing'] if isinstance(value['precip_forcing'], list) else [value['precip_forcing']]

    # Get CF values - support both scalar and list formats
    cf_rain_values = value['CF_value_rain'] if isinstance(value['CF_value_rain'], list) else [value['CF_value_rain']]
    cf_wind_values = value['CF_value_wind'] if isinstance(value['CF_value_wind'], list) else [value['CF_value_wind']]
    cf_slr_values  = value['CF_value_SLR'] if isinstance(value['CF_value_SLR'], list) else [value['CF_value_SLR']]

    for precip_forcing in precip_forcings:
        # Factual run uses the first CF value from config
        factual_rain = cf_rain_values[0]
        factual_wind = cf_wind_values[0]
        factual_slr = cf_slr_values[0]
        run_combinations.append(
            (region, runname, precip_forcing, tidemodel, wind_forcing, factual_rain, factual_slr, factual_wind)
        )

        # Generate counterfactual runs (all CF values provided in config)
        for cf_rain in cf_rain_values:
            for cf_wind in cf_wind_values:
                for cf_slr in cf_slr_values:
                    # Skip if this combination matches the factual run
                    if cf_rain == factual_rain and cf_wind == factual_wind and cf_slr == factual_slr:
                        continue
                    run_combinations.append(
                        (region, runname, precip_forcing, tidemodel, wind_forcing, cf_rain, cf_slr, cf_wind)
                    )

        # Optional: Add uncertainty bounds if enabled
        if include_uncertainty_bounds:
            rain_low,  rain_high  = value['CF_rain_uncert']
            rain_med              = value['CF_value_rain'][1] if isinstance(value['CF_value_rain'], list) else value['CF_value_rain']

            wind_low,  wind_high  = value['CF_wind_uncert']
            wind_med              = value['CF_value_wind'][1] if isinstance(value['CF_value_wind'], list) else value['CF_value_wind']

            slr_low,   slr_high   = value['CF_SLR_uncert']
            slr_med               = value['CF_value_SLR'][1] if isinstance(value['CF_value_SLR'], list) else value['CF_value_SLR']

            # All drivers (low / medium / high)
            run_combinations.extend([
                (region, runname, precip_forcing, tidemodel, wind_forcing, rain_low,  slr_low,  wind_low),
                (region, runname, precip_forcing, tidemodel, wind_forcing, rain_med,  slr_med,  wind_med),
                (region, runname, precip_forcing, tidemodel, wind_forcing, rain_high, slr_high, wind_high),
            ])

            # Rain only (low / medium / high)
            run_combinations.extend([
                (region, runname, precip_forcing, tidemodel, wind_forcing, rain_low,  0, 0),
                (region, runname, precip_forcing, tidemodel, wind_forcing, rain_med,  0, 0),
                (region, runname, precip_forcing, tidemodel, wind_forcing, rain_high, 0, 0),
            ])

            # Wind only (low / medium / high)
            run_combinations.extend([
                (region, runname, precip_forcing, tidemodel, wind_forcing, 0, 0, wind_low),
                (region, runname, precip_forcing, tidemodel, wind_forcing, 0, 0, wind_med),
                (region, runname, precip_forcing, tidemodel, wind_forcing, 0, 0, wind_high),
            ])

            # SLR only (low / medium / high)
            run_combinations.extend([
                (region, runname, precip_forcing, tidemodel, wind_forcing, 0, slr_low,  0),
                (region, runname, precip_forcing, tidemodel, wind_forcing, 0, slr_med,  0),
                (region, runname, precip_forcing, tidemodel, wind_forcing, 0, slr_high, 0),
            ])

            # Wind + SLR (low / medium / high)
            run_combinations.extend([
                (region, runname, precip_forcing, tidemodel, wind_forcing, 0, slr_low,  wind_low),
                (region, runname, precip_forcing, tidemodel, wind_forcing, 0, slr_med,  wind_med),
                (region, runname, precip_forcing, tidemodel, wind_forcing, 0, slr_high, wind_high),
            ])

            # Medium mixed rain combinations only
            run_combinations.extend([
                (region, runname, precip_forcing, tidemodel, wind_forcing, rain_med, 0, wind_med),
                (region, runname, precip_forcing, tidemodel, wind_forcing, rain_med, slr_med,  0),
            ])

# Unpack into wildcard lists
region, runname_ids, precip_forcing, tidemodel, wind_forcing, CF_rain, CF_SLR, CF_wind = map(
    list, zip(*run_combinations)
)

wildcard_constraints:
    precip_forcing='|'.join([re.escape(str(x)) for x in set(precip_forcing)]),
    wind_forcing='|'.join([re.escape(str(x)) for x in set(wind_forcing)]),
    CF_SLR=r"-?\d*\.?\d+",
    CF_wind=r"-?\d*\.?\d+",
    CF_rain=r"-?\d*\.?\d+",

rule all_general:
    input:
        expand(join(root_dir, dir_runs, "{region}", "{runname}", "sfincs","event_tp_{precip_forcing}_CF{CF_rain}_{tidemodel}_CF{CF_SLR}_{wind_forcing}_CF{CF_wind}", "plot_output", "sfincs_basemap.png"), zip, region=region, runname=runname_ids, precip_forcing=precip_forcing, CF_rain=CF_rain, tidemodel=tidemodel, CF_SLR=CF_SLR, wind_forcing=wind_forcing, CF_wind=CF_wind),
