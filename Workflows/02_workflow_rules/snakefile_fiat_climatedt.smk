### Import some useful python libraries
import os
from snakemake.io import Wildcards
from snakemake import shell
from os.path import join
from itertools import product

curdir = os.getcwd()
if os.name == 'nt': #Running on windows
    root_dir = join("p:/",config['root_dir'])
elif os.name == "posix": #Running on linux
    root_dir = join("/p", config['root_dir'])

# define other directories:
dir_data   = config["dir_data"]
dir_models = config["dir_models"]
dir_runs   = config["dir_runs"]


def get_tcname(wildcards):
    return config["runname_ids"][wildcards.runname]['tc_name']

def get_wind_forcing(wildcards):
    # Returns the data catalog handle for the .spw file 
    return config['runname_ids'][wildcards.runname]['wind_forcing']

def get_country(wildcards):
    return config['runname_ids'][wildcards.runname]['country']

def get_continent(wildcards):
    return config['runname_ids'][wildcards.runname]['continent']

def get_config(wildcards):
    config_fiat_base = config["runname_ids"][wildcards.runname]['config_fiat_base']
    return join(curdir, '..', "05_config_models", "03_fiat", config_fiat_base)

def get_datacatalog(wildcards):
    if os.name == 'nt': #Running on windows
        return join('..', "03_data_catalogs", "datacatalog_fiat.yml")
    elif os.name == "posix": #Running on linux
        return join('..', "03_data_catalogs", "datacatalog_fiat___linux.yml")


# runname_ids = list(config['runname_ids'].keys())
# region = [value['region'] for key, value in config['runname_ids'].items()]
# precip_forcing = [value['precip_forcing'] for key, value in config['runname_ids'].items()]
# tidemodel = [value['tidemodel'] for key, value in config['runname_ids'].items()]
# wind_forcing = [value['wind_forcing'] for key, value in config['runname_ids'].items()]
# CF_rain = [value['CF_value_rain'] for key, value in config['runname_ids'].items()]
# CF_SLR = [value['CF_value_SLR'] for key, value in config['runname_ids'].items()]
# CF_wind = [value['CF_value_wind'] for key, value in config['runname_ids'].items()]


run_combinations = []
for key, value in config['runname_ids'].items():
    for tp in (value['precip_forcing'] if isinstance(value['precip_forcing'], list) else [value['precip_forcing']]):
        # Support both scalar and list formats for CF_value_rain
        cf_rain_values = value['CF_value_rain'] if isinstance(value['CF_value_rain'], list) else [value['CF_value_rain']]
        cf_slr_values = value['CF_value_SLR'] if isinstance(value['CF_value_SLR'], list) else [value['CF_value_SLR']]
        cf_wind_values = value['CF_value_wind'] if isinstance(value['CF_value_wind'], list) else [value['CF_value_wind']]
        for cf_rain, cf_slr, cf_wind in product(cf_rain_values, cf_slr_values, cf_wind_values):
            run_combinations.append((value['region'], key, tp, cf_rain, value['tidemodel'], cf_slr, value['wind_forcing'], cf_wind))

# Unpack into separate wildcard lists
region, runname_ids, precip_forcing, CF_rain, tidemodel, CF_SLR, wind_forcing, CF_wind = zip(*run_combinations)

# To prevent unwanted wildcard underscore splitting
wildcard_constraints:
    precip_forcing='|'.join([re.escape(x) for x in sorted(set(precip_forcing))]),
    wind_forcing='|'.join([re.escape(x) for x in wind_forcing]),
    CF_SLR=r"-?\d*\.?\d+",  # Matches integer and floating-point numbers (positive and negative)
    CF_wind=r"-?\d*\.?\d+",
    CF_rain=r"-?\d*\.?\d+",


rule all_fiat_model:
    input:
        # expand(join(root_dir, dir_runs, "{region}", "{runname}", "fiat","event_tp_{precip_forcing}_CF{CF_rain}_{tidemodel}_CF{CF_SLR}_{wind_forcing}_CF{CF_wind}", "settings.toml"), zip, region=region, runname=runname_ids, precip_forcing=precip_forcing, CF_rain=CF_rain, tidemodel=tidemodel, CF_SLR=CF_SLR, wind_forcing=wind_forcing, CF_wind=CF_wind),
        expand(join(root_dir, dir_runs, "{region}", "{runname}", "fiat", "event_tp_{precip_forcing}_CF{CF_rain}_{tidemodel}_CF{CF_SLR}_{wind_forcing}_CF{CF_wind}", "output", "spatial.fgb"), zip, region=region, runname=runname_ids, precip_forcing=precip_forcing, CF_rain=CF_rain, tidemodel=tidemodel, CF_SLR=CF_SLR, wind_forcing=wind_forcing, CF_wind=CF_wind),

rule build_fiat_model:
    input:
        floodmap             = join(root_dir, dir_runs, "{region}", "{runname}", "sfincs","event_tp_{precip_forcing}_CF{CF_rain}_{tidemodel}_CF{CF_SLR}_{wind_forcing}_CF{CF_wind}", "plot_output", "floodmap.tif")
    params:
        dir_run_with_forcing = directory(join(root_dir, dir_runs, "{region}", "{runname}", "sfincs", "event_tp_{precip_forcing}_CF{CF_rain}_{tidemodel}_CF{CF_SLR}_{wind_forcing}_CF{CF_wind}")),
        datacat_fiat         = get_datacatalog,
        model_folder         = join(root_dir, dir_runs, "{region}", "{runname}", "fiat", "event_tp_{precip_forcing}_CF{CF_rain}_{tidemodel}_CF{CF_SLR}_{wind_forcing}_CF{CF_wind}"),
        continent            = get_continent,
        country              = get_country,
        config               = get_config,
    output:
        fiat_settings        = join(root_dir,  dir_runs, "{region}", "{runname}", "fiat", "event_tp_{precip_forcing}_CF{CF_rain}_{tidemodel}_CF{CF_SLR}_{wind_forcing}_CF{CF_wind}", "settings.toml"),
    script:
        join( '..', "04_scripts", "model_building", "fiat", "setup_fiat.py")


rule run_fiat_model:
    input:
        fiat_settings = join(root_dir, dir_runs, "{region}", "{runname}", "fiat", "event_tp_{precip_forcing}_CF{CF_rain}_{tidemodel}_CF{CF_SLR}_{wind_forcing}_CF{CF_wind}", "settings.toml"),
    params:
        dir_run_with_forcing = lambda wildcards: directory(join(root_dir, dir_runs, wildcards.region, wildcards.runname, "fiat", f"event_tp_{wildcards.precip_forcing}_CF{wildcards.CF_rain}_{wildcards.tidemodel}_CF{wildcards.CF_SLR}_{wildcards.wind_forcing}_CF{wildcards.CF_wind}")),
    output:
        out = join(root_dir, dir_runs, "{region}", "{runname}", "fiat", "event_tp_{precip_forcing}_CF{CF_rain}_{tidemodel}_CF{CF_SLR}_{wind_forcing}_CF{CF_wind}", "output", "spatial.fgb")
    run:
        if os.name == 'nt':  # For Windows
            import subprocess
            print(f"Running FIAT model with settings: {input.fiat_settings}")
            with open(join(params.dir_run_with_forcing, "fiat_log.txt"), "w") as log_file:
                subprocess.run(["fiat", "run", input.fiat_settings], stdout=log_file, stderr=subprocess.PIPE, cwd=params.dir_run_with_forcing)
            print("Finished running FIAT on Windows.")
        if os.name == 'posix':  # For Linux
            print(f"Running FIAT model with settings: {input.fiat_settings}")
            shell(f"fiat run {input.fiat_settings}")
            print("Finished running FIAT on Linux.")
