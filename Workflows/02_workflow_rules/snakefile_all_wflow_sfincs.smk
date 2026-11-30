### Import some useful python libraries
import os
from snakemake.io import Wildcards
from os.path import join
from itertools import product

curdir = os.getcwd()

include: 'snakefile_sfincs_build.smk'
include: 'snakefile_wflow.smk'
include: 'snakefile_sfincs_update.smk'

if os.name == 'nt': #Running on windows
    root_dir = config['root_dir']
elif os.name == "posix": #Running on linux
    root_dir = config['root_dir']
dir_runs = config['dir_runs']

runname_ids = list(config['runname_ids'].keys())
region = [value['region'] for key, value in config['runname_ids'].items()]
precip_forcing = [value['precip_forcing'] for key, value in config['runname_ids'].items()]
coastal_ts = [value['coastal_ts'] for key, value in config['runname_ids'].items()]

# To prevent unwanted wildcard underscore splitting
wildcard_constraints:
    precip_forcing='|'.join([re.escape(x) for x in precip_forcing]),
    coastal_ts='|'.join([re.escape(x) for x in coastal_ts]),

# One run per runname_id: scenarios are defined by the data catalog entries (precip_forcing, coastal_ts)
run_combinations = []
for key, value in config['runname_ids'].items():
    run_combinations.append((value['region'], key, value['precip_forcing'], value['coastal_ts']))

# Unpack into separate wildcard lists
region, runname_ids, precip_forcing, coastal_ts = zip(*run_combinations)

rule all_general:
    input:
        expand(join(root_dir, dir_runs, "{region}", "{runname}", "sfincs","event_{precip_forcing}_{coastal_ts}", "plot_output", "sfincs_basemap.png"), zip, region=region, runname=runname_ids, precip_forcing=precip_forcing, coastal_ts=coastal_ts),
