#!/bin/bash
#SBATCH --job-name=pyjob            # give the job a name
#SBATCH --output=00_execution_script_examples/logs/slurm/pyjob_%j.out       # STDOUT → this file (%j is job ID)
#SBATCH --time=00:30:00             # hh:mm:ss wall‑time
#SBATCH --partition=test          # or your queue name
#SBATCH --ntasks=1
#SBATCH --nodes=1

set -euo pipefail

echo "Starting Python script on $(hostname) at $(date)"

module load pixi
# module load python/3.10

# Installing pixi environment
pixi install --environment compass-wflow
pixi shell-hook --environment compass-wflow > hook.sh
source hook.sh

# Print current directory
echo "Running from:"
pwd

# Change to the directory where the job was submitted
cd $SLURM_SUBMIT_DIR
echo "Now in:"
pwd

# Run your script
cd ../Attribution_results/scripts

python -u Attribution_driver_combinations_unct.py

echo "Finished at $(date)"
