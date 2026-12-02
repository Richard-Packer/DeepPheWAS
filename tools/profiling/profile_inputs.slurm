#!/bin/bash
# Submit from the folder that holds profile_inputs.R:
#   sbatch profile_inputs.slurm
# Results go to profile_out_ukb_alice/ in that folder; the log to profile_inputs_<jobid>.log

#SBATCH --job-name=profile_inputs
#SBATCH --partition=short
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --output=profile_inputs_%j.log
##SBATCH --account=ukb   # uncomment if your jobs need the ukb account

module load R/4.3.1

# fread() decompresses .gz input to a temporary file (the largest main file is
# several GB uncompressed), so keep temporary files out of /tmp
export TMPDIR="$PWD/tmp_profile"
mkdir -p "$TMPDIR"

Rscript profile_inputs.R

rm -rf "$TMPDIR"
