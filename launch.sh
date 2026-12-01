#!/usr/bin/env bash
#SBATCH --job-name=VirMarkDB
#SBATCH --output=virmarkdb-%j.log
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

module load nextflow/26.04.4

# Plain text output for the Slurm log (no interactive progress display).
nextflow run main.nf -profile conda,abims -ansi-log false -resume "$@"
