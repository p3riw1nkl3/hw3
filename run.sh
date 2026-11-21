#!/bin/bash
#SBATCH -p main
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH -o logs/slurm_%j.out

source /scratch/lustre/home/emzd0613/miniconda3/etc/profile.d/conda.sh
conda activate snakemake313

cd /scratch/lustre/home/emzd0613/hw3

snakemake --use-conda --cores 8 --resources mem_mb=32000 \
  --keep-going --rerun-incomplete
