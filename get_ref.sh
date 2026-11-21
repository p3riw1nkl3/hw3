#!/usr/bin/env bash
#SBATCH --job-name=gencode_dl
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --output=logs/slurm-%j.out
set -euxo pipefail

base=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50
cd reference


wget -c $base/GRCh38.primary_assembly.genome.fa.gz
wget -c $base/gencode.v50.transcripts.fa.gz
wget -c $base/gencode.v50.primary_assembly.annotation.gff3.gz
wget -c $base/MD5SUMS



grep -F -e GRCh38.primary_assembly.genome.fa.gz \
   -e gencode.v50.transcripts.fa.gz \
   -e gencode.v50.primary_assembly.annotation.gff3.gz MD5SUMS | md5sum -c -
