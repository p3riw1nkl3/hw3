#!/bin/bash
#SBATCH --job-name=gsm_dl
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=04:00:00
#SBATCH --output=logs/slurm_%j.out


set -euo pipefail
list="$1"; out="${2:-fastq}"
mkdir -p "$out" logs
exec 2> >(tee -a logs/commands.log >&2)

while read -r gsm _; do
  [[ -z "$gsm" || "$gsm" == \#* ]] && continue
  echo ">>> $gsm" >&2

  # GSM -> SRX
  srx=$(curl -fSL "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$gsm&targ=self&form=text&view=quick" \
    | grep -oE 'SRX[0-9]+' | head -n1 || true)
  if [[ -z "$srx" ]]; then
    echo "$gsm: SRA not found" | tee -a logs/failed.txt >&2
    continue
  fi

  # SRX -> FASTQ
  tsv="$out/$gsm.filereport.tsv"
  [[ -s "$tsv" ]] || curl -fSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$srx&result=read_run" -o "$tsv"

  # download
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="fastq_ftp") c=i; next} {print $c}' "$tsv" \
    | tr ';' '\n' | grep . | while read -r url; do
        f="$out/$(basename "$url")"
        [[ -s "$f" ]] || curl -fL "https://$url" -o "$f"
      done


done < "$list"
