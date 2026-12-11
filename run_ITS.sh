#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PATH="/home/panishevasa/airlab/envs/amplicon/bin:$PATH"
mkdir -p results/ITS/logs

run_stage() {
  echo "ITS: $1"
  Rscript "scripts_ITS/$2" 2>&1 | tee "results/ITS/logs/$3.log"
}

case "${1:-all}" in
  qc|fastqc) run_stage fastqc 00_fastqc.R fastqc_stage ;;
  cutadapt)  run_stage cutadapt 01_cutadapt.R cutadapt ;;
  filter)    run_stage filter 02_filter.R filter ;;
  dada2)     run_stage dada2 03_dada2.R dada2 ;;
  rdp)       run_stage rdp 04_rdp.R rdp ;;
  blast)     run_stage blast 05_blast.R blast ;;
  taxonomy)  run_stage taxonomy 06_taxonomy.R taxonomy ;;
  diversity) run_stage diversity 07_diversity.R diversity ;;
  weather)   run_stage weather 08_weather.R weather ;;
  versions)  run_stage versions 09_versions.R versions ;;
  all)
    run_stage fastqc 00_fastqc.R fastqc_stage
    run_stage cutadapt 01_cutadapt.R cutadapt
    run_stage filter 02_filter.R filter
    run_stage dada2 03_dada2.R dada2
    run_stage rdp 04_rdp.R rdp
    run_stage blast 05_blast.R blast
    run_stage taxonomy 06_taxonomy.R taxonomy
    run_stage diversity 07_diversity.R diversity
    run_stage weather 08_weather.R weather
    run_stage versions 09_versions.R versions
    ;;
  *) echo "Usage: bash scripts_ITS/run.sh {qc|cutadapt|filter|dada2|rdp|blast|taxonomy|diversity|weather|versions|all}" >&2; exit 2 ;;
esac
