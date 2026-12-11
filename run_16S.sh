#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

export PATH="$HOME/airlab/envs/amplicon/bin:$PATH"

mkdir -p results/16S/logs

run_stage() {
  case "$1" in
    qc) script="00_fastqc.R" ;;
    cutadapt) script="01_cutadapt.R" ;;
    filter) script="02_filter.R" ;;
    dada2) script="03_dada2.R" ;;
    taxonomy) script="04_taxonomy.R" ;;
    diversity) script="05_diversity.R" ;;
    weather) script="06_weather.R" ;;
    versions) script="07_versions.R" ;;
    *) echo "Неизвестный этап: $1" >&2; exit 2 ;;
  esac

  echo "=== 16S | $1 ==="
  Rscript "scripts_16S/$script" 2>&1 | tee "results/16S/logs/$1.log"
}

stage="${1:-all}"

if [[ "$stage" == "all" ]]; then
  for step in qc cutadapt filter dada2 taxonomy diversity versions; do
    run_stage "$step"
  done
else
  run_stage "$stage"
fi
