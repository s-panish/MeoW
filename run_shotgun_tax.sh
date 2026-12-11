#!/usr/bin/env bash
set -euo pipefail
export PATH="$HOME/airlab/envs/amplicon/bin:$HOME/airlab/envs/bowtie2/bin:$HOME/airlab/envs/samtools/bin:$HOME/airlab/bin:$PATH"
cd "$(dirname "$0")"

stage="${1:-all}"
sample="${2:-}"
py() { python "scripts_shotgun/$1.py" ${sample:+"$sample"}; }

case "$stage" in
  qc)                 py 00_fastqc ;;
  fastp)              py 01_fastp ;;
  host)               py 02_host ;;
  kraken)             py 03_kraken ;;
  bracken)            py 04_bracken ;;
  profiles)           python scripts_shotgun/05_profiles.py ;;
  validate)           python scripts_shotgun/09_validate.py ;;
  versions)           python scripts_shotgun/10_versions.py ;;
  decontam)           Rscript scripts_shotgun/06_decontam.R ;;
  diversity)          Rscript scripts_shotgun/07_diversity.R ;;
  diversity_microbes) Rscript scripts_shotgun/07_diversity_microbes.R ;;
  weather)            Rscript scripts_shotgun/08_weather.R ;;
  all)
    py 00_fastqc
    py 01_fastp
    py 02_host
    py 03_kraken
    py 04_bracken
    python scripts_shotgun/05_profiles.py
    python scripts_shotgun/09_validate.py
    python scripts_shotgun/10_versions.py
    Rscript scripts_shotgun/06_decontam.R
    Rscript scripts_shotgun/07_diversity.R
    Rscript scripts_shotgun/07_diversity_microbes.R
    ;;
  *) echo 'Использование: ./run_shotgun_tax.sh {qc|fastp|host|kraken|bracken|profiles|validate|versions|decontam|diversity|diversity_microbes|weather|all} [sample_id]' >&2; exit 2 ;;
esac
