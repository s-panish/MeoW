"""Общие пути и параметры shotgun-пайплайна."""
import os
import subprocess
from pathlib import Path

RAW_DIR = Path("/home/panishevasa/airlab/test_shotgun_data")
RESULTS_DIR = Path("/home/panishevasa/airlab/pipeline/results/shotgun")

CFG = {
    "threads": 4 ,
    "run_fastqc": True,
    "remove_host": True,
    "host_index": "/home/panishevasa/airlab/refdb/human/GRCh38",
    "kraken_db": "/home/panishevasa/airlab/pipeline/refdb/kraken2/k2_pluspfp_20261022",
    "bracken_readlen": 150,
    "bracken_level": "S",
}
FORCE = os.environ.get("FORCE") == "1"


def out(*names):
    p = RESULTS_DIR.joinpath(*names)
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def samples(only=None):
    ids = [p.name.removesuffix("_R1_001.fastq")
           for p in sorted(RAW_DIR.glob("*_R1_001.fastq"))]
    return [only] if only else ids


def raw(sample, mate):
    return RAW_DIR / f"{sample}_R{mate}_001.fastq"


def done(*files):
    return not FORCE and all(p.exists() and p.stat().st_size > 0 for p in files)


def run(cmd, log):
    print(" ".join(map(str, cmd)), flush=True)
    with log.open("w") as f:
        subprocess.run(list(map(str, cmd)), stdout=f, stderr=subprocess.STDOUT, check=True)


def pipe(command, log):
    run(["bash", "-o", "pipefail", "-c", command], log)
