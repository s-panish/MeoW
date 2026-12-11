"""Коррекция оценок численности видов Bracken."""
import sys
from pathlib import Path
from common import CFG, done, out, run, samples

if CFG["kraken_db"] == "SET_KRAKEN_DB":
    raise SystemExit("Укажи kraken_db в scripts/common.py")
readlen = CFG["bracken_readlen"]
distrib = Path(CFG["kraken_db"]) / f"database{readlen}mers.kmer_distrib"
if not distrib.exists():
    raise SystemExit(f"Нет Bracken distribution-файла: {distrib}")

for s in samples(sys.argv[1] if len(sys.argv) > 1 else None):
    bk = out("bracken", f"{s}.bracken")
    kr = out("bracken", f"{s}.bracken.kreport")
    if done(bk, kr):
        print("Уже готово:", s)
        continue
    run(["bracken", "-d", CFG["kraken_db"], "-i", out("kraken2", f"{s}.kreport"),
         "-o", bk, "-w", kr, "-r", readlen, "-l", CFG["bracken_level"]],
        out("logs", f"{s}.bracken.log"))
