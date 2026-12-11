"""Классификация парных очищенных ридов Kraken2."""
import sys
from common import CFG, done, out, run, samples

if CFG["kraken_db"] == "SET_KRAKEN_DB":
    raise SystemExit("Укажи kraken_db в scripts/common.py")

for s in samples(sys.argv[1] if len(sys.argv) > 1 else None):
    report = out("kraken2", f"{s}.kreport")
    if done(report):
        print("Уже готово:", s)
        continue
    run(["kraken2", "--db", CFG["kraken_db"], "--paired", "--gzip-compressed", "--threads", CFG["threads"],
         "--report", report, "--output", "/dev/null",
         out("hostfree", f"{s}_R1.fastq.gz"), out("hostfree", f"{s}_R2.fastq.gz")],
        out("logs", f"{s}.kraken.log"))


