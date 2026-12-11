"""Фильтрация адаптеров и ридов через fastp."""
import sys
from common import CFG, done, out, raw, run, samples

for s in samples(sys.argv[1] if len(sys.argv) > 1 else None):
    r1 = out("fastp", f"{s}_R1.fastq.gz")
    r2 = out("fastp", f"{s}_R2.fastq.gz")
    js = out("fastp", f"{s}.json")
    html = out("fastp", f"{s}.html")
    if done(r1, r2, js, html):
        print("Уже готово:", s)
        continue
    run(["fastp", "-i", raw(s, 1), "-I", raw(s, 2), "-o", r1, "-O", r2,
         "--detect_adapter_for_pe", "-w", CFG["threads"], "-j", js, "-h", html],
        out("logs", f"{s}.fastp.log"))
