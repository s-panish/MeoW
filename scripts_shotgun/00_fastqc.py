"""FastQC сырых FASTQ и общий MultiQC."""
import sys
from common import CFG, out, raw, run, samples

if CFG["run_fastqc"]:
    chosen = samples(sys.argv[1] if len(sys.argv) > 1 else None)
    qc = out("fastqc", "placeholder").parent
    files = [raw(s, mate) for s in chosen for mate in (1, 2)]
    run(["fastqc", "-t", CFG["threads"], "--outdir", qc, *files], out("logs", "fastqc.log"))
    run(["multiqc", "-f", "-o", out("multiqc", "multiqc_report.html").parent, qc],
        out("logs", "multiqc.log"))
