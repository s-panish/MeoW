"""Версии инструментов, зафиксированные для отчёта."""
import subprocess
from common import out

cmds = {
    "python": ["python", "--version"], "R": ["Rscript", "--version"],
    "FastQC": ["fastqc", "--version"], "MultiQC": ["multiqc", "--version"],
    "fastp": ["fastp", "--version"], "Bowtie2": ["bowtie2", "--version"],
    "SAMtools": ["samtools", "--version"], "Kraken2": ["kraken2", "--version"],
    "Bracken": ["bracken", "-v"],
    "decontam": ["Rscript", "-e", 'cat(as.character(packageVersion("decontam")))'],
    "phyloseq": ["Rscript", "-e", 'cat(as.character(packageVersion("phyloseq")))'],
    "vegan": ["Rscript", "-e", 'cat(as.character(packageVersion("vegan")))'],
    "ggplot2": ["Rscript", "-e", 'cat(as.character(packageVersion("ggplot2")))'],
}
lines = []
for name, cmd in cmds.items():
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, check=False)
        lines.append(f"{name}\t{(p.stdout + p.stderr).splitlines()[0]}")
    except (FileNotFoundError, IndexError):
        lines.append(f"{name}\tnot available")
out("tool_versions.tsv").write_text("tool\tversion\n" + "\n".join(lines) + "\n")
print("Версии записаны в results/shotgun/tool_versions.tsv")
