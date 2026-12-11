"""Bowtie2/SAMtools: оставляем пары, у которых оба рида не картируются на host."""
import sys
from shlex import quote
from common import CFG, done, out, pipe, samples

if CFG["remove_host"] and CFG["host_index"] == "SET_HOST_INDEX":
    raise SystemExit("Укажи host_index в scripts/common.py")

for s in samples(sys.argv[1] if len(sys.argv) > 1 else None):
    inp1 = out("fastp", f"{s}_R1.fastq.gz")
    inp2 = out("fastp", f"{s}_R2.fastq.gz")
    r1 = out("hostfree", f"{s}_R1.fastq.gz")
    r2 = out("hostfree", f"{s}_R2.fastq.gz")
    if done(r1, r2):
        print("Уже готово:", s)
        continue
    if not CFG["remove_host"]:
        for src, dest in ((inp1, r1), (inp2, r2)):
            dest.unlink(missing_ok=True)
            dest.symlink_to(src.resolve())
        print("HOST-ФИЛЬТРАЦИЯ ОТКЛЮЧЕНА:", s)
        continue
    idx = CFG["host_index"]
    bam = out("hostfree", f"{s}.unmapped.bam")
    cmd = (f"bowtie2 --very-sensitive -x {quote(idx)} -1 {quote(str(inp1))} "
           f"-2 {quote(str(inp2))} -p {CFG['threads']} "
           f"| samtools view -b -f 12 -F 0x900 -o {quote(str(bam))} -")
    pipe(cmd, out("logs", f"{s}.host_align.log"))
    cmd = (f"samtools collate -u -O {quote(str(bam))} "
           f"| samtools fastq -N -1 {quote(str(r1))} -2 {quote(str(r2))} "
           "-0 /dev/null -s /dev/null -")
    pipe(cmd, out("logs", f"{s}.host_fastq.log"))
    bam.unlink()
