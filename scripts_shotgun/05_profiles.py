"""Объединение таблиц Bracken по NCBI taxid и восстановление рангов из kreport."""
import csv
import sys
from common import out, samples

RANKS = ("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
CODES = {"D": "Kingdom", "K": "Kingdom", "P": "Phylum", "C": "Class",
         "O": "Order", "F": "Family", "G": "Genus", "S": "Species"}


def read_lineages(path):
    lineage = {}
    stack = []
    with path.open() as f:
        for line in f:
            col = line.rstrip("\n").split("\t")
            if len(col) < 6:
                continue
            label = col[5]
            depth = len(label) - len(label.lstrip(" "))
            while stack and stack[-1][0] >= depth:
                stack.pop()
            rank = CODES.get(col[3])
            if rank:
                stack.append((depth, rank, label.strip()))
            if col[3] == "S":
                lineage["taxid_" + col[4]] = {r: name for _, r, name in stack}
    return lineage


def read_bracken(sample):
    abund = {}
    names = {}
    with out("bracken", f"{sample}.bracken").open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["taxonomy_lvl"] != "S":
                continue
            taxid = "taxid_" + row["taxonomy_id"]
            abund[taxid] = float(row["new_est_reads"])
            names[taxid] = row["name"]
    lineages = read_lineages(out("bracken", f"{sample}.bracken.kreport"))
    for taxid, species_name in names.items():
        lineages.setdefault(taxid, {})["Species"] = species_name
    return abund, lineages


def write_table(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def main(chosen):
    data = {sample: read_bracken(sample) for sample in chosen}
    taxids = sorted({taxid for abund, _ in data.values() for taxid in abund})
    taxonomy = {}
    for _, (_, lineages) in data.items():
        for taxid, lineage in lineages.items():
            if taxid in taxids:
                taxonomy.setdefault(taxid, {}).update(lineage)

    write_table(out("bracken_species_counts.tsv"), ["sample_id", *taxids], [
        [sample, *(data[sample][0].get(taxid, 0) for taxid in taxids)] for sample in chosen
    ])
    write_table(out("bracken_taxonomy.tsv"), ["taxon_id", *RANKS], [
        [taxid, *(taxonomy.get(taxid, {}).get(rank, "NA") for rank in RANKS)]
        for taxid in taxids
    ])
    print(f"Образцов: {len(chosen)}, видов (taxid): {len(taxids)}")


if __name__ == "__main__":
    main(samples(sys.argv[1] if len(sys.argv) > 1 else None))
