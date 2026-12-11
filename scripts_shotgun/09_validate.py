"""Минимальная проверка объединённой таблицы Bracken перед R-анализом."""
import csv
from common import out, samples


def table(file):
    with file.open(newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


counts = table(out("bracken_species_counts.tsv"))
taxa = table(out("bracken_taxonomy.tsv"))
ids = counts[0][1:]
assert ids == [row[0] for row in taxa[1:]], "Разошлись NCBI taxid"
assert set(row[0] for row in counts[1:]) == set(samples()), "Не все 9 образцов"
assert len(ids) == len(set(ids)), "Повторяющиеся taxid"
assert all(float(v) >= 0 for row in counts[1:] for v in row[1:]), "Отрицательные значения"
assert sum(float(v) for row in counts[1:] for v in row[1:]) > 0, "Пустая таблица"
print(f"Проверено: {len(counts)-1} образцов; {len(ids)} видов (taxid); числа неотрицательные")
