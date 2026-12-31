"""Lossless projection of two MIC fields from the pinned FDA retail workbook."""
import argparse
import csv
import hashlib
from pathlib import Path
from openpyxl import load_workbook

SOURCE = "a989afc9daa0a41b116425524b1e541fdccb09498d7897423f2fec3d3afeb336"
FIELDS = ["ISOLATE_ID","YEAR","GENUS_NAME","SPECIES","MEAT_TYPE","STATE","PLATE","GEN Sign","GEN","STR Sign","STR"]

def rebuild(source, dest):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SOURCE:
        raise ValueError("Unexpected FDA snapshot")
    wb = load_workbook(source, read_only=True, data_only=True)
    records = iter(wb["Retail_Meats"].values)
    header = next(records)
    idx = {key: header.index(key) for key in FIELDS + ["GROWTH","SAMPLE_ID"]}
    ids, samples, rows = set(), set(), []
    for line, row in enumerate(records, 2):
        if (row[idx["YEAR"]] not in (2010,2014) or row[idx["GENUS_NAME"]] != "Escherichia"
            or row[idx["SPECIES"]] != "coli" or row[idx["GROWTH"]] != "YES"
            or row[idx["MEAT_TYPE"]] not in ("GB","PC")):
            continue
        isolate, sample = row[idx["ISOLATE_ID"]], row[idx["SAMPLE_ID"]]
        if not isolate or isolate in ids or not sample or sample in samples:
            raise ValueError("Missing or repeated source identity")
        ids.add(isolate)
        samples.add(sample)
        rows.append([line] + [row[idx[k]] for k in FIELDS])
    wb.close()
    if len(rows) != 862:
        raise ValueError("Unexpected cohort size")
    with dest.open("w",newline="",encoding="utf-8") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["worksheet_row"]+FIELDS)
        writer.writerows(rows)

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    rebuild(a.workbook,a.output)
