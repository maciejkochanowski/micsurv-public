"""Reproduce the NARMS frequency table from a downloaded FDA workbook.

Usage: python rebuild_narms.py cvm-narms-retail-meats_0.xlsx frequencies.csv [--trend]
Requires Python 3 and openpyxl. Run time depends on the size of the full workbook.
The package itself and its vignette do not need Python, Excel or network access.
"""
import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path

from openpyxl import load_workbook

SOURCE_SHA256 = "a989afc9daa0a41b116425524b1e541fdccb09498d7897423f2fec3d3afeb336"
PANEL = (0.25, 0.5, 1, 2, 4, 8, 16)
FIELDS = ("YEAR", "GENUS_NAME", "MEAT_TYPE", "GROWTH", "SPECIES", "PLATE",
          "ISOLATE_ID", "SAMPLE_ID", "GEN Sign", "GEN", "STATE")


def rebuild(source, destination, trend=False, panel_change=False):
    digest = hashlib.sha256()
    with source.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != SOURCE_SHA256:
        raise ValueError("This file is not the documented FDA snapshot; check its SHA-256.")
    counts, flow = Counter(), Counter()
    seen_isolates, seen_samples = set(), set()
    book = load_workbook(source, read_only=True, data_only=True)
    try:
        rows = book["Retail_Meats"].values
        headers = next(rows)
        fields = tuple(key.replace("GEN Sign", "STR Sign") if key == "GEN Sign" else
                       "STR" if key == "GEN" else key for key in FIELDS) if panel_change else FIELDS
        idx = {key: headers.index(field) for key, field in zip(FIELDS, fields)}
        for row in rows:
            year = int(row[idx["YEAR"]])
            if year not in ((2010, 2014) if panel_change else range(2010, 2015) if trend else (2014,)):
                continue
            flow["all years in window"] += 1
            meat = row[idx["MEAT_TYPE"]]
            if row[idx["GENUS_NAME"]] != "Escherichia" or meat not in ("GB", "PC"):
                continue
            flow["eligible product and genus"] += 1
            if row[idx["GROWTH"]] == "NO":
                flow["no isolate"] += 1
                continue
            plate = row[idx["PLATE"]]
            allowed = ("CMV1AGNF", "CMV2AGNF", "CMV3AGNF") if trend or panel_change else ("CMV3AGNF",)
            if (row[idx["GROWTH"]], row[idx["SPECIES"]]) != ("YES", "coli") or plate not in allowed:
                raise ValueError("Unexpected growth, species or panel in the pinned cohort.")
            isolate, sample = row[idx["ISOLATE_ID"]], row[idx["SAMPLE_ID"]]
            if not isolate or not sample or isolate in seen_isolates or sample in seen_samples:
                raise ValueError("Missing or repeated sample/isolate ID in the analysis cohort.")
            seen_isolates.add(isolate)
            seen_samples.add(sample)
            sign, concentration = row[idx["GEN Sign"]], row[idx["GEN"]]
            grid = ((32,64) if year == 2010 else (2,4,8,16,32,64)) if panel_change else PANEL
            if sign not in ("<=", "=", ">") or concentration not in grid:
                raise ValueError("Unexpected MIC operator or concentration.")
            state = row[idx["STATE"]]
            if state not in ("GA", "MD", "OR", "TN"):
                raise ValueError("Unexpected sampling jurisdiction in the pinned cohort.")
            key = (year, meat, state, plate, concentration, sign) if trend or panel_change else (meat, concentration, sign)
            counts[key] += 1
            flow["included"] += 1
    finally:
        book.close()
    expected = {"eligible product and genus": 4760, "no isolate": 2670, "included": 2090} if trend else {
        "all years in window": 16340, "eligible product and genus": 960, "no isolate": 550, "included": 410}
    if panel_change:
        expected = {"included": 862}
    if any(flow[key] != count for key, count in expected.items()):
        raise ValueError(f"Unexpected sampling flow: {flow}")
    with destination.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        if trend or panel_change:
            writer.writerow(("year", "product_code", "state", "plate", "MIC_mg_L", "operator", "n"))
            for key, n in sorted(counts.items()):
                writer.writerow((*key, n))
            return
        writer.writerow(("year", "species", "antibiotic", "plate", "product_code", "operator", "MIC_mg_L", "n"))
        for (meat, concentration, sign), n in sorted(counts.items()):
            writer.writerow((2014, "Escherichia coli", "gentamicin", "CMV3AGNF", meat, sign, concentration, n))
    print(dict(flow))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--trend", action="store_true", help="Export the 2010-2014 retrospective cohort.")
    parser.add_argument("--panel-change", action="store_true", help="Export 2010 and 2014 streptomycin results")
    args = parser.parse_args()
    if args.trend and args.panel_change:
        parser.error("Choose one cohort per output")
    rebuild(args.workbook, args.output_csv, args.trend, args.panel_change)
