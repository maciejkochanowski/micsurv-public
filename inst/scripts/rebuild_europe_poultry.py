"""Rebuild the non-clinical poultry tetracycline frequency table from Zenodo 4581137."""
import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path
from openpyxl import load_workbook

SHA256 = "f5335075915cde4d0ddde73ff95637c3ee9fa2277d454d574c4182ae7d1d2a57"
GRID = (2, 4, 8, 16, 32, 64)

def extract(workbook, destination):
    if hashlib.sha256(workbook.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Unexpected source workbook. Verify the archive and dictionary.")
    book = load_workbook(workbook, read_only=True, data_only=True)
    records = iter(book["default"].values)
    expected = ("Value", "Drug", "Year", "Animal type", "Data type", "Country", "Method")
    if next(records) != expected:
        raise ValueError("Unexpected workbook header")
    counts = Counter()
    for raw, drug, year, host, source, country, method in records:
        if (method != "MIC" or drug != "tetracycline" or str(source).lower() != "non-clinical"
            or country not in ("Germany", "France") or host not in ("Broiler", "Turkey")):
            continue
        year = int(float(year))
        if year not in (2014, 2016) or raw not in (1, *GRID, 128):
            raise ValueError("Unexpected year or MIC encoding in the selected cohort")
        # Conservatively harmonize the numeric export to the six regulatory wells.
        reading = "<=2" if raw <= 2 else ">64" if raw > 64 else str(int(raw))
        counts[(year, host, country, raw, reading)] += 1
    book.close()
    if sum(counts.values()) != 1615 or len({k[:3] for k in counts}) != 8:
        raise ValueError("Cohort does not reconcile with the eight published surveillance counts")
    with destination.open("w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(("year", "host", "country", "source_value", "reading", "n"))
        for key in sorted(counts): w.writerow((*key, counts[key]))

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook",type=Path)
    p.add_argument("destination",type=Path)
    a=p.parse_args()
    extract(a.workbook,a.destination)
