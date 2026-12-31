"""Rebuild the tiamulin example from the CC BY 4.0 S2 table of Joerling et al.

  python rebuild_joerling.py OUTPUT_DIR [--source 'S2 Table.docx']

With no local source the script downloads the archived S2 DOCX. Python 3 with
the standard library suffices. The input checksum pins both its contents and
the mapping of columns in the worksheet. See extdata/joerling/README.md.
"""

import argparse
import csv
import hashlib
import io
import urllib.request
import zipfile
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree

SOURCE_URL = "https://ndownloader.figshare.com/files/10204446"
SOURCE_SHA256 = "5b5554bb624cda6ef45033f73a0efb68641028382d14eedd829bf446e58f254a"
HEADER = ("Isolate name", "Year of isolation", "Farm of origin", "Tiamulin MIC (µg/ml)")
PERIODS = ("1990-2004", "2005-2016")
PANEL_ID = "tiamulin_0.016_16"
# Reported dilution labels: Table 1 specifies twofold steps and endpoints;
# S2 gives the authors' rounded labels for the first three dilutions.
PANEL = (0.016, 0.031, 0.063, 0.125, 0.25, 0.5, 1, 2, 4, 8, 16)


def write_csv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def read_rows(raw):
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("S2 DOCX SHA-256 differs from the documented edition")
    with zipfile.ZipFile(io.BytesIO(raw)) as docx:
        xml = ElementTree.fromstring(docx.read("word/document.xml"))
    tables = xml.findall(".//{*}tbl")
    if len(tables) != 1:
        raise ValueError("Expected the single S2 isolate table")
    rows = []
    for row in tables[0].findall("{*}tr"):
        cells = ["".join(n.text or "" for n in cell.iterfind(".//{*}t")).strip()
                 for cell in row.findall("{*}tc")]
        rows.append(cells)
    indices = [rows[0].index(name) for name in HEADER]
    return [[row[i] for i in indices] for row in rows[1:]]


def rebuild(raw, out):
    isolates = []
    counts = Counter()
    seen = set()
    for isolate, year_text, farm, reading in read_rows(raw):
        year = int(year_text)
        if isolate in seen or not isolate or not farm or not 1990 <= year <= 2016:
            raise ValueError("Invalid or duplicate isolate record: " + isolate)
        seen.add(isolate)
        period = PERIODS[int(year >= 2005)]
        isolates.append((isolate, year, farm, period, reading))
        if reading == "ND":
            continue
        token = reading.replace("≤", "<=").replace(",", ".")
        concentration = float(token.removeprefix("<=").removeprefix(">"))
        if concentration not in PANEL:
            raise ValueError("Reading outside the published grid: " + reading)
        counts[farm, period, token] += 1
    if len(isolates) != 116 or sum(counts.values()) != 115:
        raise ValueError("Unexpected number of source or usable observations")
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "isolates.csv", ["isolate", "year", "farm", "period", "raw_mic"], isolates)
    ordered = sorted(counts, key=lambda x: (int(x[0]), x[1], x[2]))
    write_csv(out / "frequencies.csv", ["farm", "period", "mic", "n"],
              [(*key, counts[key]) for key in ordered])
    write_csv(out / "panel.csv", ["panel", "mg_L"], [(PANEL_ID, x) for x in PANEL])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--source", type=Path, help="Local copy of S2 Table.docx")
    args = parser.parse_args()
    if args.source:
        content = args.source.read_bytes()
    else:
        with urllib.request.urlopen(SOURCE_URL, timeout=60) as response:
            content = response.read()
    rebuild(content, args.destination)
