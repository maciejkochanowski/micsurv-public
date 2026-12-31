"""Reproduce the two-site laboratory MIC projection from pinned phenotypic tables."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
from urllib.request import urlopen

REVISION = "ad3029b0aa8bd62ed9944b2fb65f355cd7ab53ac"
BASE = "https://raw.githubusercontent.com/fowler-lab/bashthebug-consensus-dataset/" + REVISION + "/tables/"
FILES = {"PHENOTYPES": "5fbeec28936c930fb3731565aa86323641b408b4456a8ea1ab8a217c10d02d31",
         "PLATE_LAYOUT": "b207bb6f12fe356f1b7c81a2f63a696f22eb5493754364606f1083b6913f78fc"}

def extract(cache, dest):
    cache.mkdir(parents=True, exist_ok=True)
    dest.mkdir(parents=True, exist_ok=True)
    def read(name):
        p = cache / (name + ".csv.gz")
        if not p.exists():
            with urlopen(BASE + p.name, timeout=60) as f:
                p.write_bytes(f.read())
        if hashlib.sha256(p.read_bytes()).hexdigest() != FILES[name]:
            raise ValueError("Unexpected snapshot for " + name)
        with gzip.open(p, "rt", newline="") as f:
            return [r for r in csv.DictReader(f) if r["PLATEDESIGN"]=="UKMYC5" and r["DRUG"]=="AMI"]
    def write(name, fields, rows):
        with (dest/name).open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    rows = [r for r in read("PHENOTYPES") if r["LABORATORY"] in ("A","B") and
            r["READINGDAY"]=="14" and r["READNO"]=="1"]
    if len(rows)!=131 or len({r["PLATE"] for r in rows})!=131:
        raise ValueError("Incomplete laboratory projection")
    write("readings.csv",["PLATE","READINGDAY","DRUG","STRAIN","VZ","PLATEDESIGN","SITEID",
                           "REPLICATE","READNO","EQA_STRAIN","LABORATORY"],rows)
    write("dilutions.csv",["PLATEDESIGN","DRUG","DILUTION","CONC"],read("PLATE_LAYOUT"))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("destination", type=Path)
    a=p.parse_args()
    extract(a.cache,a.destination)
