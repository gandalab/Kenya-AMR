#!/usr/bin/env python3
"""Fetch an SRA run table for a BioProject, or look up one sample's run in it.

Usage:
  fetch_sra_runinfo.py <BioProject> <out.csv>          write the run table and print which samples it holds
  fetch_sra_runinfo.py --lookup <runinfo.csv> <sample>  print the run accession for that sample
  fetch_sra_runinfo.py --spots <runinfo.csv> <run>      print the expected number of read pairs
Samples are matched on LibraryName, then SampleName (the submission used K1..K30 for both).
Standard library only, so it runs in any Python 3.
"""
import csv
import io
import sys
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode()
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(2 ** (i + 1))


def fetch(bioproject, out):
    q = urllib.parse.urlencode({"db": "sra", "term": bioproject, "usehistory": "y", "retmode": "json"})
    import json
    res = json.loads(get(EUTILS + "esearch.fcgi?" + q))["esearchresult"]
    if int(res["count"]) == 0:
        sys.exit(f"{bioproject} has no public SRA runs yet. Wait for release, or use start_from: fastq.")
    q = urllib.parse.urlencode({"db": "sra", "query_key": res["querykey"], "WebEnv": res["webenv"],
                                "rettype": "runinfo", "retmode": "text"})
    text = get(EUTILS + "efetch.fcgi?" + q)
    rows = [r for r in csv.DictReader(io.StringIO(text)) if r.get("Run") and r["Run"] != "Run"]
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} runs in {bioproject}")
    for r in rows:
        print(r["Run"], r.get("LibraryName"), r.get("SampleName"), r.get("spots"), r.get("avgLength"),
              r.get("LibraryLayout"), sep="\t")


def lookup(runinfo, sample):
    with open(runinfo) as f:
        rows = list(csv.DictReader(f))
    for key in ("LibraryName", "SampleName"):
        hits = [r["Run"] for r in rows if r.get(key, "").strip() == sample]
        if len(hits) == 1:
            print(hits[0])
            return
        if len(hits) > 1:
            sys.exit(f"{sample}: several runs match on {key}: {hits}. Set sra_run in config/samples.tsv.")
    sys.exit(f"{sample}: no run in {runinfo}. Set sra_run in config/samples.tsv or drop the sample.")


def spots(runinfo, run):
    with open(runinfo) as f:
        for r in csv.DictReader(f):
            if r["Run"] == run:
                print(r["spots"])
                return
    sys.exit(f"{run} not in {runinfo}")


if __name__ == "__main__":
    if sys.argv[1] == "--spots":
        spots(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "--lookup":
        lookup(sys.argv[2], sys.argv[3])
    else:
        fetch(sys.argv[1], sys.argv[2])
