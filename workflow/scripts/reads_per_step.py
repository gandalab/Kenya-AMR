"""Read pairs left after each step, per library.

Usage: reads_per_step.py <results_dir> <samples.tsv> <SNP-confirmed matrix> <out.tsv>
"""
import csv
import json
import sys

R, samples, matrix, out = sys.argv[1:]

with open(matrix) as f:
    rows = csv.reader(f)
    header = next(rows)
    totals = [0.0] * len(header)
    for row in rows:
        for i, v in enumerate(row[1:], 1):
            totals[i] += float(v or 0)
amr = {h.split("_")[0]: t for h, t in zip(header[1:], totals[1:])}


def classified(path):
    """Read pairs under the root of a Kraken2 report (clade count of taxid 1)."""
    with open(path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if c[-2].strip() == "1":
                return int(c[1])
    return 0


with open(samples) as f, open(out, "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["sample", "role", "raw_pairs", "trimmed_pairs", "pct_kept_by_trimming", "host_removed_pairs",
                "pct_removed_as_host", "kraken2_classified_pairs", "pct_classified", "resistome_counts"])
    for s in csv.DictReader(f, delimiter="\t"):
        k = s["sample"]
        summary = json.load(open(f"{R}/01_trimmed/{k}.fastp.json"))["summary"]
        raw = summary["before_filtering"]["total_reads"] // 2
        trimmed = summary["after_filtering"]["total_reads"] // 2
        if raw != int(s["read_pairs"]):
            sys.exit(f"{k}: {raw} raw pairs, but {s['read_pairs']} in {samples}")
        host = dict(line.rstrip("\n").split("\t") for line in open(f"{R}/03_host_removed/{k}.host_stats.tsv"))
        if int(host["pairs_in"]) != trimmed:
            sys.exit(f"{k}: {trimmed} trimmed pairs, but {host['pairs_in']} went into host removal")
        kept = trimmed - int(host["pairs_removed_as_host"])
        cl = classified(f"{R}/04_taxonomy/kraken2/{k}.k2report")
        w.writerow([k, s["role"], raw, trimmed, round(100 * trimmed / raw, 2), kept,
                    round(100 * (1 - kept / trimmed), 2), cl, round(100 * cl / kept, 2) if kept else 0,
                    round(amr.get(k, 0))])
