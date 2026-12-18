"""Compare what two host-removal rules keep and discard, per library. Descriptive only.

Usage: summary.py <results_dir> <samples.tsv> <min score>
Sets (read pairs):
  kept_current        no match to cattle                  discarded_current   any match
  kept_stricter       no match, or score below the cutoff discarded_stricter  score at or above the cutoff
  difference          matched, but below the cutoff: discarded now, kept by the stricter rule
"""
import csv
import sys

R, samples, cut = sys.argv[1], sys.argv[2], int(sys.argv[3])
if cut % 10:
    sys.exit("min_alignment_score must be a multiple of 10 (scores are counted in bins of 10)")
SETS = ["kept_current", "kept_stricter", "discarded_current", "discarded_stricter", "difference"]
RANKS = {"P": "phylum", "G": "genus", "S": "species"}


def sets_for(b):
    if b == "none":
        return ["kept_current", "kept_stricter"]
    if int(b) < cut:
        return ["kept_stricter", "discarded_current", "difference"]
    return ["discarded_current", "discarded_stricter"]


def lineages(path):
    """Kraken2 report -> {taxid: {rank: name}} for phylum, genus and species."""
    out, stack = {}, []
    with open(path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            rank, taxid, name = c[-3], c[-2].strip(), c[-1]
            depth = (len(name) - len(name.lstrip(" "))) // 2
            while stack and stack[-1][0] >= depth:
                stack.pop()
            stack.append((depth, rank, name.strip()))
            out[taxid] = {r: n for _, r, n in stack if r in RANKS}
    return out


def pct(a, b):
    return round(100 * a / b, 3) if b else "NA"


lib, score, tax = [], [], {r: [] for r in RANKS}
for s in csv.DictReader(open(samples), delimiter="\t"):
    k = s["sample"]
    sc = dict(line.rstrip("\n").split("\t") for line in open(f"{R}/02_discarded/{k}.scores.tsv"))
    pairs, matched = int(sc.pop("pairs_in")), int(sc.pop("pairs_with_match"))
    score += [[k, s["role"], b, n, pct(int(n), pairs)] for b, n in sc.items()]

    lin = lineages(f"{R}/03_kraken2/{k}.k2report")
    total, classified = dict.fromkeys(SETS, 0), dict.fromkeys(SETS, 0)
    taxa = {r: {} for r in RANKS}
    for taxid, b, n in csv.reader(open(f"{R}/03_kraken2/{k}.taxid_by_score.tsv"), delimiter="\t"):
        for x in sets_for(b):
            total[x] += int(n)
            if taxid == "0":
                continue
            classified[x] += int(n)
            for r in RANKS:
                name = lin[taxid].get(r, f"(not assigned to a {RANKS[r]})")
                taxa[r].setdefault(name, dict.fromkeys(SETS, 0))[x] += int(n)
    if total["kept_stricter"] + total["discarded_stricter"] != pairs or total["discarded_current"] != matched:
        sys.exit(f"{k}: Kraken2 and host-removal pair counts do not agree")

    # Bray-Curtis distance between the genus profiles of the reads each rule keeps (0 = identical)
    a, b = classified["kept_current"], classified["kept_stricter"]
    bc = round(sum(abs(v["kept_current"] / a - v["kept_stricter"] / b) for v in taxa["G"].values()) / 2, 4) if a and b else "NA"
    lib.append([k, s["role"], pairs] + [v for x in SETS for v in (total[x], pct(total[x], pairs), pct(classified[x], total[x]))] + [bc])
    for r in RANKS:
        for name, v in sorted(taxa[r].items(), key=lambda t: -t[1]["kept_stricter"]):
            tax[r].append([k, s["role"], name] + [v[x] for x in SETS] + [pct(v[x], classified[x]) for x in SETS])


def write(name, header, rows):
    with open(f"{R}/summary/{name}", "w", newline="") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


write("by_library.tsv", ["sample", "role", "trimmed_pairs"]
      + [c for x in SETS for c in (x, f"pct_{x}", f"pct_classified_in_{x}")] + ["genus_bray_curtis_kept_current_vs_stricter"], lib)
write("discarded_by_score.tsv", ["sample", "role", "score_bin_start", "pairs", "pct_of_all_pairs"], score)
for r in RANKS:
    write(f"taxonomy_{RANKS[r]}.tsv", ["sample", "role", "taxon"] + [f"pairs_{x}" for x in SETS]
          + [f"pct_of_classified_{x}" for x in SETS], tax[r])
