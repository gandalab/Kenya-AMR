"""Counts and gene groups at each depth, with what proportional scaling would predict."""
import csv

pairs = dict(line.split() for line in open(snakemake.input.pairs[0]))
pairs = {k: int(v) for k, v in pairs.items()}


def column_totals(path):
    rows = list(csv.reader(open(path)))
    head = rows[0]
    out = {}
    for i, name in enumerate(head[1:], start=1):
        tag = name.split("_")[0].split(".")[0]
        vals = [float(r[i] or 0) for r in rows[1:]]
        out[tag] = (sum(vals), sum(1 for v in vals if v > 0))
    return out


snp = column_totals(snakemake.input.snp)
allm = column_totals(snakemake.input.all)

full = max(pairs, key=lambda k: pairs[k])
base_counts, _ = snp[full]
base_pairs = pairs[full]

with open(snakemake.output[0], "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["tag", "pairs", "frac_of_full", "snp_counts", "snp_gene_groups",
                "all_counts", "all_gene_groups", "counts_if_proportional",
                "observed_over_proportional", "counts_per_million_pairs"])
    for tag in sorted(pairs, key=lambda k: pairs[k]):
        n = pairs[tag]
        c, g = snp[tag]
        ac, ag = allm[tag]
        prop = base_counts * n / base_pairs
        w.writerow([tag, n, round(n / base_pairs, 4), int(c), g, int(ac), ag,
                    int(prop), round(c / prop, 4) if prop else 0,
                    round(1e6 * c / n, 2)])
