"""Per library: counts at the subsampled depth, next to the full-depth and old-rule counts."""
import csv


def one(x):
    """A rule's whole output arrives as a Namedlist, a plain path as a str."""
    return x if isinstance(x, str) else x[0]


pairs = {r["tag"]: r for r in csv.DictReader(open(one(snakemake.input.pairs)), delimiter="\t")}
depths = {r["sample"]: r for r in csv.DictReader(open(one(snakemake.input.depths)), delimiter="\t")}


def column_totals(path):
    rows = list(csv.reader(open(path)))
    out = {}
    for i, name in enumerate(rows[0][1:], start=1):
        tag = name.split("_")[0].split(".")[0]
        vals = [float(r[i] or 0) for r in rows[1:]]
        out[tag] = (sum(vals), sum(1 for v in vals if v > 0))
    return out


snp = column_totals(one(snakemake.input.snp))
allm = column_totals(one(snakemake.input.all))

missing = [t for t in pairs if t not in snp]
if missing:
    raise SystemExit(f"no column in the SNP matrix for: {', '.join(sorted(missing))}")

with open(one(snakemake.output), "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["sample", "role", "arm", "pairs", "snp_counts", "snp_gene_groups",
                "all_counts", "counts_per_million", "new_rule_pairs", "old_rule_pairs",
                "full_depth_counts", "old_rule_counts", "obs_over_old", "obs_over_proportional"])
    for tag, p in sorted(pairs.items(), key=lambda kv: (kv[1]["arm"], kv[1]["sample"])):
        n = int(p["actual_pairs"])
        c, g = snp[tag]
        ac, _ = allm[tag]
        d = depths[p["sample"]]
        full_c, old_c = int(d["new_rule_counts"]), int(d["old_rule_counts"])
        prop = full_c * n / int(d["new_pairs"])
        w.writerow([p["sample"], d["role"], p["arm"], n, int(c), g, int(ac),
                    round(1e6 * c / n, 2) if n else 0, d["new_pairs"], d["old_pairs"],
                    full_c, old_c,
                    round(c / old_c, 3) if old_c else "",
                    round(c / prop, 3) if prop else ""])
