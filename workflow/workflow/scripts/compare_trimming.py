#!/usr/bin/env python3
"""Compare raw, Trimmomatic and fastp reads from the FastQC zips already made by the pipeline (no new runs).

Usage: python3 compare_trimming.py <results_dir> [out_prefix]
Writes <out_prefix>_per_sample.tsv and <out_prefix>_summary.tsv and prints both.
Per sample and stage (R1 and R2 averaged, pairs from R1):
  pairs, % of raw pairs kept, mean read length, median read length, mean per-read quality,
  max adapter content (% of reads, worst adapter at worst position, as FastQC judges it), % N at worst position.
Summary: mean, median, min and max across the 24 farm samples; controls K9 and K10 listed separately.
Descriptive only.
"""
import statistics as st
import sys
import zipfile
from pathlib import Path

STAGES = {"raw": "raw", "trimmomatic": "trimmed", "fastp": "fastp"}
CONTROLS = {"K9": "negative control", "K10": "Zymo positive control"}


def sections(text):
    out, name = {}, None
    for line in text.splitlines():
        if line.startswith(">>END_MODULE"):
            name = None
        elif line.startswith(">>"):
            name = line[2:].split("\t")[0]
            out[name] = []
        elif name and not line.startswith("#"):
            out[name].append(line.split("\t"))
    return out


def mid(label):
    a = label.split("-")
    return (float(a[0]) + float(a[-1])) / 2


def weighted_median(pairs):
    pairs = sorted(pairs)
    tot = sum(c for _, c in pairs)
    run = 0
    for v, c in pairs:
        run += c
        if run >= tot / 2:
            return v
    return float("nan")


def read_zip(fp):
    with zipfile.ZipFile(fp) as z:
        name = next(n for n in z.namelist() if n.endswith("fastqc_data.txt"))
        s = sections(z.read(name).decode())
    basic = {r[0]: r[1] for r in s["Basic Statistics"]}
    n = int(basic["Total Sequences"])
    ld = [(mid(r[0]), float(r[1])) for r in s.get("Sequence Length Distribution", [])]
    q = [(float(r[0]), float(r[1])) for r in s.get("Per sequence quality scores", [])]
    ad = s.get("Adapter Content", [])
    nc = s.get("Per base N content", [])
    return {
        "reads": n,
        "mean_len": sum(v * c for v, c in ld) / sum(c for _, c in ld) if ld else float("nan"),
        "median_len": weighted_median(ld) if ld else float("nan"),
        "mean_qual": sum(v * c for v, c in q) / sum(c for _, c in q) if q else float("nan"),
        "max_adapter_pct": max((float(x) for r in ad for x in r[1:]), default=0.0),
        "max_N_pct": max((float(r[1]) for r in nc), default=0.0),
    }


def main():
    rd = Path(sys.argv[1])
    prefix = sys.argv[2] if len(sys.argv) > 2 else str(rd / "05_readqc" / "trimming_comparison")
    fq = rd / "05_readqc" / "fastqc"
    samples = sorted({p.name.split("_R")[0] for p in (fq / "raw").glob("*_R1_fastqc.zip")},
                     key=lambda s: int(s.lstrip("K")))
    rows = []
    for s in samples:
        raw_pairs = None
        for stage, d in STAGES.items():
            z1, z2 = fq / d / f"{s}_R1_fastqc.zip", fq / d / f"{s}_R2_fastqc.zip"
            if not (z1.exists() and z2.exists()):
                continue
            a, b = read_zip(z1), read_zip(z2)
            if stage == "raw":
                raw_pairs = a["reads"]
            r = {"sample": s, "group": CONTROLS.get(s, "farm"), "stage": stage, "pairs": a["reads"],
                 "pct_pairs_kept": 100 * a["reads"] / raw_pairs if raw_pairs else float("nan")}
            for k in ("mean_len", "median_len", "mean_qual"):
                r[k] = (a[k] + b[k]) / 2
            for k in ("max_adapter_pct", "max_N_pct"):
                r[k] = max(a[k], b[k])
            rows.append(r)
    cols = ["sample", "group", "stage", "pairs", "pct_pairs_kept", "mean_len", "median_len", "mean_qual",
            "max_adapter_pct", "max_N_pct"]

    def fmt(v):
        if isinstance(v, float):
            return f"{v:.0f}" if v >= 1000 else f"{v:.2f}"
        return str(v)

    per = ["\t".join(cols)] + ["\t".join(fmt(r[c]) for c in cols) for r in rows]
    Path(f"{prefix}_per_sample.tsv").write_text("\n".join(per) + "\n")

    metrics = cols[3:]
    summ = ["\t".join(["stage", "set", "statistic"] + metrics)]
    for stage in STAGES:
        farm = [r for r in rows if r["stage"] == stage and r["group"] == "farm"]
        if not farm:
            continue
        for name, f in (("mean", st.mean), ("median", st.median), ("min", min), ("max", max)):
            summ.append("\t".join([stage, f"farms (n={len(farm)})", name] + [fmt(float(f([r[m] for r in farm]))) for m in metrics]))
        for s in CONTROLS:
            for r in rows:
                if r["stage"] == stage and r["sample"] == s:
                    summ.append("\t".join([stage, f"{s} ({CONTROLS[s]})", "value"] + [fmt(float(r[m])) for m in metrics]))
    Path(f"{prefix}_summary.tsv").write_text("\n".join(summ) + "\n")
    print("\n".join(summ))
    print()
    print("\n".join(per))


if __name__ == "__main__":
    main()
