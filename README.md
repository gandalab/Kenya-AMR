# Depth test: does depth, or the reads themselves, explain the higher resistome counts?

Side test, not part of the paper pipeline. Does not touch the final results.

Switching to the stricter host rule gave the farms 1.36x to 1.76x more read pairs but 1.34x
to 2.01x more SNP-confirmed resistome counts: +77% counts on +59% reads. Two explanations fit.
Either the rescued reads carry resistance genes at a higher rate, or the 0.8 gene-fraction
threshold lets more genes qualify once coverage is deeper.

**Arm A, matched.** Every library's stricter-rule reads are subsampled back to the depth the
old rule left it. Depth is then identical to the old run and only the choice of reads differs.
In `summary/counts_by_depth.tsv`, `obs_over_old` near 1.0 means depth explains the rise;
clearly above 1.0 means the rescued reads carry the genes. `obs_over_proportional` below 1.0
means counts fall faster than depth, which is the gene-fraction threshold at work.

**Arm B, common.** Every library is subsampled to 1,900,000 pairs, the depth of the shallowest
farm, to show whether uneven sequencing depth distorts comparisons between farms.

All 24 farms and K9 are included; both arms are scored in one AMR++ v4 run at gene fraction
0.8 so nothing differs but the reads. K10 is left out: 99 million pairs for a control that
answers neither question.

    sbatch /storage/group/evk5387/default/kenya-amr-depthtest/profiles/roar/submit.sbatch
