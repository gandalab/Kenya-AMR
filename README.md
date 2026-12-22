# Depth test: does the gene-fraction threshold inflate resistome counts with depth?

Side test, not part of the paper pipeline.

The stricter host rule left the farms with 1.36x to 1.76x more read pairs, but their
SNP-confirmed resistome counts rose by more: K6 went from 147,710 to 297,140 counts on
1.51x the depth. Two explanations fit. Either the rescued reads carry resistance genes at
a higher rate, or the 0.8 gene-fraction threshold lets more genes qualify once coverage is
deeper, so counts grow faster than reads.

This takes K6's host-removed reads from the final run and subsamples them to 25%, 50%,
66.1%, 75% and 100% of their depth, then scores every depth with one AMR++ v4 run at gene
fraction 0.8. 66.1% is K6 at exactly the old rule's depth. 100% is a control: it must
reproduce 297,140.

Read `summary/counts_by_depth.tsv`. `observed_over_proportional` is 1.0 if counts track
depth exactly and below 1.0 at the lower depths if the threshold is responsible.

Comparing the 66.1% row with the old rule's 147,710 counts separates the two explanations,
because both are then at the same depth and differ only in which reads were kept.

    sbatch /storage/group/evk5387/default/kenya-amr-depthtest/profiles/roar/submit.sbatch
