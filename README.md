# Side test: two host-removal rules compared

Not part of the final pipeline.

- **Current rule** (final pipeline): discard a read pair if `bwa mem` reports any match to the cattle genome.
- **Stricter rule**: discard it only if the better mate reaches `min_alignment_score` in `config/config.yaml`.

Every trimmed pair is aligned to cattle, labelled with its best score, and classified once with Kraken2, so both rules are compared on the same reads. Trimming, the cattle genome and the Kraken2 settings are those of the final pipeline.

`results/summary/`:
- `by_library.tsv`: pairs each rule keeps and discards, the share Kraken2 classifies, and how far apart the two kept genus profiles are (Bray-Curtis, 0 = identical)
- `taxonomy_phylum.tsv`, `taxonomy_genus.tsv`, `taxonomy_species.tsv`: each taxon in the reads kept by each rule, discarded by each rule, and in the difference
- `discarded_by_score.tsv`: discarded pairs by alignment score, to judge the cutoff

`results/02_discarded/`: the discarded reads (FASTQ). The score is at the end of each read name (`_AS21`); the stricter rule discards only those at or above the cutoff.

Run from the repository root: `snakemake --profile profiles/roar`. To try another cutoff, change it and rerun; only the summary is redone.
