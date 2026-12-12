# Functional profiling (NEW, not in the original analysis): MetaPhlAn 4.1 + HUMAnN 3.9 on the same
# host-removed reads, then UniRef90 -> KEGG Orthology, KEGG pathways and modules, and MetaCyc pathways,
# joined to the farm metadata so they can be compared against covariates later. Descriptive tables only.

FN = config["function"]
HDB = FN["db_dir"]
MPA_INDEX = FN["metaphlan_index"]


rule download_metaphlan_db:
    output:
        f"{HDB}/metaphlan/{MPA_INDEX}.ok",
    params:
        d=f"{HDB}/metaphlan",
        idx=MPA_INDEX,
    threads: 4
    resources:
        mem_mb=16000,
        runtime=600,
    log:
        f"{R}/logs/function/download_metaphlan_db.log",
    conda:
        "../envs/humann.yaml"
    shell:
        """
        (metaphlan --install --index {params.idx} --bowtie2db {params.d} --nproc {threads}
         ls {params.d}/{params.idx}*.bt2l && date -u +%FT%TZ > {output}) > {log} 2>&1
        """


rule download_humann_dbs:
    """ChocoPhlAn (full), UniRef90 DIAMOND and the utility mapping files (UniRef90 -> KO, KO names)."""
    output:
        f"{HDB}/humann/humann_dbs.ok",
    params:
        d=f"{HDB}/humann",
    resources:
        mem_mb=8000,
        runtime=720,
    log:
        f"{R}/logs/function/download_humann_dbs.log",
    conda:
        "../envs/humann.yaml"
    shell:
        """
        (humann_databases --download chocophlan full {params.d} --update-config no
         humann_databases --download uniref uniref90_diamond {params.d} --update-config no
         humann_databases --download utility_mapping full {params.d} --update-config no
         ls {params.d}/utility_mapping/map_ko_uniref90.txt.gz {params.d}/utility_mapping/map_ko_name.txt.gz
         date -u +%FT%TZ > {output}) > {log} 2>&1
        """


rule download_kegg_links:
    """KEGG REST link tables (KO -> pathway, KO -> module) and names, dated. KEGG REST is free for academic use."""
    output:
        pathway=f"{R}/30_function/kegg/link_pathway_ko.tsv",
        module=f"{R}/30_function/kegg/link_module_ko.tsv",
        pnames=f"{R}/30_function/kegg/list_pathway.tsv",
        mnames=f"{R}/30_function/kegg/list_module.tsv",
        stamp=f"{R}/30_function/kegg/downloaded_at.txt",
    log:
        f"{R}/logs/function/download_kegg_links.log",
    shell:
        """
        (curl -fsS https://rest.kegg.jp/link/pathway/ko -o {output.pathway}
         curl -fsS https://rest.kegg.jp/link/module/ko -o {output.module}
         curl -fsS https://rest.kegg.jp/list/pathway -o {output.pnames}
         curl -fsS https://rest.kegg.jp/list/module -o {output.mnames}
         curl -fsS https://rest.kegg.jp/info/kegg > {output.stamp}
         date -u +%FT%TZ >> {output.stamp}) > {log} 2>&1
        """


rule metaphlan:
    input:
        r1=f"{R}/02_host/{{sample}}.non.host.R1.fastq.gz",
        r2=f"{R}/02_host/{{sample}}.non.host.R2.fastq.gz",
        db=rules.download_metaphlan_db.output,
    output:
        profile=f"{R}/30_function/metaphlan/{{sample}}_profile.tsv",
        bt2=temp(f"{R}/30_function/metaphlan/{{sample}}.bowtie2.bz2"),
    params:
        d=f"{HDB}/metaphlan",
        idx=MPA_INDEX,
    threads: 16
    resources:
        mem_mb=32000,
        runtime=720,
    log:
        f"{R}/logs/function/metaphlan/{{sample}}.log",
    conda:
        "../envs/humann.yaml"
    shell:
        """
        metaphlan {input.r1},{input.r2} --input_type fastq --bowtie2db {params.d} --index {params.idx} \
          --offline --nproc {threads} --bowtie2out {output.bt2} --sample_id {wildcards.sample} \
          -o {output.profile} > {log} 2>&1
        """


rule humann:
    """Paired reads are concatenated, as HUMAnN recommends; the MetaPhlAn profile above is reused."""
    input:
        r1=f"{R}/02_host/{{sample}}.non.host.R1.fastq.gz",
        r2=f"{R}/02_host/{{sample}}.non.host.R2.fastq.gz",
        profile=rules.metaphlan.output.profile,
        db=rules.download_humann_dbs.output,
    output:
        gf=f"{R}/30_function/humann/{{sample}}/{{sample}}_genefamilies.tsv",
        pa=f"{R}/30_function/humann/{{sample}}/{{sample}}_pathabundance.tsv",
        pc=f"{R}/30_function/humann/{{sample}}/{{sample}}_pathcoverage.tsv",
    params:
        d=f"{HDB}/humann",
        out=lambda w: f"{R}/30_function/humann/{w.sample}",
        cat=lambda w: f"{R}/30_function/humann/{w.sample}/{w.sample}.fastq.gz",
    threads: 32
    resources:
        mem_mb=96000,
        runtime=2880,
    log:
        f"{R}/logs/function/humann/{{sample}}.log",
    conda:
        "../envs/humann.yaml"
    shell:
        """
        (mkdir -p {params.out}
         cat {input.r1} {input.r2} > {params.cat}
         humann --input {params.cat} --output {params.out} --output-basename {wildcards.sample} \
           --threads {threads} --taxonomic-profile {input.profile} \
           --nucleotide-database {params.d}/chocophlan --protein-database {params.d}/uniref \
           --remove-temp-output --o-log {params.out}/{wildcards.sample}.humann.log
         rm -f {params.cat}) > {log} 2>&1
        """


rule humann_join:
    """Join samples, normalise to copies per million, regroup UniRef90 to KO, split stratified rows."""
    input:
        gf=expand(f"{R}/30_function/humann/{{sample}}/{{sample}}_genefamilies.tsv", sample=SAMPLES),
        pa=expand(f"{R}/30_function/humann/{{sample}}/{{sample}}_pathabundance.tsv", sample=SAMPLES),
        mp=expand(f"{R}/30_function/metaphlan/{{sample}}_profile.tsv", sample=SAMPLES),
    output:
        gf=f"{R}/30_function/joined/genefamilies_cpm.tsv",
        ko=f"{R}/30_function/joined/ko_cpm_unstratified.tsv",
        pa=f"{R}/30_function/joined/metacyc_pathabundance_cpm_unstratified.tsv",
        gfu=f"{R}/30_function/joined/genefamilies_cpm_unstratified.tsv",
        mp=f"{R}/30_function/joined/metaphlan_merged.tsv",
    params:
        hd=f"{R}/30_function/humann",
        j=f"{R}/30_function/joined",
        um=f"{HDB}/humann/utility_mapping",
    resources:
        mem_mb=32000,
        runtime=240,
    log:
        f"{R}/logs/function/humann_join.log",
    conda:
        "../envs/humann.yaml"
    shell:
        """
        (cd {params.j}
         humann_join_tables -i {params.hd} -o genefamilies_rpk.tsv --file_name genefamilies --search-subdirectories
         humann_join_tables -i {params.hd} -o pathabundance_rpk.tsv --file_name pathabundance --search-subdirectories
         humann_renorm_table -i genefamilies_rpk.tsv -o genefamilies_cpm.tsv --units cpm --update-snames
         humann_renorm_table -i pathabundance_rpk.tsv -o pathabundance_cpm.tsv --units cpm --update-snames
         humann_regroup_table -i genefamilies_cpm.tsv -c {params.um}/map_ko_uniref90.txt.gz -o ko_cpm_raw.tsv
         humann_rename_table -i ko_cpm_raw.tsv -c {params.um}/map_ko_name.txt.gz -o ko_cpm.tsv
         mkdir -p split
         humann_split_stratified_table -i ko_cpm.tsv -o split
         humann_split_stratified_table -i pathabundance_cpm.tsv -o split
         humann_split_stratified_table -i genefamilies_cpm.tsv -o split
         cp split/ko_cpm_unstratified.tsv {output.ko}
         cp split/pathabundance_cpm_unstratified.tsv {output.pa}
         cp split/genefamilies_cpm_unstratified.tsv {output.gfu}
         merge_metaphlan_tables.py {input.mp} > {output.mp}) > {log} 2>&1
        """


rule function_tables:
    """KO -> KEGG pathway and module sums, MetaCyc pathways, mapping rates, all joined to the farm metadata."""
    input:
        ko=rules.humann_join.output.ko,
        pa=rules.humann_join.output.pa,
        gfu=rules.humann_join.output.gfu,
        kp=rules.download_kegg_links.output.pathway,
        km=rules.download_kegg_links.output.module,
        pn=rules.download_kegg_links.output.pnames,
        mn=rules.download_kegg_links.output.mnames,
        meta=config["existing"]["metadata_xlsx"],
        samples=config["samples"],
    output:
        ko=f"{R}/30_function/tables/kegg_ko_cpm.tsv",
        path=f"{R}/30_function/tables/kegg_pathway_cpm.tsv",
        mod=f"{R}/30_function/tables/kegg_module_cpm.tsv",
        metacyc=f"{R}/30_function/tables/metacyc_pathway_cpm.tsv",
        rates=f"{R}/30_function/tables/mapping_rates.tsv",
        long=f"{R}/30_function/tables/function_long_with_metadata.tsv",
    params:
        out=f"{R}/30_function/tables",
    log:
        f"{R}/logs/function/function_tables.log",
    conda:
        "../envs/r.yaml"
    shell:
        """
        Rscript {RS}/10_function_tables.R {input.ko} {input.pa} {input.gfu} {input.kp} {input.km} \
          {input.pn} {input.mn} {input.meta} {input.samples} {params.out} > {log} 2>&1
        """
