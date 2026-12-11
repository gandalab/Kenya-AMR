# Kraken2 + Bracken on AMR++ non-host reads, plus the KrakenTools outputs found in taxonomy/.


rule kraken2:
    input:
        r1=f"{R}/02_host/{{sample}}.non.host.R1.fastq.gz",
        r2=f"{R}/02_host/{{sample}}.non.host.R2.fastq.gz",
    output:
        report=f"{R}/04_taxonomy/k2/{{sample}}.non.host.k2report",
        out=temp(f"{R}/04_taxonomy/k2/{{sample}}.non.host.kraken2"),
    params:
        db=config["kraken2"]["db"],
        conf=config["kraken2"]["confidence"],
        mz="--report-minimizer-data" if config["kraken2"]["report_minimizer_data"] else "",
        mhg=config["kraken2"].get("minimum_hit_groups", 2),
    threads: 16
    resources:
        mem_mb=96000,
        runtime=240,
    log:
        f"{R}/logs/kraken2/{{sample}}.log",
    conda:
        "../envs/kraken.yaml"
    shell:
        """
        kraken2 --db {params.db} --threads {threads} --paired --gzip-compressed \
          --confidence {params.conf} --minimum-hit-groups {params.mhg} {params.mz} \
          --report {output.report} --output {output.out} {input.r1} {input.r2} > {log} 2>&1
        """


rule bracken:
    input:
        f"{R}/04_taxonomy/k2/{{sample}}.non.host.k2report",
    output:
        bracken=f"{R}/04_taxonomy/bracken/{{sample}}.non.host.bracken",
        breport=f"{R}/04_taxonomy/breports/{{sample}}.non.host.breport",
    params:
        db=config["kraken2"]["db"],
        rl=config["bracken"]["read_length"],
        lvl=config["bracken"]["level"],
        th=config["bracken"]["threshold"],
    log:
        f"{R}/logs/bracken/{{sample}}.log",
    conda:
        "../envs/kraken.yaml"
    shell:
        """
        bracken -d {params.db} -i {input} -o {output.bracken} -w {output.breport} \
          -r {params.rl} -l {params.lvl} -t {params.th} > {log} 2>&1
        """


rule kraken_biom:
    input:
        expand(f"{R}/04_taxonomy/breports/{{sample}}.non.host.breport", sample=SAMPLES),
    output:
        f"{R}/04_taxonomy/bracken.biom",
    log:
        f"{R}/logs/kraken_biom.log",
    conda:
        "../envs/kraken.yaml"
    shell:
        "kraken-biom {input} --fmt json -o {output} > {log} 2>&1"


rule krakentools_alpha:
    """Shannon, Simpson, inverse Simpson, Berger-Parker and Fisher per sample (taxonomy/alphadiversity/)."""
    input:
        f"{R}/04_taxonomy/bracken/{{sample}}.non.host.bracken",
    output:
        f"{R}/04_taxonomy/alphadiversity/{{sample}}.non.host_{{index}}.txt",
    wildcard_constraints:
        index="Sh|Si|ISi|BP|F",
    conda:
        "../envs/kraken.yaml"
    shell:
        "alpha_diversity.py -f {input} -a {wildcards.index} > {output}"
