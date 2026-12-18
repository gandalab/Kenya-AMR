# Taxonomy: Kraken2, then Bracken species abundances, on the host-removed reads.


rule kraken2:
    input:
        r1=rules.remove_host.output.r1,
        r2=rules.remove_host.output.r2,
    output:
        f"{R}/04_taxonomy/kraken2/{{sample}}.k2report",
    params:
        db=config["kraken2"]["db"],
        conf=config["kraken2"]["confidence"],
        mhg=config["kraken2"]["minimum_hit_groups"],
    threads: 16
    resources:
        mem_mb=100000,   # the 64 GB database is loaded whole
        runtime=240,
    log:
        f"{R}/logs/kraken2/{{sample}}.log",
    conda:
        "../envs/kraken.yaml"
    shell:
        """
        kraken2 --db {params.db} --threads {threads} --paired --gzip-compressed \
          --confidence {params.conf} --minimum-hit-groups {params.mhg} --report-minimizer-data \
          --report {output} --output - {input.r1} {input.r2} > {log} 2>&1
        """


rule bracken:
    input:
        rules.kraken2.output,
    output:
        bracken=f"{R}/04_taxonomy/bracken/{{sample}}.bracken",
        breport=f"{R}/04_taxonomy/breports/{{sample}}.breport",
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
        expand(f"{R}/04_taxonomy/breports/{{sample}}.breport", sample=SAMPLES),
    output:
        f"{R}/04_taxonomy/bracken.biom",
    log:
        f"{R}/logs/kraken_biom.log",
    conda:
        "../envs/kraken.yaml"
    shell:
        "kraken-biom {input} --fmt json -o {output} > {log} 2>&1"
