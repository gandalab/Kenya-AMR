# Record the software that actually ran.


rule session_info:
    output:
        f"{R}/99_report/session_info.txt",
    log:
        f"{R}/logs/session_info.log",
    conda:
        "../envs/r.yaml"
    shell:
        "Rscript {RS}/99_session_info.R {output} > {log} 2>&1"
