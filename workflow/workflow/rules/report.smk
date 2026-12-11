# Record the software that actually ran.


rule session_info:
    input:
        microviz=MICROVIZ,
    output:
        f"{R}/99_report/session_info.txt",
    log:
        f"{R}/logs/session_info.log",
    conda:
        "../envs/r.yaml"
    shell:
        "Rscript {RS}/99_session_info.R {output} > {log} 2>&1"


rule install_microviz:
    """microViz 0.10.7 (GitHub only) into the R env, on the login node (needs internet). Fails if it does not load."""
    output:
        f"{R}/resources/microviz_0.10.7.ok",
    params:
        commit=config.get("microviz_commit", "746e90101dbe69b674aee04ac39c7f22cc0c9612"),
    log:
        f"{R}/logs/install_microviz.log",
    conda:
        "../envs/r.yaml"
    shell:
        """
        (Rscript -e 'remotes::install_github("david-barnett/microViz", ref = "{params.commit}", upgrade = "never", dependencies = FALSE, force = TRUE)'
         Rscript -e 'library(microViz); v <- as.character(packageVersion("microViz")); cat("microViz", v, "\\n"); stopifnot(v == "0.10.7")'
        ) > {log} 2>&1
        touch {output}
        """
