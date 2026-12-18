import hashlib
import json

import pandas as pd

R = config["results_dir"]
SAMPLES_DF = pd.read_csv(config["samples"], sep="\t", dtype=str).set_index("sample")
SAMPLES = SAMPLES_DF.index.tolist()

FP = config["trimming"]["fastp"]
TRIM_SETTINGS = json.dumps({"tool": "fastp", "settings": FP}, sort_keys=True)
TRIM_FP = hashlib.md5(TRIM_SETTINGS.encode()).hexdigest()[:12]   # ties the QC sign-off to these settings

wildcard_constraints:
    sample="K[0-9]+",

localrules: get_amrplusplus, download_host_genome, trimming_fingerprint, qc_gate, reads_per_step
