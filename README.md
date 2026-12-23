# Kenya dairy resistome: lab notebook

The step-by-step record of the final analysis and the side analyses behind each decision.

- **Notebook:** [`KenyaAMR_Analysis_Notebook.ipynb`](KenyaAMR_Analysis_Notebook.ipynb). Outputs are saved in it, so it opens fully rendered on GitHub or in Colab without running anything.
- **Open in Colab:** https://colab.research.google.com/github/gandalab/Kenya-AMR/blob/lab-notebook/KenyaAMR_Analysis_Notebook.ipynb
- **Code it documents:** branches `final-pipeline` (the paper's steps), `host-removal-test`, `depth-test`, `depth-test-10m` and `snakemake-replication` (side analyses).

## Files
| Path | What |
|---|---|
| `KenyaAMR_Analysis_Notebook.ipynb` | The notebook |
| `build_notebook.py` | Rebuilds it from the code branches, so code cells always match a commit |
| `trimming_comparison_per_sample.tsv` | Raw vs Trimmomatic vs fastp, per library (from `compare_trimming.py`, Roar, 2026-12-17) |
| `data/` | Result tables copied from the Roar runs and work records 11 and 12 (old vs new host rule per library, K10 Bracken and Kraken2 by rule, rescued-read genera, depth test summaries without farm metadata) |
| `multiqc/` | The three MultiQC reports the QC figures are redrawn from |
| `figures/` | Figures saved by the notebook |

## Updating
Every change is one commit on this branch with a message saying what changed. To rebuild:
```bash
python build_notebook.py <final-pipeline checkout> <snakemake-replication checkout>/workflow <host-removal-test checkout> <depth-test checkout> <depth-test-10m checkout> . KenyaAMR_Analysis_Notebook.ipynb
```
