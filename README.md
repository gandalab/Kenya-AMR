# Kenya dairy resistome: lab notebook

The step-by-step record of the final analysis and the side analyses behind each decision.

- **Notebook:** [`KenyaAMR_Analysis_Notebook.ipynb`](KenyaAMR_Analysis_Notebook.ipynb). Outputs are saved in it, so it opens fully rendered on GitHub or in Colab without running anything.
- **Open in Colab:** https://colab.research.google.com/github/gandalab/Kenya-AMR/blob/lab-notebook/KenyaAMR_Analysis_Notebook.ipynb
- **Code it documents:** branches `final-pipeline` (the paper's steps), `host-removal-test` and `snakemake-replication` (side analyses).

## Files
| Path | What |
|---|---|
| `KenyaAMR_Analysis_Notebook.ipynb` | The notebook |
| `build_notebook.py` | Rebuilds it from the three code branches, so code cells always match a commit |
| `trimming_comparison_per_sample.tsv` | Raw vs Trimmomatic vs fastp, per library (from `compare_trimming.py`, Roar, 2026-12-17) |
| `multiqc/` | The three MultiQC reports the QC figures are redrawn from |
| `figures/` | Figures saved by the notebook |

## Updating
Every change is one commit on this branch with a message saying what changed. To rebuild:
```bash
python build_notebook.py <final-pipeline checkout> <snakemake-replication checkout>/workflow <host-removal-test checkout> . KenyaAMR_Analysis_Notebook.ipynb
```
