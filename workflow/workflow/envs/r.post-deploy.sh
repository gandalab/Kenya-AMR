#!/usr/bin/env bash
set -euo pipefail
Rscript -e 'remotes::install_github("david-barnett/microViz@0.10.7", upgrade = "never", dependencies = FALSE)'
