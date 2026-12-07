#!/usr/bin/env bash
# mutspecdist (aggregate mutation spectra distance, S. Hart) is GitHub-only; pinned to the commit used for the paper.
set -euo pipefail
Rscript -e 'remotes::install_github("sfhart33/mutspecdist@a30d6fa5d2bc3079218264793aa0d4ecc6896791", upgrade = "never", dependencies = FALSE)'
