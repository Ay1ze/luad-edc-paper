#!/usr/bin/env Rscript
# Companion note: R 4.4.3 is available via micromamba env `mr`, but the IEU OpenGWAS
# API requires OPENGWAS_JWT (unavailable here). Primary reproducible analysis is the
# Python IVW/Wald pipeline: 06_mr_eqtl_lung.py (eQTLGen + FinnGen public FTP).
# To use TwoSampleMR when a JWT is available:
#   remotes::install_github("MRCIEU/TwoSampleMR")
#   Sys.setenv(OPENGWAS_JWT="...")
#   # then extract instruments / outcomes via ieugwasr and run mr()
message("See analysis/scripts/06_mr_eqtl_lung.py and analysis/results/mr_summary.json")
