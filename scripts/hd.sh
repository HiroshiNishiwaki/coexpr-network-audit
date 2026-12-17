#!/bin/bash
source /etc/profile; unset R_HOME R_LIBS R_LIBS_USER R_LIBS_SITE; export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ALLOW_WGCNA_THREADS=1; cd .; exec Rscript "$@"
