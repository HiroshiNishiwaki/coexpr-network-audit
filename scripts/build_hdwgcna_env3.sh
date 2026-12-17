#!/bin/bash
# Retry: the previous build died in the post-link script of bioconductor-genomeinfodbdata,
# which inherited R_HOME from the login shell ("ignoring environment value of R_HOME").
# Clear every R-related variable before conda runs.
unset R_HOME R_LIBS R_LIBS_USER R_LIBS_SITE R_INCLUDE_DIR R_SHARE_DIR R_DOC_DIR RSTUDIO_PANDOC
source /etc/profile
module purge 2>/dev/null
module load miniconda3/24.1.2-py310
unset R_HOME R_LIBS R_LIBS_USER R_LIBS_SITE R_INCLUDE_DIR R_SHARE_DIR R_DOC_DIR
export CONDA_PKGS_DIRS=./scratch/condapkgs
export ENVP=~/envs/hdw3
mkdir -p "$CONDA_PKGS_DIRS"
rm -rf "$ENVP"
conda create -y -p "$ENVP" --solver=libmamba -c conda-forge -c bioconda \
  r-base=4.3 r-seurat r-wgcna r-igraph r-matrix r-data.table r-fastcluster \
  r-dynamictreecut r-remotes r-patchwork r-ggplot2 r-hdf5r
echo "=== conda exit $? ==="
"$ENVP/bin/Rscript" -e 'print(sapply(c("Seurat","WGCNA","igraph","hdf5r"),function(p) requireNamespace(p,quietly=TRUE)))'
"$ENVP/bin/Rscript" -e 'options(repos=c(CRAN="https://cloud.r-project.org")); remotes::install_github("smorabit/hdWGCNA", ref="dev", upgrade="never")'
"$ENVP/bin/Rscript" -e 'cat("hdWGCNA installed:",as.character(requireNamespace("hdWGCNA",quietly=TRUE)),"\n")'
