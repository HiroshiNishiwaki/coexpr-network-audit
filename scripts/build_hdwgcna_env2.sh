#!/bin/bash
# Build the conda environment for card 1: Seurat as the substrate, hdWGCNA for the audit.
source /etc/profile
module load miniconda3/24.1.2-py310
export CONDA_PKGS_DIRS=./scratch/condapkgs
export ENVP=~/envs/hdw2
mkdir -p "$CONDA_PKGS_DIRS"
conda create -y -p "$ENVP" --solver=libmamba -c conda-forge -c bioconda \
  r-base=4.3 r-seurat r-wgcna r-igraph r-matrix r-data.table r-fastcluster \
  r-dynamictreecut r-remotes r-patchwork r-ggplot2 r-hdf5r
echo "=== conda exit $? ==="
"$ENVP/bin/Rscript" -e 'print(sapply(c("Seurat","WGCNA","igraph","hdf5r"),function(p) requireNamespace(p,quietly=TRUE)))'
"$ENVP/bin/Rscript" -e 'options(repos=c(CRAN="https://cloud.r-project.org")); remotes::install_github("smorabit/hdWGCNA", ref="dev", upgrade="never")'
"$ENVP/bin/Rscript" -e 'cat("hdWGCNA installed:",as.character(requireNamespace("hdWGCNA",quietly=TRUE)),"\n")'
