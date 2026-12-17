#!/bin/bash
# Build in two steps, as asked: download every package first, then install offline.
# The env also moves off NFS (/users) onto scratch, where unpacking thousands of small
# R files is far faster.
unset R_HOME R_LIBS R_LIBS_USER R_LIBS_SITE R_INCLUDE_DIR R_SHARE_DIR R_DOC_DIR
source /etc/profile
module purge 2>/dev/null
module load miniconda3/24.1.2-py310
unset R_HOME R_LIBS R_LIBS_USER R_LIBS_SITE R_INCLUDE_DIR R_SHARE_DIR R_DOC_DIR
S=./scratch
export CONDA_PKGS_DIRS=$S/condapkgs
export ENVP=$S/envs/hdw4
mkdir -p "$CONDA_PKGS_DIRS" "$S/envs"
rm -rf "$ENVP"
SPECS=(r-base=4.3 r-seurat r-wgcna r-igraph r-matrix r-data.table r-fastcluster
       r-dynamictreecut r-remotes r-patchwork r-ggplot2 r-hdf5r)

echo "##### STEP 1 : download only #####"
date
conda create -y -p "$ENVP" --solver=libmamba --download-only -c conda-forge -c bioconda "${SPECS[@]}"
echo "download exit $?"; date
du -sh "$CONDA_PKGS_DIRS"

echo "##### STEP 2 : install offline from the cache #####"
date
conda create -y -p "$ENVP" --solver=libmamba --offline -c conda-forge -c bioconda "${SPECS[@]}"
echo "install exit $?"; date

echo "##### STEP 3 : check #####"
"$ENVP/bin/Rscript" -e 'print(sapply(c("Seurat","WGCNA","igraph","hdf5r","fastcluster","dynamicTreeCut"),function(p) requireNamespace(p,quietly=TRUE)))'
"$ENVP/bin/Rscript" -e 'options(repos=c(CRAN="https://cloud.r-project.org")); remotes::install_github("smorabit/hdWGCNA", ref="dev", upgrade="never")'
"$ENVP/bin/Rscript" -e 'cat("hdWGCNA installed:",as.character(requireNamespace("hdWGCNA",quietly=TRUE)),"\n")'
date
