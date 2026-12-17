#!/bin/bash
set -x
source /etc/profile
module load miniconda3/24.1.2-py310
export CONDA_PKGS_DIRS=./scratch/condapkgs
export ENVP=~/envs/hdwgcna
mkdir -p $CONDA_PKGS_DIRS ~/envs
conda create -y -p $ENVP -c conda-forge -c bioconda \
  r-base=4.3 r-seurat r-wgcna r-igraph r-matrix r-data.table r-fastcluster \
  r-dynamictreecut r-remotes r-devtools r-harmony r-ggplot2 r-patchwork \
  bioconductor-biocgenerics bioconductor-genomeinfodb bioconductor-ucell \
  r-hdf5r r-rcpparmadillo
echo "=== conda create exit $? ==="
$ENVP/bin/Rscript -e 'print(sapply(c("Seurat","WGCNA","igraph"),function(p) requireNamespace(p,quietly=TRUE)))'
$ENVP/bin/Rscript -e 'options(repos=c(CRAN="https://cloud.r-project.org")); remotes::install_github("smorabit/hdWGCNA", ref="dev", upgrade="never")'
$ENVP/bin/Rscript -e 'print(requireNamespace("hdWGCNA",quietly=TRUE)); print(packageVersion("hdWGCNA"))'
