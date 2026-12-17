#!/bin/bash
# Step 4: add hdWGCNA's dependencies as conda binaries (they fail to build from source
# because of missing system libraries), then install hdWGCNA itself. Download first, install offline.
unset R_HOME R_LIBS R_LIBS_USER R_LIBS_SITE R_INCLUDE_DIR R_SHARE_DIR R_DOC_DIR
source /etc/profile
module purge 2>/dev/null
module load miniconda3/24.1.2-py310
unset R_HOME R_LIBS R_LIBS_USER R_LIBS_SITE R_INCLUDE_DIR R_SHARE_DIR R_DOC_DIR
S=./scratch
export CONDA_PKGS_DIRS=$S/condapkgs
export ENVP=$S/envs/hdw4
DEPS=(r-harmony r-ggraph r-tidygraph r-graphlayouts r-tweenr r-ggforce r-proxy
      r-systemfonts r-textshaping r-rjson r-rhpcblasctl r-lobstr r-enrichr
      bioconductor-ucell bioconductor-geneoverlap bioconductor-genomicranges
      bioconductor-summarizedexperiment)

echo "##### STEP 4a : download only #####"; date
conda install -y -p "$ENVP" --solver=libmamba --download-only -c conda-forge -c bioconda "${DEPS[@]}"
echo "download exit $?"; date

echo "##### STEP 4b : install offline #####"; date
conda install -y -p "$ENVP" --solver=libmamba --offline -c conda-forge -c bioconda "${DEPS[@]}"
echo "install exit $?"; date

echo "##### STEP 5 : hdWGCNA #####"
"$ENVP/bin/Rscript" -e 'print(sapply(c("Seurat","WGCNA","igraph","hdf5r","harmony","ggraph","tidygraph","UCell","GeneOverlap","GenomicRanges","SummarizedExperiment","enrichR","proxy"),function(p) requireNamespace(p,quietly=TRUE)))'
"$ENVP/bin/Rscript" -e 'options(repos=c(CRAN="https://cloud.r-project.org")); remotes::install_github("smorabit/hdWGCNA", ref="dev", upgrade="never", build_vignettes=FALSE)'
"$ENVP/bin/Rscript" -e 'cat("hdWGCNA installed:",as.character(requireNamespace("hdWGCNA",quietly=TRUE)),"\n")'
date
