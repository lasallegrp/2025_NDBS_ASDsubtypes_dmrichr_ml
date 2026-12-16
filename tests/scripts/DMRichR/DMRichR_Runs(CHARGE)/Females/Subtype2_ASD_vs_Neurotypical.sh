#!/bin/bash
cd /Users/alexi/Documents/github/2025_NDBS_ASDsubtypes_dmrichr_ml/tests/results/DMRichR/females/ASD_neurotypical_comparisons/Subtype2_ASD_vs_Neurotypical
###################
# Run Information #
###################

start=`date +%s`

hostname
echo "Working directory: $(pwd)"

####################
# Load Environment #
####################

export PIXI_HOME=/Users/alexi/.pixi
export PATH="$PIXI_HOME/bin:$PATH"
export PIXI_CACHE_DIR=/tmp/$USER/pixi-cache
mkdir -p "$PIXI_CACHE_DIR"


# Define pixi project path once
PIXI_PROJECT=/Users/alexi/Documents/github/2025_NDBS_ASDsubtypes_dmrichr_ml/reproducibility/pixi

# Test environment
pixi run --manifest-path $PIXI_PROJECT/pixi.toml Rscript -e 'cat("R home: ", R.home(), "\n"); sessionInfo()'

# Define and run Rscript command
call="pixi run --manifest-path $PIXI_PROJECT/pixi.toml Rscript --vanilla \
$PIXI_PROJECT/.pixi/envs/default/lib/R/library/DMRichR/exec/DM.R \
--genome hg38 \
--coverage 2 \
--perGroup '0.75' \
--minCpGs 5 \
--maxPerms 10 \
--maxBlockPerms 0 \
--cutoff '0.03' \
--testCovariate Diagnosis \
--sexCheck FALSE \
--GOfuncR TRUE \
--cores 4 \
--EnsDb FALSE"

echo "$call"
eval $call

########################
# Runtime Information  #
########################

end=`date +%s`
runtime=$(( (end-start)/60 ))
echo "Total runtime (minutes): $runtime"