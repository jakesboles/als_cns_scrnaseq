#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name module_preservation
#SBATCH --array 15
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 16
#SBATCH --mem 300G
#SBATCH --time 72:00:00
#SBATCH --output /projects/b1169/boles/als_cns_scrnaseq/logs/%x_%A_%a.log
#SBATCH --verbose

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript /projects/b1169/boles/als_cns_scrnaseq/r_scripts/module_preservation.R
