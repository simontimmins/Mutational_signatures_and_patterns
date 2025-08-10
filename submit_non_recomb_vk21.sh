# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=24:00:00
#$ -l h_vmem=64G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh
module load R/4.3

Rscript fit_non_reomcb_chr1_to_comsic.R
