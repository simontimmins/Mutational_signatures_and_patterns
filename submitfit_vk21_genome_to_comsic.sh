# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=24:00:00
#$ -l h_vmem=120G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh

module load R/4.3
Rscript fit_vk21_genome_to_comsic.R
