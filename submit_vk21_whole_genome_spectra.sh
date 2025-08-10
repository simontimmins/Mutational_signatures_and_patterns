# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=30:00:00
#$ -l h_vmem=90G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh

module load R/4.3
Rscript vk21_genome_snvs_spectra.R
