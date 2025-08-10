O# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=8:00:00
#$ -l h_vmem=24G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh


module load anaconda
source activate vcf_lib
module load igmm/apps/BEDTools/2.31.1
module load igmm/apps/bcftools/1.20
peaks=/exports/igmm/eddie/semple-lab/stimmins/lana_processing/spermatogonia/smt_explicit_workflow/new_blacklist/nbl/vk21_spermat_peaks.narrowPeak
peak_name=vk21
indels=/exports/igmm/eddie/semple-lab/stimmins/gnomad_v4/gnomad_v4_chr1_indels.vcf
bcftools filter -i  "INFO/AC = 1 && INFO/AN > 100000" ${indels} > ${indels}.singletons 
bedtools intersect -u -a ${indels}.singletons -b ${peaks} > ${peak_name}_gnomad_v4_chr1_indels.vcf
