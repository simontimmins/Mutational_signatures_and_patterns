# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=24:00:00
#$ -l h_vmem=24G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh

module load R/4.3
vcf=/exports/igmm/eddie/semple-lab/stimmins/recombination/seg/snv_analysis/nonrecomb_snvs_vk21_fps_chr1.vcf
tissue_name="vk21_spermatogonia_non_recomb"
var="SNVs"
peaks_fps_background=/exports/igmm/eddie/semple-lab/stimmins/lana_processing/spermatogonia/smt_explicit_workflow/new_blacklist/nbl/vk21_fps_clusters_4/all_vk21_fps_new_bl.sorted.bed


Rscript generic_cosmic_fit_SNVs.R $vcf $tissue_name $var $peaks_fps_background
