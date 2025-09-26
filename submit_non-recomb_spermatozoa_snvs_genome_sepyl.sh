# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=24:00:00
#$ -l h_vmem=24G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh

module load R/4.3
#needs to be whole genome vcf as signatures are noramlised to the trinucleotide frequency of the whole genome
vcf=/exports/igmm/eddie/semple-lab/stimmins/recombination/seg/snv_analysis/nonrecomb_snvs_vk21_fps_chr1.vcf
tissue_name="spermatogonia_non_recomb"
var="SNVs"
peaks_fps_background_all=/exports/igmm/eddie/semple-lab/stimmins/lana_processing/spermatogonia/smt_explicit_workflow/new_blacklist/nbl/vk21_fps_clusters_4/all_vk21_fps_new_bl.sorted.bed
module load anaconda
conda activate bedops
bedextract chr1 $peaks_fps_background_all > /exports/igmm/eddie/semple-lab/stimmins/lana_processing/spermatogonia/smt_explicit_workflow/new_blacklist/nbl/vk21_fps_clusters_4/all_vk21_fps_new_bl.sorted.bed.chr1
peaks_fps_background=/exports/igmm/eddie/semple-lab/stimmins/lana_processing/spermatogonia/smt_explicit_workflow/new_blacklist/nbl/vk21_fps_clusters_4/all_vk21_fps_new_bl.sorted.bed.chr1
Rscript generic_genome_sepyl_fit.R $vcf $tissue_name  $peaks_fps_background
