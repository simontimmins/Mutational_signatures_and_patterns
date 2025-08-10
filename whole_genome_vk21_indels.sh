#script to generate SNV singletons that overlap with spermatogonia peaks on each chromsome. Then will concatenate and fit all to COSMIC sigs

# Grid Engine options go here, e.g.:

#$ -cwd
#$ -l h_rt=24:00:00
#$ -l h_vmem=48G
#$ -l rl9=true
#$ -m ae
#$ -t 1-25
source /etc/profile.d/modules.sh
module load igmm/apps/BEDTools/2.31.1
module load igmm/apps/bcftools/1.20

peaks=/exports/igmm/eddie/semple-lab/stimmins/lana_processing/spermatogonia/smt_explicit_workflow/new_blacklist/nbl/vk21_spermat_peaks.narrowPeak
chroms=(zero
chr1
chr2
chr3
chr4
chr5
chr6
chr7
chr8
chr9
chr11
chr10
chr12
chr13
chr14
chr15
chr16
chr17
chr18
chr19
chr20
chr21
chr22
chrX
chrY)
chrom=${chroms[${SGE_TASK_ID}]};
gnomad_dir=/exports/igmm/eddie/BioinformaticsResources/GenomicVariation/gnomAD/GRCh38/gnomAD_v4.1.0_GRCh38/genome
peaks_name=vk21
bcftools view -f 'PASS' ${gnomad_dir}/gnomad.genomes.v4.1.sites.${chrom}.vcf.bgz  -Ou |bcftools view -v indels | bcftools norm -m - -Ou | bcftools filter --IndelGap 2 -Ob | bcftools filter -i  "INFO/AC = 1 && INFO/AN > 100000" | bedtools intersect -u -a - -b $peaks > ${peaks_name}_${chrom}_indels_singletons.vcf
