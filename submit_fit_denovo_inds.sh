# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=24:00:00
#$ -l h_vmem=24G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh

module load R/4.3
#needs to be whole genome vcf as signatures are noramlised to the trinucleotide frequency of the whole genome
vcf=/exports/igmm/eddie/semple-lab/stimmins/mutational_patterns/2c_genome_indels_singletons.vcf
tissue_name="2c"
denovo_indel_sigs=/exports/igmm/eddie/semple-lab/stimmins/mutational_patterns/denovo_matrix.tsv

Rscript /exports/igmm/eddie/semple-lab/stimmins/mutational_patterns/generic_fit_de_novo_indel_sigs.R $vcf $tissue_name  $denovo_indel_sigs
