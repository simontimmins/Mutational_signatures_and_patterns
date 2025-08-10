library(vrnmf, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
ref_genome<-"BSgenome.Hsapiens.UCSC.hg38"
library('quadprog', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('lpSolveAPI', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(tidyverse, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(ref_genome, character.only = TRUE, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('spacemut',lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('Biostrings', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('rtracklayer', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library("BSgenome.Hsapiens.UCSC.hg38", lib = "/exports/igmm/eddie/semple-lab/stimmins/R")


refit_SNV_path<-"vk21_spermat_snvs_singletons_genome.vcf"
vk21_genome_snvs<-read_vcfs_as_granges(refit_SNV_path, "vk21_genome_SNV", ref_genome)

#mut_mat_vk21 <- mut_matrix(vcf_list = vk21_genome_snvs, ref_genome = ref_genome)
#write.csv(mut_mat_vk21, "mut_mat_vk21_nonnorm_genome.csv" )
type_occurrences <- mut_type_occurrences(vk21_genome_snvs, ref_genome)
png('vk21_whole_genome_type_occurences.png')
p1 <- plot_spectrum(type_occurrences)
dev.off()
#do again but with mutational matrix normalised to trinucleotide context

