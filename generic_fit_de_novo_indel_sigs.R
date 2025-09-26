#generic fit denovo indel sigs
ref_genome <- "BSgenome.Hsapiens.UCSC.hg38.masked"

library(vrnmf, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('quadprog', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('lpSolveAPI', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(tidyverse, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(ref_genome, character.only = TRUE, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")

args = commandArgs(trailingOnly=TRUE)

vcf_hg38_path = args[1]
name = args[2]
overall_name = paste0(name, "_indels_denovo_sigs")
print(overall_name)
#vcf_hg38_path="2c_genome_indels_singletons.vcf"
hg_38_indels<-read_vcfs_as_granges(vcf_hg38_path, "",BSgenome.Hsapiens.UCSC.hg38.masked,  type = "all")
print('vcf read as granges complete')
#vk21_grl <- read_vcfs_as_granges(vcf_vk21_path_chr1, "vk21_chr1",
#  BSgenome.Hsapiens.UCSC.hg19,  type = "all")
indel_grl <- get_indel_context(hg_38_indels, ref_genome)
print('head(indel_grl[[1]])')
head(indel_grl[[1]])

indel_counts <- count_indel_contexts(indel_grl)
print('counting contexts complete:')
print('head(indel_counts)')
head(indel_counts)
rownames(indel_counts)=NULL

#read in de novo generated signatures
signatures_indel_path= args[3]
#"signatures_indel_path = chr1_denovo_ID_sigs_matrix.csv"
denovo_sigs<-read.csv(signatures_indel_path, sep="\t") #this file has mutation types in col1 so need to drop
denovo_sigs<-as.matrix(denovo_sigs[,-1])
colSums(denovo_sigs) #should sum to 1 ideally
fit_res_indels<-fit_to_signatures(indel_counts,denovo_sigs)
contributions<-fit_res_indels$contribution
png_contributions_name = paste0(overall_name, "_contributions.png")
png(png_contributions_name)
plot_contribution(contributions, coord_flip=FALSE, mode='absolute')
dev.off()
csv_contributions_name = paste0(overall_name, "_contributions.csv")
write.csv(fit_res_indels$contributions, file=csv_contributions_name)
#write.csv(fit_res_indels, "indels_cosmic_chr1_fit.csv")

fit_res_indels_strict<-fit_to_signatures_strict(indel_counts,denovo_sigs , 0.004)
head(fit_res_indels_strict)
strict_contriubtion<-fit_res_indels_strict$fit_res$contribution
csv_contributions_name_strict = paste0(overall_name, "_contributions_strict.csv")
write.csv(strict_contriubtion, file = csv_contributions_name_strict)
