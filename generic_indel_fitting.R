#geneeric fitting of indel signautres 
args = commandArgs(trailingOnly=TRUE)

ref_genome <- "BSgenome.Hsapiens.UCSC.hg19"

library(vrnmf, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('quadprog', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('lpSolveAPI', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(tidyverse, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(ref_genome, character.only = TRUE, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library("liftOver", lib="/exports/igmm/eddie/semple-lab/stimmins/R")
ref_genome_hg38<-"BSgenome.Hsapiens.UCSC.hg38.masked"
library("BSgenome.Hsapiens.UCSC.hg38.masked", lib = "/exports/igmm/eddie/semple-lab/stimmins/R")
path = system.file(package="liftOver", "extdata", "hg38ToHg19.over.chain")
ch = import.chain(path)

vcf_fps_path_chr1<-args[1]
print('vcf_fps_path_chr1:')
print(vcf_fps_path_chr1)
tissue_name=args[2]

overall_name=paste0(tissue_name, "_indels")
print(overall_name)
hg_38_indels<-read_vcfs_as_granges(vcf_fps_path_chr1, "",BSgenome.Hsapiens.UCSC.hg38.masked,  type = "all")
print('read in hg38 done')
seqlevelsStyle(hg_38_indels) = "UCSC"
hg_19_indels<-liftOver(hg_38_indels, ch)
#vk21_grl <- read_vcfs_as_granges(vcf_vk21_path_chr1, "vk21_chr1",
#  BSgenome.Hsapiens.UCSC.hg19,  type = "all")
print('hg19 indels:')
print(hg_19_indels)
genome(hg_19_indels)='hg19'
print('liftOver completed')
indel_grl <- get_indel_context(hg_19_indels, ref_genome)

head(indel_grl[[1]])

indel_counts <- count_indel_contexts(indel_grl)
head(indel_counts)
dim(indel_counts)
rownames(indel_counts)=NULL

signatures_indel = get_known_signatures(muttype = "indel")
fit_res_indels<-fit_to_signatures(indel_counts,signatures_indel )
print('normal refitting completed')
contributions<-fit_res_indels$contribution
contributions_plot_name=paste0(overall_name, "_contributions.png")
png(contributions_plot_name)
plot_contribution(contributions, coord_flip=FALSE, mode='absolute')
dev.off()

contributions_csv_name=paste0(overall_name, "_contributions.csv")
write.csv(fit_res_indels$contributions, contributions_csv_name)
#write.csv(fit_res_indels, "indels_cosmic_chr1_fit.csv")

fit_res_indels_strict<-fit_to_signatures_strict(indel_counts,signatures_indel , 0.004)
print('strct refitting completed')
head(fit_res_indels_strict)

strict_contriubtion<-fit_res_indels_strict$fit_res$contribution
contributions_csv_name_strict=paste0(overall_name, "_contributions_strict.csv")
write.csv(strict_contriubtion, contributions_csv_name_strict)
