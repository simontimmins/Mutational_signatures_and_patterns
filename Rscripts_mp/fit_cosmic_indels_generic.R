#generic fit indels to indel signatures


ref_genome <- "BSgenome.Hsapiens.UCSC.hg19"
args = commandArgs(trailingOnly=TRUE)


library(tidyverse, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(ref_genome, character.only = TRUE, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library("liftOver", lib="/exports/igmm/eddie/semple-lab/stimmins/R")
ref_genome_hg38<-"BSgenome.Hsapiens.UCSC.hg38"
library("BSgenome.Hsapiens.UCSC.hg38", lib = "/exports/igmm/eddie/semple-lab/stimmins/R")
#import path for liftOver:
path = system.file(package="liftOver", "extdata", "hg38ToHg19.over.chain")
ch = import.chain(path)

vcf_hg38=args[1] #VCF of indels in hg38 genome
results_dir=args[2] #output directories
name=args[3]
png_dir=args[4]

hg_38_indels<-read_vcfs_as_granges(vcf_hg38, "",BSgenome.Hsapiens.UCSC.hg38,  type = "all")
seqlevelsStyle(hg_38_indels) = "UCSC" 
#LiftOver hg38 mapped indels to hg19, as the COSMIC indels are in hg19 form. 
hg_19_indels<-liftOver(hg_38_indels, ch)

genome(hg_19_indels)='hg19'
indel_grl <- get_indel_context(hg_19_indels, ref_genome)
print('head(indel_grl[[1]])')
head(indel_grl[[1]])

indel_counts <- count_indel_contexts(indel_grl)
print('head(indel_counts):')
head(indel_counts)
#rownames(indel_counts)=NULL

#write CSV of counts
mut_mat<- indel_counts
print('mut mat:')
print(mut_mat)
print('Mut mat class')
print(class(mut_mat))

write.csv(mut_mat, paste0(results_dir, name, "_mut_mat_indels_nonnorm.csv" ))

#plot indel spectra:
png(paste0(png_dir, name, "_mut_mat_indels_nonnorm.png" ))
plot_indel_contexts(indel_counts, condensed = TRUE)
dev.off()
#plot 'main' indel spectra:
png(paste0(png_dir, name, "_mut_mat_indels_nonnorm_main.png" ))
plot_main_indel_contexts(indel_counts)
dev.off()

#fit to COSMIC signatures:
signatures_indel = get_known_signatures(muttype = "indel")
fit_res_indels<-fit_to_signatures(indel_counts,signatures_indel )
print('fit_res_indels:')
print(fit_res_indels)
contributions<-fit_res_indels$contribution


#plot signature contributions
png(paste0(png_dir, name,'_cosmic_indels_contributions.png'))
plot_contribution(contributions, coord_flip=FALSE, mode='absolute')
dev.off()
print('fit_res_indels$contributions:')
print(fit_res_indels$contribution)

#write signature contributions
write.csv(fit_res_indels$contribution, paste0(results_dir, name,'_cosmic_indels_contributions.csv'))

#strict refitting to signatures
#fit_res_indels_strict<-fit_to_signatures_strict(indel_counts,signatures_indel , 0.004)
#head(fit_res_indels_strict)
#strict_contriubtion<-fit_res_indels_strict$fit_res$contribution
#write.csv(strict_contriubtion, paste0(results_dir, name,'_cosmic_indels_strict_contribution.csv'))
