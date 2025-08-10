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


#refit_SNV_path<-"/exports/igmm/eddie/semple-lab/stimmins/recombination/seg/snv_analysis/recomb_sites_snv_chr1.vcf"
#xia_oocyte_chr1_snvs<-read_vcfs_as_granges(refit_SNV_path, "xia_oocyte_chr1_SNV", ref_genome)

#mut_mat_xia_oocyte <- mut_matrix(vcf_list = xia_oocyte_chr1_snvs, ref_genome = ref_genome)
#write.csv(mut_mat_xia_oocyte, "mut_mat_xia_oocyte_nonnorm.csv" )
signatures_GRCh38 = get_known_signatures(genome = "GRCh38")
#fit_res <- fit_to_signatures(mut_mat_xia_oocyte, signatures_GRCh38) #nb unsure if this is normalised to trinucleotide context, should just be loading COSMIC

#do again but with mutational matrix normalised to trinucleotide context

#peaks_path="/exports/igmm/eddie/semple-lab/stimmins/recombination/seg/all_fps_non_recomb_spermatozoa.bed"
#xia_oocyte_peaks<-import.bed(peaks_path)
#xia_oocyte_seqs<-getSeq(BSgenome.Hsapiens.UCSC.hg38, xia_oocyte_peaks)
#generates DNAStringSet object of length 240874
#use as input for trinucleotide frequency thing

#xia_oocyte_3nt_freqs<-trinucleotideFrequency(xia_oocyte_seqs, as.prob=TRUE)

#no_regions<-strtoi(dim(xia_oocyte_3nt_freqs)[1])
#tri_nt_freqs<-colSums(xia_oocyte_3nt_freqs)/strtoi(dim(xia_oocyte_3nt_freqs)[1])
#returns vector of frequencies averaged for number of regions

#then I think I would divide both the matrix of mutations and counts and the matrix of signatures??

#e.g. then go and divide mutational matrix by this
#vcf_xia_oocyte=read_vcfs_as_granges(vcf_xia_oocyte_path, "snps_xia_oocyte_chr1", ref_genome)
#mut_mat_xia_oocyte <- mut_matrix(vcf_list = vcf_xia_oocyte, ref_genome = ref_genome)

trint_from_mut<-function(mat){
  mat2<-t(mat)
  for (i in 1:96){
    string=colnames(mat2)[i]
    orig=str_c(str_sub(string, 1,1),str_sub(string, 3,3),str_sub(string, 7,7))
    colnames(mat2)[i]=orig}
  return(mat2)
}

#trint_mat<-trint_from_mut(mut_mat_xia_oocyte)
#now need to find way to divide

normalise_matrix<-function(mut_mat, tri_nt_freqs, sample){
  trint_mat<-trint_from_mut(mut_mat)
  norm_intermediate=c()
  for (i in 1:96){
    orig=colnames(trint_mat)[i]
    print(orig)
    for (j in 1:64){
      if (colnames(data.frame(t(tri_nt_freqs)))[j]==colnames(trint_mat)[i]){
        print(i)
        norm_intermediate[i]<-trint_mat[i]/tri_nt_freqs[j]
      }}}
  int_df<-data.frame(norm_intermediate)
  rownames(int_df)=rownames(mut_mat)
  normalised_mut_mat<-t(int_df)
  rownames(normalised_mut_mat)<-sample
  return(normalised_mut_mat)
}

#normed_mut_matrix_xia_oocyte<-t(normalise_matrix(mut_mat_xia_oocyte, tri_nt_freqs, "xia_oocyte_test"))
#write.csv(normed_mut_matrix_xia_oocyte, "normed_mut_matrix_vk21_non_recomb.csv")

#if already present, can just read in this file
normed_mut_matrix_xia_oocyte_total<-read.csv("normed_mut_matrix_xia_oocyte.csv", header=TRUE)
normed_mut_matrix_xia_oocyte<-data.frame(normed_mut_matrix_xia_oocyte_total[,2])
normed_mut_matrix_xia_oocyte<-data.frame(normed_mut_matrix_xia_oocyte_total[,2])
rownames(normed_mut_matrix_xia_oocyte)=normed_mut_matrix_xia_oocyte_total[,1]
head(normed_mut_matrix_xia_oocyte)
dim(normed_mut_matrix_xia_oocyte)
normed_mut_matrix_xia_oocyte<-as.matrix(normed_mut_matrix_xia_oocyte)
str(normed_mut_matrix_xia_oocyte)
#this is assuming that the COSMIC signatures have already been normnalised to 3nt context
fit_res_xia_oocyte_normed<-fit_to_signatures(normed_mut_matrix_xia_oocyte, signatures_GRCh38)
write.csv(fit_res_xia_oocyte_normed$contribution, "fit_res_vk21_non_recomb_normed.csv")

png("vk21_non_recomb_COSMIC_sigs_contribution.png")
plot_contribution(fit_res_xia_oocyte_normed$contribution,
  coord_flip = FALSE,
  mode = "absolute"
)
dev.off()

png("vk21_non_recomb_COSMIC_original_vs_reconstructed.png")
plot_original_vs_reconstructed(normed_mut_matrix_xia_oocyte, fit_res_xia_oocyte_normed$reconstructed, 
  y_intercept = 0.95)
dev.off()

fit_res_xia_oocyte_normed_strict<-fit_to_signatures_strict(normed_mut_matrix_xia_oocyte, signatures_GRCh38, max_delta = 0.004) #returns a list of figs and fits
#nb may need to play about to find good value for delta
#delta is difference between cosine similairites of reconstruuted and data befiore and after removing a signature- max delta is cutoff after which we stop removing signatures from the model; i.e. greater max delta, fewer signatures but less close fit to the data. 

fit_res_xia_oocyte_normed_strict_fit <- fit_res_xia_oocyte_normed_strict$fit_res
png("vk21_non_recomb_COSMIC_sigs_contribution_strict.png")
plot_contribution(fit_res_xia_oocyte_normed_strict_fit$contribution,
  coord_flip = FALSE,
  mode = "absolute"
)
dev.off()

#then basically redo but with e.g. oocyte peaks, potentially expect to see greater contribution for e.g. SBS5 than SBS1. 
