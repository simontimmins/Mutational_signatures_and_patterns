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


refit_SNV_path<-"gnomad_v4_2c_genome_singletons.vcf"
#vk21_genome_snvs<-read_vcfs_as_granges(refit_SNV_path, "vk21_genome_SNV", ref_genome)

#mut_mat_vk21 <- mut_matrix(vcf_list = vk21_genome_snvs, ref_genome = ref_genome)
#write.csv(mut_mat_vk21, "mut_mat_vk21_nonnorm_genome.csv" )
signatures_GRCh38 = get_known_signatures(genome = "GRCh38")
#fit_res <- fit_to_signatures(mut_mat_vk21, signatures_GRCh38) #nb unsure if this is normalised to trinucleotide context, should just be loading COSMIC

#do again but with mutational matrix normalised to trinucleotide context

#vk21_peaks_path="/exports/igmm/eddie/semple-lab/stimmins/lana_processing/spermatogonia/smt_explicit_workflow/vkm/vkm_100_H5_minlen25.fragments_peaks.merged.sorted.narrowPeak"
#vk21_peaks<-import.bed(vk21_peaks_path)
#vk21_seqs<-getSeq(BSgenome.Hsapiens.UCSC.hg38, vk21_peaks)
#generates DNAStringSet object of length 240874
#use as input for trinucleotide frequency thing

#vk21_3nt_freqs<-trinucleotideFrequency(vk21_seqs, as.prob=TRUE)

#no_regions<-strtoi(dim(vk21_3nt_freqs)[1])
#tri_nt_freqs<-colSums(vk21_3nt_freqs)/strtoi(dim(vk21_3nt_freqs)[1])
#returns vector of frequencies averaged for number of regions

#then I think I would divide both the matrix of mutations and counts and the matrix of signatures??

#e.g. then go and divide mutational matrix by this
#vcf_vk21=read_vcfs_as_granges(vcf_vk21_path, "snps_vk21_genome", ref_genome)
#mut_mat_vk21 <- mut_matrix(vcf_list = vcf_vk21, ref_genome = ref_genome)

trint_from_mut<-function(mat){
  mat2<-t(mat)
  for (i in 1:96){
    string=colnames(mat2)[i]
    orig=str_c(str_sub(string, 1,1),str_sub(string, 3,3),str_sub(string, 7,7))
    colnames(mat2)[i]=orig}
  return(mat2)
}

#trint_mat<-trint_from_mut(mut_mat_vk21)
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

#normed_mut_matrix_vk21<-t(normalise_matrix(mut_mat_vk21, tri_nt_freqs, "vk21_test"))
#write.csv(normed_mut_matrix_vk21, "normed_mut_matrix_vk21_genome.csv")

#if already present, can just read in this file
#normed_mut_matrix_vk21_total<-read.csv("normed_mut_matrix_vk21.csv", header=TRUE)
#normed_mut_matrix_vk21<-data.frame(normed_mut_matrix_vk21_total[,2])
#normed_mut_matrix_vk21<-data.frame(normed_mut_matrix_vk21_total[,2])
#rownames(normed_mut_matrix_vk21)=normed_mut_matrix_vk21_total[,1]
#this is assuming that the COSMIC signatures have already been normnalised to 3nt context
normed_mut_matrix_vk21<-read.csv("normed_mut_matrix_vk21_genome_noquote.csv", header=TRUE)
normed_mut_matrix_vk21_corr=data.frame(normed_mut_matrix_vk21[,2])
rownames(normed_mut_matrix_vk21_corr)=normed_mut_matrix_vk21[,1]
normed_mut_matrix_vk21<-as.matrix(normed_mut_matrix_vk21_corr)
fit_res_vk21_normed<-fit_to_signatures(normed_mut_matrix_vk21, signatures_GRCh38)
write.csv(fit_res_vk21_normed$contribution, "fit_res_2c_normed.csv")

png("ee2c_COSMIC_sigs_contribution_genome.png")
plot_contribution(fit_res_vk21_normed$contribution,
  coord_flip = FALSE,
  mode = "absolute"
)
dev.off()

png("ee2c_COSMIC_original_vs_reconstructed_genome.png")
plot_original_vs_reconstructed(normed_mut_matrix_vk21, fit_res_vk21_normed$reconstructed, 
  y_intercept = 0.95)
dev.off()

fit_res_vk21_normed_strict<-fit_to_signatures_strict(normed_mut_matrix_vk21, signatures_GRCh38, max_delta = 0.004) #returns a list of figs and fits
fit_res_strict<-fit_res_vk21_normed_strict$fit_res
write.csv(fit_res_strict$contribution, "fit_res_ee2c_COSMIC_strict.csv")
#nb may need to play about to find good value for delta
#delta is difference between cosine similairites of reconstruuted and data befiore and after removing a signature- max delta is cutoff after which we stop removing signatures from the model; i.e. greater max delta, fewer signatures but less close fit to the data. 

fit_res_vk21_normed_strict_fit <- fit_res_vk21_normed_strict$fit_res
png("ee2c_COSMIC_sigs_contribution_strict_genome.png")
plot_contribution(fit_res_vk21_normed_strict_fit$contribution,
  coord_flip = FALSE,
  mode = "absolute"
)
dev.off()

#then basically redo but with e.g. oocyte peaks, potentially expect to see greater contribution for e.g. SBS5 than SBS1. 
