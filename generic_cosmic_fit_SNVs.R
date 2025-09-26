library(vrnmf, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
ref_genome<-"BSgenome.Hsapiens.UCSC.hg38.masked"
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
library("BSgenome.Hsapiens.UCSC.hg38.masked", lib = "/exports/igmm/eddie/semple-lab/stimmins/R")
args = commandArgs(trailingOnly=TRUE)

refit_SNV_path=args[1]
print("refit_SNV_path")
print(refit_SNV_path)
#refit_SNV_path="/exports/igmm/eddie/semple-lab/stimmins/recombination/seg/snv_analysis/nonrecomb_snvs_spermatozoa_fps_chr1.vcf"
tissue_name=args[2]
print("tissue_name")
print(tissue_name)
var=args[3]
print(var)
overall_name=paste0(tissue_name, "_", var)
snvs<-read_vcfs_as_granges(refit_SNV_path, "overall_name", ref_genome)

mut_mat <- mut_matrix(vcf_list = snvs, ref_genome = ref_genome)
mut_mat_name<-paste0(overall_name, "_mut_mat.csv")
write.csv(mut_mat, mut_mat_name)
signatures_GRCh38 = get_known_signatures(genome = "GRCh38")
#fit_res <- fit_to_signatures(mut_mat_xia_oocyte, signatures_GRCh38) #nb unsure if this is normalised to trinucleotide context, should just be loading COSMIC

#do again but with mutational matrix normalised to trinucleotide context

peaks_path=args[4]
peaks<-import.bed(peaks_path)
print("peaks_inported")
seqs<-getSeq(BSgenome.Hsapiens.UCSC.hg38.masked, peaks)
print("got seqs")
#generates DNAStringSet object of length 240874
#use as input for trinucleotide frequency thing

n_3nt_freqs<-trinucleotideFrequency(seqs, as.prob=TRUE)
print("head n_3nt_freqs")
head(n_3nt_freqs)
no_regions<-strtoi(dim(n_3nt_freqs)[1])
print("no regions for tri_nt freqs")
print(no_regions)
print("colSums(n_3nt_freqs)")
print(colSums(n_3nt_freqs))
print("division:")
print(colSums(n_3nt_freqs)/strtoi(dim(n_3nt_freqs)[1]))
tri_nt_freqs<-colSums(n_3nt_freqs)/strtoi(dim(n_3nt_freqs)[1])
print("dim tri_nt_freqs:")
dim(tri_nt_freqs)
print("head(tri_nt_freqs)")
head(tri_nt_freqs)
#returns vector of frequencies averaged for number of regions

#then I think I would divide both the matrix of mutations and counts and the matrix of signatures??

#e.g. then go and divide mutational matrix by this

trint_from_mut<-function(mat){
  mat2<-t(mat)
  for (i in 1:96){
    string=colnames(mat2)[i]
    orig=str_c(str_sub(string, 1,1),str_sub(string, 3,3),str_sub(string, 7,7))
    colnames(mat2)[i]=orig}
  return(mat2)
}

trint_mat<-trint_from_mut(mut_mat)
#now need to find way to divide
print("made tinrt mat")
normalise_matrix<-function(mut_mat, tri_nt_freqs, sample){
  trint_mat<-trint_from_mut(mut_mat)
  print(head(trint_mat))
  print("dim trint mat")
  print(dim(trint_mat))
  print("dim tri nt freqs")
  print(dim(tri_nt_freqs))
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

normed_mut_matrix<-t(normalise_matrix(mut_mat, tri_nt_freqs, overall_name))
print(head(normed_mut_matrix))
normed_name=paste0("normed_mut_matrix_", overall_name, ".csv")
print("normed_name:")
print(normed_name)
normed_mut_matrix.df<-data.frame(normed_mut_matrix)
write.csv(normed_mut_matrix.df, file=normed_name)
print("matrix normlaised")
#if already present, can just read in this file
normed_mut_matrix_total<-read.csv(normed_name, header=TRUE)
normed_mut_matrix<-data.frame(normed_mut_matrix_total[,2])
normed_mut_matrix<-data.frame(normed_mut_matrix_total[,2])
rownames(normed_mut_matrix)=normed_mut_matrix_total[,1]
head(normed_mut_matrix)
dim(normed_mut_matrix)
normed_mut_matrix<-as.matrix(normed_mut_matrix)
str(normed_mut_matrix)
print("matrix re-imported")
#this is assuming that the COSMIC signatures have already been normnalised to 3nt context
fit_res_normed<-fit_to_signatures(normed_mut_matrix, signatures_GRCh38)
fir_res_name=paste0(overall_name, "_fit_res.csv")
print("fit_res non strcit done")
write.csv(fit_res_normed$contribution, fir_res_name)

png_name_cont=paste0(overall_name, "COSMIC_sigs_contribution.png")
png(png_name_cont)
plot_contribution(fit_res_normed$contribution,
  coord_flip = FALSE,
  mode = "absolute"
)
dev.off()
print("contribution plotted")
png_name_recon=paste0(overall_name, "COSMIC_sigs_reconstructed.png")
png(png_name_recon)
plot_original_vs_reconstructed(normed_mut_matrix, fit_res_normed$reconstructed,
  y_intercept = 0.95)
dev.off()

fit_res_normed_strict<-fit_to_signatures_strict(normed_mut_matrix, signatures_GRCh38, max_delta = 0.004) #returns a list of figs and fits
print("strict fitting completed")
#nb may need to play about to find good value for delta
#delta is difference between cosine similairites of reconstruuted and data befiore and after removing a signature- max delta is cutoff after which we stop removing signatures from the model; i.e. greater max delta, fewer signatures but less close fit to the data.

strict_name=paste0(overall_name, "_COSMIC_sigs_contribution_strict.csv")
write.csv(fit_res_normed_strict$fit_res$contribution, file=strict_name )
print("strict fit written to file")

strict_png_name=paste0(overall_name, "_COSMIC_sigs_contribution_strict.png")
png(strict_png_name)
plot_contribution(fit_res_normed_strict$fit_res$contribution,
coord_flip = FALSE,
mode = "absolute"
)
dev.off()

