library(vrnmf, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('quadprog', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('lpSolveAPI', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(tidyverse, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
ref_genome<-"BSgenome.Hsapiens.UCSC.hg38"
library(ref_genome, character.only = TRUE, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('spacemut',lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('ica', ,lib="/exports/igmm/eddie/semple-lab/stimmins/R")
#from https://github.com/kharchenkolab/vrnmf/blob/main/doc/AnchorVolume.md
#C and D are the decomposition matrices
#seems like the AnchorFree function takes a matrix X , the noise component, and its decomposition matrices C and D
#``AnchorFree then decomposes X into a new C and E. The new C will be highly correlated with the original C. 
#then can use regression model to generate a new matrix D, which is the intensities. 
#so I think basically to use this would need to first do normal NMF on a matrix composed of mutation spectra, and then determine components. 

#make windows across gneome and have rates of each mutation type in each of these. Might want to think about resolution of these windows given size of peaks/footprints
#then normalise to sd across genomic windows
#gnomAD_100kb.txt contains estimated mutation frequency of 192 mutation type across 26,625 non-intersecting 100 kb genomic window.

#The inference requires only a matrix of window-specific mutation rates. https://github.com/hms-dbmi/spacemut/blob/master/vignettes/vrnmf_germline.md
#already one for 100kb windows. 
#might be able to make my own with custom window sizes using MutationalPatterns R package
#C matrix gives the normalised set of mutational components
#use infer_intensities() from space_mut to use linear reg to obtain intensities. 
#can then e.g. plot intesitiy of a mutational component alonf the course of a chromomsome.
#main question is producing mutational type matrix. 
#can do this by pre-splitting vcfs into windows, then using mut_mat <- mut_matrix(vcf_list = vcf_snps, ref_genome = ref_genome) from mutational patterns R to generate list of mutations in contexts and numbers

# convert A[T>C]T    to ATT_C etc.
make_context<-function(string){
  alt=str_sub(string,5,5)
  orig_context=str_c(str_sub(string, 1,1),str_sub(string, 3,3),str_sub(string, 7,7))
  mut_context=str_c(orig_context, "_", alt)
  return(mut_context)
}
strings<-function(mut_mat){
  contexts=c()
  numbers=c()
  mut_data_window<-data.frame()
  mut_mat_df=data.frame(mut_mat)
  for (i in 1:96){
    string=rownames(mut_mat_df)[i]
    context=make_context(string)
    number=mut_mat_df[i,1]/10000
    contexts=c(contexts, context)
    numbers=c(numbers, number)}
  return(data.frame(context=contexts, number=numbers))
}
#makes df with one col as correct context, the other as no of mutations of that type. Then will still need to kinda flip it and allow ot add for all the otehr widinpwds
#need to divide each by the window size to get a rate
windows=data.frame()
#read in all of the windows
for(i in seq(from=100000, to=5000000, by=100000)){
  options(scipen = 999)
  print(i)
  #read in window vcf, make mut_mat
  vcf_path=paste0("/exports/igmm/eddie/semple-lab/stimmins/mutational_patterns/windows_vcfs/chr1_snps.processed_", i, ".vcf")
  vcf_snps<-read_vcfs_as_granges(vcf_path, "snps_gnomad", ref_genome)
  mut_mat <- mut_matrix(vcf_list = vcf_snps, ref_genome = ref_genome)
  head(mut_mat)
  head(strings(mut_mat))
  new=strings(mut_mat)[,2]
  assign(paste0(i), new)
  windows=rbind(windows, new)

}
colnames(windows)=strings(mut_mat)[,1]
#now have matrix to read in for spacemut commands

rate<-windows
#how many components to extract?
#stat.extract <- select.ncomponents(rate,n.min=2,n.max=35,cutoff=0.7,n.cores=20) #this doesnt work , unsure why
comp.info <- extract.comp(rate,14) #nb slightly arbritary choice of components to look for, choosing 14 as this is similar to from orignal Alexandranov paper. 

icS <- comp.info[[2]]
head(icS[,1:4])

vol.info <- vol_preprocess(rate)
vr <- volnmf_main(vol.info, n.comp = 5, wvol = 7.9e-3, seed = 1,
  n.iter = 3e+3, vol.iter = 2e+1, c.iter = 2e+1, 
  verbose = FALSE)


#Non-normalized spectra of mutational components are available in the matrix vr$C. To reflect the results in the paper, mutational spectra are then renormalized to the genome-average vector of mutation rates:


S <- vr$C*vol.info$col.factors/colMeans(rate)
rownames(S) <- colnames(rate)
colnames(S) <- paste("comp.",1:ncol(S))

#how to load signatures from spacemut package into MutationalPatterns format?

#convert vrnfm signautres to MutataionalPatterns signatures
vrnmf_to_mp<- function(S){
  new_s<-S
  for (i in 1:96){
    string<-rownames(S)[i]
    alt=str_sub(string,5,5)
    context1=str_sub(string,1,1)
    ref=str_sub(string, 2,2)
    context2=str_sub(string,3,3)
    string_f=paste0(context1, "[", ref, ">", alt, "]",context2)
    rownames(new_s)[i]<-paste0(context1, "[", ref, ">", alt, "]",context2)  
  }
  return(new_s)
}


####refitting mutational signatures to overlapping SNVs ####
#first read in SNVs to be refit
refit_SNV_path<-"/exports/igmm/eddie/semple-lab/stimmins/mutational_patterns/snps_vk21_chr1.singletons.vcf"
vk21_chr1_snvs<-read_vcfs_as_granges(refit_SNV_path, "vk21_chr1_SNV", ref_genome)

mut_mat_vk21 <- mut_matrix(vcf_list = vk21_chr1_snvs, ref_genome = ref_genome)
write.csv(mut_mat_vk21, "mut_mat_vk21_nonnorm_min_test.csv" )
#convert vrnmf de novo sigs to mut pattern format:
signatures<-vrnmf_to_mp(S)
vk21_fit_res<-fit_to_signatures(signatures, mut_mat_vk21)
write.csv(vk21_fit_res, "vk21_fit_res_nonnorm_min_test.csv")

#plot("vk21_chr1_contribution_non_norm_min_test.png")
#plot_contribution(vk21_fit_res$contribution,
#  coord_flip = FALSE,
#  mode = "absolute"
#)
#dev.off()

##tri-nt context###
library('Biostrings', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('rtracklayer', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library("BSgenome.Hsapiens.UCSC.hg38", lib = "/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")

vk21_peaks_path="/exports/igmm/eddie/semple-lab/stimmins/lana_processing/spermatogonia/smt_explicit_workflow/vkm/vkm_100_H5_minlen25.fragments_peaks.merged.sorted.narrowPeak"
vk21_peaks<-import.bed(vk21_peaks_path)
vk21_seqs<-getSeq(BSgenome.Hsapiens.UCSC.hg38, vk21_peaks)
#generates DNAStringSet object of length 240874
#use as input for trinucleotide frequency thing

vk21_3nt_freqs<-trinucleotideFrequency(vk21_seqs, as.prob=TRUE) #as.prob shjould mean that reports reative to legnth of peak/region rather than just raw count. 
#gives matrix with 
#dont acre about content of each individual regoin, but only for peaks as a whole so can just sum each column. 
no_regions<-strtoi(dim(vk21_3nt_freqs)[1])
tri_nt_freqs<-colSums(vk21_3nt_freqs)/strtoi(dim(vk21_3nt_freqs)[1])
#returns vector of frequencies averaged for number of regions

#then I think I would divide both the matrix of mutations and counts and the matrix of signatures??

#e.g. then go and divide mutational matrix by this
vcf_vk21=read_vcfs_as_granges(vcf_vk21_path, "snps_vk21_chr1", ref_genome)
mut_mat_vk21 <- mut_matrix(vcf_list = vcf_vk21, ref_genome = ref_genome)


trint_from_mut<-function(mat){
  mat2<-t(mat)
  for (i in 1:96){
    string=colnames(mat2)[i]
    orig=str_c(str_sub(string, 1,1),str_sub(string, 3,3),str_sub(string, 7,7))
    colnames(mat2)[i]=orig}
  return(mat2)
}

trint_mat<-trint_from_mut(mut_mat_vk21)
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

normed_mut_matrix_vk21<-t(normalise_matrix(mut_mat_vk21, tri_nt_freqs, "vk21_test"))
write.csv(normed_mut_matrix_vk21, "normed_mut_matrix_vk21_min_test.csv")
#nb will only work for normalising a mutational matrix for a single sample. 
#therefore will have to run normalise matrix function on each column (i.e. each signature) separately for the signatutes matrix. 

normalise_sigs<-function(signatures, tri_nt_freqs){
  sig_norm<-data.frame(matrix(NA, nrow = 2, ncol = 96))
  colnames(sig_norm)=rownames(signatures)
  for (i in 1:length(signatures[1,])){
    un_norm_row<-data.frame(signatures[,i])
    rownames(un_norm_row)=rownames(signatures)
    norm_row<-normalise_matrix(un_norm_row, tri_nt_freqs, paste0("Signature ", i) )
    sig_norm<-rbind(sig_norm, norm_row)
  }
  sig_norm<-na.omit(sig_norm)
  return(sig_norm)
}

chr1_seq<-getSeq(BSgenome.Hsapiens.UCSC.hg38, "chr1")
chr1_3nt_freqs<-trinucleotideFrequency(chr1_seq, as.prob=TRUE)
normalised_sigs<-normalise_sigs(signatures, chr1_3nt_freqs)

#nedds to be in matrix form to do refitting. 
normalised_sigs_matrix_t=t(as.matrix(normalised_sigs))
write.csv(normalised_sigs, "normalised_sigs_min_test.csv")

#refit to peak overlap data, i.e. normed_mut_matrix_vk21
sigs_norm_refit<-fit_to_signatures(normalised_sigs_matrix_t, normed_mut_matrix_vk21)
write.csv(sigs_norm_refit, 'sigs_norm_refit_chr1_vk21_min_test.csv')

png('contribution_vk21_sigs_chr1_min_test.png')
plot_contribution(sigs_norm_refit$contribution, coord_flip=FALSE, mode='absolute')
dev.off()
png('orig_vs_recon_vk21_sigs_chr1_min_test.png')
plot_original_vs_reconstructed(normed_mut_matrix_vk21, sigs_norm_refit$reconstructed,  y_intercept = 0.95)
dev.off()

