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


windows=data.frame(matrix(data="", nrow=1, ncol=83))
#read in all of the windows
options(scipen=999)
i=100000
vcf_path=paste0("/exports/igmm/eddie/semple-lab/stimmins/mutational_patterns/windows_vcfs_indels_stons/chr1_indels.processed_", i, ".vcf")
vcf_snps<-read_vcfs_as_granges(vcf_path, i, ref_genome, type="all")
indel_grl <- get_indel_context(vcf_snps, ref_genome)
indel_counts <- count_indel_contexts(indel_grl)
colnames(indel_counts)<-i

for(i in seq(from=200000, to=25000000, by=100000)){
  options(scipen = 999)
  #read in window vcf, make mut_mat
  vcf_path=paste0("/exports/igmm/eddie/semple-lab/stimmins/mutational_patterns/windows_vcfs_indels_stons/chr1_indels.processed_", i, ".vcf")
  vcf_snps<-read_vcfs_as_granges(vcf_path, i, ref_genome, type="all")
  #if novariants in vcf_snps=0, then set indel_grl to all 0s
  if (length(unlist(vcf_snps))>0){
    indel_grl <- get_indel_context(vcf_snps, ref_genome) 
    indel_counts_new<-count_indel_contexts(indel_grl)
  }
  else{
    indel_counts_new<-matrix(0, 83, 1)
    rownames(indel_counts_new)<-rownames(indel_counts)
    colnames(indel_counts_new)<-paste0("X", i)
  }
  #indel_grl <- get_indel_context(vcf_snps, ref_genome)
  #indel_counts_new<-count_indel_contexts(indel_grl)
  indel_counts<-data.frame(indel_counts)%>%mutate(data.frame(indel_counts_new))
  start=i
  end=i+100000

}
head(indel_counts)
indel_matrix<-t(indel_counts)
starts=c()
ends=c()
chrs=c()
for (i in 1:length(colnames(indel_counts))){
  string=colnames(indel_counts)[i]
  starts=append(starts, as.numeric(substr(colnames(indel_counts)[i], 2, 20)))
  ends=c(ends, start+100000)
  chrs=c(chrs, "chr1")
  
}
positions<-data.frame(chrs, starts, ends)
matrix_pos<-data.frame(mutate(data.frame(positions), data.frame(indel_matrix)))

colnames(matrix_pos)<-c("chr", "start", "end", colnames(indel_matrix))
pos<-matrix_pos[,-c(1:3)]
vol.info <- vol_preprocess(pos) #nb this function fails if any of the indel types have thwe same count in every window
vr <- volnmf_main(vol.info, n.comp = 10, wvol = 7.9e-3, seed = 1,
  n.iter = 3e+3, vol.iter = 2e+1, c.iter = 2e+1, 
  verbose = FALSE)
#nb shiuld prob try diff values for n.comp
S <- vr$C*vol.info$col.factors/colMeans(pos)
rownames(S) <- colnames(pos)
colnames(S) <- paste("comp.",1:ncol(S))
  
write.csv(S, "denovo_indel_sigs_chr1.csv")
