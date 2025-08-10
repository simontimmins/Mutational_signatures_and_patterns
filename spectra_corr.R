#cosine similarity for mutational profiles of SNVs overlapping with peaks in all the samples.
library(vrnmf, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('quadprog', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('lpSolveAPI', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(tidyverse, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
ref_genome<-"BSgenome.Hsapiens.UCSC.hg38"
library(ref_genome, character.only = TRUE, lib="/exports/igmm/eddie/semple-lab/stimmins/R")

tissue_vcf_paths=c("snps_vk21_chr1.singletons.vcf", "snps_ee2c_chr1.singletons.vcf", "snps_xia_oocyte_chr1.singletons.vcf", "4c_genome_snvs_singletons.vcf", "8c_genome_snvs_singletons.vcf", "icm_genome_snvs_singletons.vcf", "zygote_genome_snvs_singletons.vcf", "spermatozoa_genome_snvs_singletons.vcf")
tissue_names=c("Spermatogonia", "Oocyte", "2C", "4C", "8C", "ICM", "Zygote", "Spermatozoa")

path=tissue_vcf_paths[1]
  name=tissue_names[1]
print(path)
print(name)
grange_name=paste0(name, "_granges")
#granges=read_vcfs_as_granges(path, name, ref_genome, type='all')
# #assign(grange_name, granges)
mut_matrix_name=paste0(name, "_mut_matrix")
big_mut_mat_df<-data.frame(mut_matrix(read_vcfs_as_granges(path, name, ref_genome, type='all'), ref_genome))
for (i in 2:length(tissue_vcf_paths)){
  path=tissue_vcf_paths[i]
  name=tissue_names[i]
  print(path)
  print(name)
  grange_name=paste0(name, "_granges")
  #granges=read_vcfs_as_granges(path, name, ref_genome, type='all')
  #assign(grange_name, granges)
  mut_matrix_name=paste0(name, "_mut_matrix")
  big_mut_mat_df<-mutate(big_mut_mat_df, data.frame(mut_matrix(read_vcfs_as_granges(path, name, ref_genome, type='all'), ref_genome)))#assign fcuntoin works if we do all in one step but asigning name and then trying do function on name reuslts in it reading the name a a character. 
}
#now somehow combine the mut_marix into one
#assig 

#big_mut_mat_df<-mutate(data.frame(Spermatogonia_mut_matrix),  data.frame(Oocyte_mut_matrix), data.frame(2C_mut_matrix), data.frame(4C_mut_matrix), data.frame(8C_mut_matrix), data.frame(ICM_mut_matrix), data.frame(zygote_mut_matrix), data.frame(Spermatozoa_mut_matrix))
cos_sim_samples <- cos_sim_matrix(big_mut_mat_df, big_mut_mat_df)
png("samples_spectra_correlation.png")
plot_cosine_heatmap(cos_sim_samples, cluster_rows = TRUE, cluster_cols = TRUE)
dev.off()
