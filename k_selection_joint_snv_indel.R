#do k selection by refitting error for joint indel and SNV de novo signature extrraction
#~~~~ARGS:~~~~
#args 1- path to VCF of indels, requires a header
#args 2- name for output files etc. 
ref_genome <- "BSgenome.Hsapiens.UCSC.hg38.masked"

library(vrnmf, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('quadprog', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('lpSolveAPI', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(tidyverse, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(ref_genome, character.only = TRUE, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(data.table)
ref_genome <- BSgenome.Hsapiens.UCSC.hg38.masked

args = commandArgs(trailingOnly=TRUE)
vcf_hg38_path = args[1]  #"/Volumes/semple/mut_pats/cross_val/gnomad_v4_chr1_indels_snvs_toy.vcf" #args[1]
name = args[2] #"joint_extraction_toy"# args[2]
overall_name = paste0(name, "_indels_denovo_sigs")
#vcf_hg38_path="2c_genome_indels_singletons.vcf"
hg_38_stons<-read_vcfs_as_granges(vcf_hg38_path, "",BSgenome.Hsapiens.UCSC.hg38.masked,  type = "all")
stons_hg38_chr1 = hg_38_stons[seqnames(hg_38_stons) == 'chr1']

#NB below function not req for this script, as splits into k folds instead
#function to subsample granges
split_stons_train<- function(granges, ratio){
  #ratio is propotion in smaller bit of split ie test set
  ul = unlist(granges)
  number = length(ul)
  number_train = round((1-ratio)*number)
  number_test = round((ratio)*number)
  v = as.vector(c(rep(TRUE, number_train), rep(FALSE, number_test)))
  ind <- sample(v)
  stons_split  = ul
  stons_split$split <- ind
  return(stons_split)}


#function to generate mutational matrix on train and do signature extraction:


#function to make sliding windows from a trinaing set of indels GRanges:
#windows_train_gr = tile(train, width = 100000)
#returns a GRanges list of Grnages objects for each window. 
#train = indels_split[indels_split$split==TRUE]
#test = indels_split[indels_split$split==FALSE]
#make empty windows function
empty_windows_make <-function(ref_genome, width){
  #~~~~ takes BS genome, width, and returns a Granges  of ranges without any metdata of specified width, on chr1
  chr1_len = seqlengths(seqinfo(ref_genome))['chr1']
  gr_chr1 = GRanges(seqnames = 'chr1', ranges = IRanges(start = 0, end = chr1_len), strand = '+') #this is 1 range fspanning whole of chromosome
  no_windows = chr1_len/width
  empty_windows_chr1 = unlist(tile(gr_chr1, no_windows))#altered to make Granges object rather than grangeslist of object of 1
  return(empty_windows_chr1)
}

#train_10k<-sample(train_chr1, 10000)
#empty_windows_list = GenomicRanges::split(unlist(empty_windows_chr1)) #make empty windows of certain size e.g. 10kb as empty GRanges as a Granfes list




#make S into "matrix" "array" where cols are indel types and rows are contributions to each signature
#fit to test set and calculate stats:
fit_to_test <- function(S, test){
  dn_sigs = S
  print(colSums(dn_sigs)) #should sum to 1
  #indel mut types/contexts
  test_indels<-get_mut_type(test, type='indel')
  indel_grl <- get_indel_context(test_indels, ref_genome)
  indel_counts <- count_indel_contexts(indel_grl) #nb think I don't need to do the normalisation by number. 
  head(indel_counts)
  #snv types/contexts:
  test_snvs<-get_mut_type(test, type='snv')
  snv_counts<-mut_matrix(test_snvs, ref_genome)
  comp_matrix<- rbind(indel_counts, snv_counts)
  fit_res_test<-fit_to_signatures(comp_matrix,dn_sigs )
  #mut_matrix equiv to indel counts:
  #do cosine similarity:
  similarity = cos_sim_matrix(fit_res_test$reconstructed, comp_matrix)[1,1] #for a single sample, will give a 1x1 matrix, so thus
  return(similarity)
} #outputs a numeric class value.


train_extract<-function(train, k, w){
  #make windows of training indels:
  empty_windows_set<-empty_windows_make(ref_genome, w)
  #somehow select only indels
  train_indels<-get_mut_type(train, type='indel')
  #indels_windows_set =  GenomicRanges::split(train, GenomicRanges::split((empty_windows_set))) #use split to group the VCF by which of the empty windowsit falls into
  hits = findOverlaps(empty_windows_set[1], train_indels)
  indels_windows_set_1 <- train_indels[subjectHits(hits)]
  #make mut matrix for first window
  indel_grl <- get_indel_context(indels_windows_set_1, ref_genome)
  print(indel_grl)
  indel_counts <- count_indel_contexts(indel_grl)
  colnames(indel_counts)<-1
  #make matrix for all the other windows
  no_windows = length(empty_windows_set)
  for (i in 2: no_windows){
    hits = findOverlaps(empty_windows_set[i], train_indels)
    indels_windows_set <- train_indels[subjectHits(hits)]
    if (length(indels_windows_set)>0){
      indel_grl <- get_indel_context(indels_windows_set, ref_genome) 
      indel_counts_new<-count_indel_contexts(indel_grl)
      colnames(indel_counts_new)<-paste0("X", i)
      rownames(indel_counts_new)<-rownames(indel_counts)
      print('>0')
    }else{
      indel_counts_new<-matrix(0, 83, 1)
      rownames(indel_counts_new)<-rownames(indel_counts)
      colnames(indel_counts_new)<-paste0("X", i)
    }
  print(head(indel_counts_new))
  indel_counts<-cbind(indel_counts, indel_counts_new)
  }
  ##then do again for SNVs
  train_snvs <- get_mut_type(train, type='snv')
  hits = findOverlaps(empty_windows_set[1], train_snvs)
  snvs_windows_set_1 <- train_snvs[subjectHits(hits)]
  #make mut matrix for first window
  snv_counts <- mut_matrix(snvs_windows_set_1, ref_genome)
  print(snv_counts)
  
  colnames(snv_counts)<-1
  #make matrix for all the other windows
  no_windows = length(empty_windows_set)
  for (i in 2: no_windows){
    hits = findOverlaps(empty_windows_set[i], train_snvs)
    snv_windows_set <- train_snvs[subjectHits(hits)]
    if (length(snv_windows_set)>0){
      snv_counts_new <- mut_matrix(snv_windows_set, ref_genome)
      colnames(snv_counts_new)<-paste0("X", i)
      rownames(snv_counts_new)<-rownames(snv_counts)
      print('>0')
    }else{
      snv_counts_new<-matrix(0, 96, 1)
      rownames(snv_counts_new)<-rownames(snv_counts)
      colnames(snv_counts_new)<-paste0("X", i)
    }
  print(head(snv_counts_new))
  snv_counts<-cbind(snv_counts, snv_counts_new)
  }

  comp_counts<-rbind(snv_counts, indel_counts)
  
  #basically need to do with a vcf that covers the whole chromosome to aovid loads of all 0 columns
  comp_matrix<-t(comp_counts)
  #preprocess indel matrix:
  vol.info <- vol_preprocess(comp_matrix) 
  #do vr NMF for k components
  vr <- volnmf_main(vol.info, n.comp = k, wvol = 7.9e-3, seed = 1,
    n.iter = 3e+3, vol.iter = 2e+1, c.iter = 2e+1, 
    verbose = FALSE)
  
  #return S, the signatures matrix. 
  S <- vr$C*vol.info$col.factors/colMeans(comp_matrix)
  rownames(S) <- colnames(comp_matrix)
  colnames(S) <- paste("comp.",1:ncol(S))
  return(S)
}


split_indels_cfv<- function(granges, k){
  #splits set of indels into k-1 test sets and 1 train set, returns granges with "fold" metadat column which can be used to split granges object into each fold for test/train
  #ratio is propotion in smaller bit of split ie test set

  ul = unlist(granges)

  group_factor <- rep(1:k, length.out = length(ul))
  tosplit <- unlist(granges)
  tosplit$fold <- group_factor
  return(tosplit)}

#~~~~below is code from initial testing using 1x split~~~~
#indels_split = split_indels_train(indels_hg38_chr1, 0.2)
#split_indels_cfv
#similarity_values=c() #initialise empty
#for each iteration of split:
#  split_indels_train(hg_38_indels, 0.2) #split the dataset
#  train = hg_38_indels_split[hg_38_indels_split$split==TRUE,]
#  test = hg_38_indels_split[hg_38_indels_split$split==FALSE,]
#  S_train = train_extract(train, k) #extract signatures using the training data
#  similarity_values = c(similarity_values, fit_to_test(S_train, test)) #append similairty value for new iteration to vector of sim values
#~~~~above is code from initial testing using 1x split~~~~


for (k in 3:25){   #for each out of big set of possible numbers of signatures, NB cant have just 1 signature
  similarity_values=data.frame()#initialise empty
  folds = 8
  k = k
  hg_38_folded = split_indels_cfv(stons_hg38_chr1, folds+1)
  for (i in 1:folds){
    print(i)
    print('k:')
    print(k)
    hg_38_folded = split_indels_cfv(stons_hg38_chr1, folds+1) #split the dataset, need to check that this is actually random and does it differently every time.
    #print(head(train))
    train = hg_38_folded[hg_38_folded$fold==i,] #strcitly for k fold cross val want to split into 1x test and multiple train,
    test = hg_38_folded[hg_38_folded$fold==1,]    #make windows
    options(scipen = 999)
    S_train = train_extract(train, k, 10000000) #extract signatures using the training data
    #S_train_fitted_train = fit_to_signatures(S_train, count_indel_contexts(get_indel_context(train, BSgenome.Hsapiens.UCSC.hg38.masked)) )
    #png(paste0('plot_', i, '_', k, '_fitted_to_train.png'))
    #plot_contribution(S_train_fitted_train$contribution,
    #  coord_flip = FALSE,
    #  mode = "absolute"
    #)
    dev.off()
    similarity_values = rbind(similarity_values, data.frame(fit_to_test(S_train, test), k, i) )#append similairty value for new iteration to vector of sim values
    print("similarity values:")
    print(similarity_values)
  }
  #save each set of results for each number of signatures
  file_name = paste0("similarity_values_",overall_name, "_", folds, "_", k, "signatures_joint.csv")
  fwrite(similarity_values, file_name)
}

sims = data.frame(matrix(ncol=0, nrow=k))
for (i in 3:25){
    file = paste0("similarity_values_",overall_name, "_", i, "_", k, "signatures_joint.csv")
    print(file)
    col_name = paste0( i)
    print(col_name)
    sim_vals = fread(file)
    colnames(sim_vals) = c(col_name, "2", "3")
    #colnames(sim_vals[,1]) = col_name
    #print(colnames(sim_vals[,1]))
    sims = cbind(sims, sim_vals[,1])
    #colnames(sim_vals_comp) = c(colnames(sim_vals_comp)[1:i-1], col_name)
}

comp_name = paste0(k, "_complete_similarities_joint.csv")
fwrite(comp_name, sims)

means_df = data.frame(colnames(sims), apply(sims, 2, FUN=mean),apply(sims, 2, FUN=sd) )
fwrite(paste0(k, "mean_similarities.csv"))
#sims = fread("/Users/s2559269/Documents/semple/mut_patterns/k/8_complete_similarities.csv")
#means_df = fread("/Users/s2559269/Documents/semple/mut_patterns/k/8_mean_similarities.csv")
colnames(means_df) = c("k", "mean", "SD")
j=3
for (i in 1:length(means_df$k)){
    print(i)
    print(means_df[i,1])
    means_df[i, 1]= as.numeric(j)
    j = 1 +j
}
means_df$k = as.numeric(means_df$k)
arrange(means_df, k)
ggplot(aes(x=k, y=mean), data = means_df)+geom_line()+geom_point(color = "red")+geom_errorbar(aes(ymin = mean-SD, ymax = mean+SD), alpha = 0.2)+ylim(0.5,1)
plot_name=("cos_sim_k_values_test_joint.png")
ggsave(plot_name)
