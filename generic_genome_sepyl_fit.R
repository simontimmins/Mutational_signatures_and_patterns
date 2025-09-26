library(vrnmf, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('quadprog', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('lpSolveAPI', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(tidyverse, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
ref_genome<-"BSgenome.Hsapiens.UCSC.hg38.masked"
library(ref_genome, character.only = TRUE, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('spacemut',lib="/exports/igmm/eddie/semple-lab/stimmins/R")
args = commandArgs(trailingOnly=TRUE)

refit_SNV_path=args[1]
#refit_SNV_path="/exports/igmm/eddie/semple-lab/stimmins/recombination/seg/snv_analysis/nonrecomb_snvs_spermatozoa_fps_chr1.vcf"
tissue_name=args[2]
overall_name=paste0(refit_SNV_path, "_", tissue_name, "SNVs")
print("overall name:")
print(overall_name)
mut_192_smt_occurrences <- function(type_context, gr_sizes) {

  # These variables use non standard evaluation.
  # To avoid R CMD check complaints we initialize them to NULL.
  categories <- count <- NULL

  # Determine nr of bases
  nr_bases <- nchar(type_context$context[[1]])
  middle_base <- ceiling(nr_bases / 2)


  # Determine all possible contexts
  bases_left <- c("A", "C", "G", "T")
  bases_right <- c("A", "C", "G", "T")
  base_subs <- c("[C>A]", "[C>G]", "[C>T]", "[T>A]", "[T>C]", "[T>G]", "[A>C]", "[G>C]", "[A>T]", "[A>G]", "[G>A]", "[G>T]")

  # Loop over each base substitution
  full_context_poss <- vector("list", length(base_subs))
  for (i in seq_along(base_subs)) {
    sub <- base_subs[[i]]
    sub_context <- sub
    # Repeatedly add bases left and right
    for (j in seq_len(middle_base - 1)) {
      combi_tb <- tidyr::crossing(bases_left, sub_context, bases_right)
      sub_context <- paste0(combi_tb$bases_left, combi_tb$sub_context, bases_right)
    }
    full_context_poss[[i]] <- sub_context
  }
  full_context_poss <- do.call(c, full_context_poss)


  # Determine 192 context for all variants
  full_context <- stringr::str_c(
    substr(type_context$context, 1, middle_base - 1),
    "[",
    type_context$types,
    "]",
    substr(type_context$context, middle_base + 1, nr_bases)
  ) %>%
    factor(levels = full_context_poss)

  # Set names if they are not yet present
  if (is.null(names(gr_sizes))) {
    names(gr_sizes) <- seq_along(gr_sizes)
  }

  # Create vector describing the sample of each variant
  sample_vector <- rep(names(gr_sizes), gr_sizes) %>%
    factor(levels = names(gr_sizes))

  # Count the mutations per type and per sample
  counts <- tibble::tibble("categories" = full_context, "sample" = sample_vector) %>%
    dplyr::filter(!is.na(categories)) %>%
    dplyr::group_by(categories, sample, .drop = FALSE) %>%
    dplyr::summarise(count = dplyr::n())

  # Transform the data into a mutation matrix
  counts <- tidyr::spread(counts, key = sample, value = count, fill = 0)
  unnecesary_cols <- which(colnames(counts) == "<NA>")
  mut_mat <- as.matrix(counts[, -c(1, unnecesary_cols)])
  rownames(mut_mat) <- counts$categories
  return(mut_mat)
}

mut_matrix_stranded_smt <- function(vcf_list, ref_genome, extension = 1) {

  # Convert list to grl if necessary
  if (inherits(vcf_list, "list")) {
    vcf_list <- GenomicRanges::GRangesList(vcf_list)
  }

  # Determine nr mutations per sample
  if (inherits(vcf_list, "CompressedGRangesList")) {
    gr_sizes <- S4Vectors::elementNROWS(vcf_list)
    gr <- BiocGenerics::unlist(vcf_list)
  } else if (inherits(vcf_list, "GRanges")) {
    gr <- vcf_list
    gr_sizes <- length(gr)
    names(gr_sizes) <- "My_sample"
  } else {
    .not_gr_or_grl(vcf_list)
  }
  # Determine type and context of all mutations
  type_context <- type_context(gr, ref_genome, extension)

  # Count the type and context to create the mut_mat
  mut_mat <- mut_192_smt_occurrences(type_context, gr_sizes)
  return(mut_mat)
}

type_context <- function(vcf, ref_genome, extension = 1) {
  # Deal with empty GRanges objects.
  if (length(vcf) == 0) {
    warning("Detected empty GRanges object.
                Returning an empty list for this sample.", call. = FALSE)
    res <- list("types" = NULL, "context" = NULL)
    return(res)
  }

  # Get the mut context
  mut_context <- mut_context(vcf, ref_genome, extension)

  # Get the mutations
  muts <- mutations_from_vcf(vcf)

  # Get the 6 base mutation types
  types <- mut_type(vcf)
  #print(types)
  # find the mutations for which the context needs to be adjusted
  x <- which(muts != types)

  # subset mut_context
  y <- mut_context[x]

  # Change the context of these mutations to reverse complement
  # of the context
  #y <- IRanges::reverse(chartr("ATGC", "TACG", y))  commenting out this ine, hopefully mewans doesnt do reverse complement stuff?

  # replace subset with reverse complement
  mut_context[x] <- y

  # return as named list
  res <- list(types, mut_context)
  names(res) <- c("types", "context")

  return(res)
}

mut_type <- function(vcf) {
  muts <- mutations_from_vcf(vcf)
  types <- unlist(muts)
  #types <- gsub("G>T", types)
  #types <- gsub("C>A", types)
  #types <- gsub("C>G", types)
  #types <- gsub("G>C", types)
  #types <- gsub("G>A", types)
  #types <- gsub("G>A", types)
  #types <- gsub("T>A", types)
  #types <- gsub("A>T", types)
  #types <- gsub("A>G", types)
  #types <- gsub("T>C", types)
  #types <- gsub("T>G", types)
  #types <- gsub("A>C", types)
  return(types)
}


snvs<-read_vcfs_as_granges(refit_SNV_path, overall_name, ref_genome)
print("vcf has been read in")
mut_mat_stranded<-mut_matrix_stranded_smt(snvs, ref_genome)
print("stranded mut matrix made")
head(mut_mat_stranded)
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
  for (i in 1:192){
    string=rownames(mut_mat_df)[i]
    context=make_context(string)
    number=mut_mat_df[i,1]/10000
    contexts=c(contexts, context)
    numbers=c(numbers, number)}
  return(data.frame(context=contexts, number=numbers))
}

mut_mat_stranded_nonorm<-strings(mut_mat_stranded)

#get germline mutational signatutes from https://doi.org/10.1126/science.aba7408
signatures_sepal<-read.csv("spectra.csv", header=TRUE)

rownames(signatures_sepal)=NULL
signatures_sepal<-as.matrix(signatures_sepal)
#mut_mat_vk21_stranded_nonorm_fit_res<-fit_to_signatures(mut_mat_vk21_stranded_nonorm, signatures_sepal)

###dping normalisation of both spectra and signatures for 192x

trint_from_mut_stranded<-function(mat){
  col_list=c()
  #print(head(mat))
  for (i in 1:192){
    string=rownames(mat)[i]
    print(string)
    orig=str_c(str_sub(string, 1,1),str_sub(string, 3,3),str_sub(string, 7,7))
    #print(str_c(str_sub(string, 1,1),str_sub(string, 3,3),str_sub(string, 7,7), substr(string, 8, nchar(string))))
    #print(mat[i])
    #mat2[2,i]<-mat[i,2]
    col_list=c(col_list, orig)
    #print(col_list)
  }
  head(mat[,1])
  trint<-data.frame(mat[,1])
  print(head(trint))
  print(col_list)
  rownames(mat)=col_list
  return(mat)
}

trint_mat<-trint_from_mut_stranded(mut_mat_stranded)
print("trint_mat head")
head(trint_mat)
#this gives dataframe where columsn are oringinals, however each original has 2x entries. Not sure how to sum them.
#
#trint_mut_aggd<-aggregate(.~context, data=trint_mat, FUN=sum)

peaks_path=args[3]
peaks<-import.bed(peaks_path)
seqs<-getSeq(BSgenome.Hsapiens.UCSC.hg38.masked, peaks)
#generates DNAStringSet object of length 240874
#use as input for trinucleotide frequency thing

three_nt_freqs<-trinucleotideFrequency(seqs, as.prob=TRUE) #as.prob shjould mean that reports reative to legnth of peak/region rather than just raw count.
#gives matrix with
#dont acre about content of each individual regoin, but only for peaks as a whole so can just sum each column.
no_regions<-strtoi(dim(three_nt_freqs)[1])
tri_nt_freqs<-colSums(three_nt_freqs)/strtoi(dim(three_nt_freqs)[1])
#returns vector of frequencies averaged for number of regions
print("no regions")
print(no_regions)
print("head tri_nt_freqs")
head(tri_nt_freqs)
dim(tri_nt_freqs)
normalise_matrix<-function(mut_mat, tri_nt_freqs, sample){  #maybe need to double check how thia works when eddie back up, however I think that trint from matrix should sort.
  trint_mat<-mut_mat
  norm_intermediate=c()
  for (i in 1:192){
    for (j in 1:64){
      print(colnames(data.frame(t(tri_nt_freqs)))[j])
      print(trint_mat[i,1])
      if (colnames(data.frame(t(tri_nt_freqs)))[j]==rownames(trint_mat)[i]){
        print(i)
        norm_intermediate<-c(norm_intermediate, trint_mat[i]/tri_nt_freqs[j])
        print(head(norm_intermediate))
      }
      else{
        print("not")
      }
    }}
  int_df<-data.frame(norm_intermediate)
  print(head(int_df))
  normalised_mut_mat<-t(int_df)
  colnames(normalised_mut_mat)=rownames(mut_mat)
  rownames(normalised_mut_mat)<-sample
  return(normalised_mut_mat)
}

normed_mut_matrix_stranded<-t(normalise_matrix(trint_mat, tri_nt_freqs, overall_name))

genome_seq<-getSeq(BSgenome.Hsapiens.UCSC.hg38.masked)
genome_3nt_freqs<-trinucleotideFrequency(genome_seq, as.prob=TRUE)#use this for 3nt normalisation of the sepal signatures
print("genome trinucleotide frequencies")
head(genome_3nt_freqs)
no_regions<-strtoi(dim(genome_3nt_freqs)[1])
genome_tri_nt_freqs<-colSums(genome_3nt_freqs)/strtoi(dim(genome_3nt_freqs)[1])
print("genome_tri_nt_freqs head:")
head(genome_tri_nt_freqs)

signatures_sepal_names<-as.matrix(mutate(data.frame(trint_mat[,1]), data.frame(signatures_sepal)))
print("sig sepal names matrix:")
dim(signatures_sepal_names)
head(signatures_sepal_names)

normalise_192_sigs<-function(signatures, tri_nt){
  new_sigs<-signatures[,2:ncol(signatures)]
  print(nrow(signatures))
  for (i in 1:nrow(signatures)){ #loop over every mutation type (ie 92x or 192 x)
    row<-signatures[i,]
    print(i)
    print(row[1])
    for (j in 1:length(tri_nt)){  #loop over every 3nt context
      if (row[1]==names(tri_nt)[j]) {
        print("match")
        for (m in 2:length(row)){
          new_sigs[i, m-1]<-as.numeric(as.numeric(row[m])/tri_nt[j])  #if match, then new signatures are divided
          print("result")
          print(as.numeric(row[m]))
          print(tri_nt[j])
          #print(new_sigs[i, m])
        }
      }
      else{print("no match")} #basicaly assusming i have sucessfgully added 3nt context to 1st col of signatures matrix
    }
  }
  new_sigs<-matrix(as.numeric(new_sigs), ncol=15)
  colnames(new_sigs)=colnames(signatures)[2:ncol(signatures)]
  return(new_sigs)
}


normalised_sigs_sepal<-normalise_192_sigs(signatures_sepal_names, genome_tri_nt_freqs)
normalised_sigs_sepal<-normalised_sigs_sepal[, 1:14]
print("signatures normalised")
head(normalised_sigs_sepal)

fit_res_sepal_normed<-fit_to_signatures(normalised_sigs_sepal, normed_mut_matrix_vk21_stranded)
print("signatures fitted")
head(fit_res_sepal_normed$contributions)

sepal_normed_contributions<-fit_res_sepal_normed$contribution
contribution_name=paste0(overall_name, "_sepl_normed_contributions_genome.csv")
write.csv(sepal_normed_contributions, contribution_name)

png_contribution_name=paste0(overall_name, "_sepl_normed_contributions_genome.png")
png(png_contribution_name)
plot_contribution(sepal_normed_contributions, coord_flip=FALSE, mode='absolute')
dev.off()

#then strict refitting
fit_res_normed_strict<-fit_to_signatures_strict(normalised_sigs_sepal,normed_mut_matrix_vk21_stranded, max_delta = 0.004)
print("strict refitting completed:")
head(fit_res_normed_strict)
strict_name=paste0(overall_name, "_sepl_normed_contributions_genome_strict.csv")
write.csv(fit_res_normed_strict$fit_res$contribution, file=strict_name )
#plot strit refitting
png_strict_contribution_name=paste0(overall_name, "_sepl_normed_contributions_genome_strict.png")
png(png_strict_contribution_name)
plot_contribution(fit_res_normed_strict$fit_res$contribution)
dev.off()
