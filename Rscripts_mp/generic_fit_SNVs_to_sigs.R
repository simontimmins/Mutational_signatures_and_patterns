#Reads in VCFs, counts 96 context mutation types and outputs mutational matrix as a CSV snd a plot, then fits to COSMIC SMV signatures (without normalisation)
#then fits to germline SNV signautres from https://doi.org/10.1126/science.aba7408 (Seplyarskiy et al 2021)

ref_genome<-"BSgenome.Hsapiens.UCSC.hg38.masked"

library(tidyverse, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(BSgenome, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(MutationalPatterns, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library(VariantAnnotation, lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('Biostrings', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library('rtracklayer', lib="/exports/igmm/eddie/semple-lab/stimmins/R")
library("BSgenome.Hsapiens.UCSC.hg38.masked", lib = "/exports/igmm/eddie/semple-lab/stimmins/R")

args = commandArgs(trailingOnly=TRUE)

SNVs_path=args[1] #SNV VCF to be fitted
tissue_name=args[2] #tissue of ATAC-seq overlapping with SNVs
snv_name=args[3]#probably just chr we are analysing
results_dir=args[4]
png_dir=args[5]
gl_sigs=args[6] #CSV file of mutational signatures derived from germline mutation (Seplyarskiy et al 2021)



print("SNVs path:")
print(SNVs_path)

print("Tissue Name:")
print(tissue_name)

print("SNV Name")
print(snv_name)

overall_name=paste0(tissue_name, "_", snv_name, "_SNVs")

snvs<-read_vcfs_as_granges(SNVs_path, "overall_name", ref_genome)
print("SNV Granges:")
print(head(snvs))


mut_mat <- mut_matrix(vcf_list = snvs, ref_genome = ref_genome)

print('Mutational Matrix:')
print(head(mut_mat))

mut_mat_name<-paste0(results_dir, overall_name, "_mut_mat.csv")


#generate and output mutational matrix as CSV and as plot:

write.csv(mut_mat, mut_mat_name)
mut_mat_plot_name <- paste0(png_dir, overall_name, 'non-normalised_96_matrix.png')
png(mut_mat_plot_name)
plot_96_profile(mut_mat)
dev.off()


signatures_GRCh38 = get_known_signatures(genome = "GRCh38")

print('COSMIC SNV signatures:')
print(head(signatures_GRCh38))

fit_res_no_norm<-fit_to_signatures(mut_mat, signatures_GRCh38)
fit_res_name=paste0(results_dir, overall_name, "non_normed_fit_res.csv")
print("fit_res non strict done")
write.csv(fit_res_no_norm$contribution, fit_res_name)

png_name_cont=paste0(png_dir, overall_name, "_COSMIC_sigs_contribution.png")
png(png_name_cont)
plot_contribution(fit_res_no_norm$contribution,
  coord_flip = FALSE,
  mode = "absolute"
)
dev.off()
print("contribution plotted")

#png_name_recon=paste0(png_dir,overall_name, "COSMIC_sigs_reconstructed.png")
#png(png_name_recon)
#plot_original_vs_reconstructed(mut_matrix, fit_res_no_norm$reconstructed,
#  y_intercept = 0.95)
#dev.off()

#fit_res_non_normed_strict<-fit_to_signatures_strict(mut_mat, signatures_GRCh38, max_delta = 0.004) #returns a list of figs and fits
#print("strict fitting completed")
#nb may need to play about to find good value for delta
#delta is difference between cosine similairites of reconstruuted and data befiore and after removing a signature- max delta is cutoff after which we stop removing signatures from the model; i.e. greater max delta, fewer signatures but less close fit to the data.

#strict_name=paste0(results_dir, overall_name, "_COSMIC_sigs_contribution_strict.csv")
#write.csv(fit_res_non_normed_strict$fit_res$contribution, file=strict_name )
#print("strict fit written to file")

#strict_png_name=paste0(png_dir, overall_name, "_COSMIC_sigs_contribution_strict.png")
#png(strict_png_name)
#plot_contribution(fit_res_non_normed_strict$fit_res$contribution,
#coord_flip = FALSE,
#mode = "absolute"
#)
#dev.off()

# ~~~~~ Germline Derived Mutational Signatures ~~~~~#


#get germline mutational signatutes from https://doi.org/10.1126/science.aba7408
options(scipen=999)
signatures_gl<-read.csv(gl_sigs, header=TRUE)

rownames(signatures_gl)=NULL
signatures_gl<-as.matrix(signatures_gl)

print('Germline Mutational Signatures:')
print(head(signatures_gl))
#get SNVs from input into stranded context: 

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

#use the above functions to get stranded mutational matrix for the SNV input:

make_context<-function(string){
  alt=str_sub(string,5,5)
  orig_context=str_c(str_sub(string, 1,1),str_sub(string, 3,3),str_sub(string, 7,7))
  mut_context=str_c(orig_context, "_", alt)
  return(mut_context)
}

mut_mat_stranded<-mut_matrix_stranded_smt(snvs, ref_genome)
print("stranded mut matrix made:")
head(mut_mat_stranded)

#below function makes format of mutation type names consistent:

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

mut_mat_stranded_nonorm<-mut_mat_stranded

print('Strings function NOT ]]
applied:')
print(head(mut_mat_stranded_nonorm))


print('class of signatures gl')
print(class(signatures_gl))
print(str(signatures_gl))

print('Dimensions of signatures gl:')
print(dim(signatures_gl))

print('Dimensions of signatures gl 1:')
print(dim(signatures_gl[1]))

#signatures_gl <-as.numeric(signatures_gl, ncol=dim(signatures_gl[2]))

#print('numeric signatures')
#print(head(signatures_gl))
print('Dimensions of signatures gl:')
print(dim(signatures_gl))

print('str and class of cosmic sigs:')
print(str(signatures_GRCh38))
print(class(signatures_GRCh38))
print(dim(signatures_GRCh38))

fit_res_gl<-fit_to_signatures(signatures_gl, mut_mat_stranded_nonorm)
print("signatures fitted")
head(fit_res_gl$contributions)

gl_contributions<-t(fit_res_gl$contribution)
contribution_name=paste0(results_dir, overall_name, "_gl_contributions.csv")
write.csv(gl_contributions, contribution_name)

png_contribution_name=paste0(png_dir, overall_name, "_gl_normed_contributions.png")
png(png_contribution_name)
plot_contribution(gl_contributions, coord_flip=FALSE, mode='absolute')
dev.off()

#then strict refitting
#fit_res_strict<-fit_to_signatures_strict(signatures_gl, mut_mat_stranded_nonorm, max_delta = 0.004)
#print("strict refitting completed:")
#head(fit_res_normed_strict)
#strict_name=paste0(results_dir, overall_name, "_gl_contributions_strict.csv")
#write.csv(fit_res_normed_strict$fit_res$contribution, file=strict_name )
#plot strit refitting
#png_strict_contribution_name=paste0(png_dir, overall_name, "_gl_contributions_strict.png")
#png(png_strict_contribution_name)
#plot_contribution(fit_res_normed_strict$fit_res$contribution)
#dev.off()
