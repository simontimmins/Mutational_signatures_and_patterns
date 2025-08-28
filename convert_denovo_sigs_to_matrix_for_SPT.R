args = commandArgs(trailingOnly=TRUE)
denovo_sigs_path = "denovo_indel_sigs_chr1.csv"#args[1]
denovo_sigs=read.csv(denovo_sigs_path)
rownames(denovo_sigs) = denovo_sigs$X
denovo_sigs = denovo_sigs[,-1]
colnames(denovo_sigs)
divide<-function(x){
  sum = sum(x)
  x/sum
}
denovo_matrix<-apply(denovo_sigs, 2, FUN=divide)
denovo_matrix<-data.frame(rownames(data.frame(denovo_sigs)), data.frame(denovo_matrix))
colnames(denovo_matrix)[1]="Mutation Type"
no_sigs = length(colnames(denovo_sigs))
for (i in 2:11){
  print(i)
  print(i-1)
  output_name=paste0( i-1, "_denovo_matrix.txt")
  print(output_name)
  head(denovo_matrix[,c(1,i)])
  write.table(denovo_matrix[,c(1,i)], file=output_name, sep="\t",row.names = FALSE,col.names = TRUE)
}
