.libPaths(c("/work/FAC/FBM/DEE/jgoudet/barn_owl/ahewett/R", .libPaths())) #specify library cluster path

## Set trailing arguments 
args = commandArgs(trailingOnly = TRUE)

scratch = as.character(args[1]) 
input_bed_folder = as.character(args[2]) 
output_filname = as.character(args[3]) 


library(hierfstat)
library(gaston)
library(parallel)
library(tidyverse)

## Calculating Funi for all chromosomes ##

## function to get Funi weighted (from JG teach - https://github.com/jgx65/JGTeach/blob/master/R/getFuniW.R )
## slight modification to also calculate and save the total heterozygosity for use when chromosomes are split.
get.funiwn<-function(dos){
  
  # Stop if object is not a bed.matrix (gaston class for genotype matrices)
  if(!class(dos)[[1]]=="bed.matrix") 
    stop("Argument must be of class bed.matrix. Exiting")
  
  # allele frequencies in the bed.matrix
  p <- dos@p
  
  # expected heterozygosity for each SNP
  het <- 2 * p * (1 - p)
  
  # Apply function to each individual (rows of genotype matrix)
  res <- apply(gaston::as.matrix(dos), 1, function(x) {
    
    # Find missing genotype positions
    nas <- which(is.na(x))
    
    if(length(nas) > 0){
      # Remove missing values from genotype x, allele freq p, and het
      xs   <- x[-nas]
      ps   <- p[-nas]
      hets <- het[-nas]
      
      # Compute F_uni numerator / denominator
      sum(xs^2 - (1+2*ps)*xs + 2*ps^2) / sum(hets)
      
    } else {
      # If no missing values, use full vectors
      sum(x^2 - (1+2*p)*x + 2*p^2) / sum(het)
    }
  })
  
  # Return per-individual F_uni and total heterozygosity (for use when scaffolds are seperated)
  return(list(
    Funi = unlist(res),
    het  = sum(het)
  ))
}




SuperScaffolds = read.table("./1_vcfs/GoodQuality_ss_minus22.txt", sep = ',')[[1]]


#create variables to populate
Funiw.t<-rep(0,3768) ### NOTE: WILL NEED TO CHANGE IF SAMPLE NUMBER CHANGES
shet<-0
fun_per_ss=list()


for(ss in SuperScaffolds){
  
  print(paste0("Starting super scaffold ", ss))
  
  vcf_file_name=paste0(input_bed_folder, "/All_swiss_Super-Scaffold_",ss,".vcf.gz")
  
  bed=read.vcf(vcf_file_name, convert.chr = FALSE)
  fun_per_ss[[ss]]=get.funiwn(bed) # cacl Funi per chr
  
  Funiw.t<-Funiw.t+fun_per_ss[[ss]]$Funi*fun_per_ss[[ss]]$het#cacl total funi cpmbined with all chr 
  shet<-shet+fun_per_ss[[ss]]$het
  
}

Funiw.t<-Funiw.t/shet

Funi_all_df=as.data.frame(Funiw.t)%>%
  rownames_to_column(var="RingId")




write.table(Funi_all_df,
            file= paste0(scratch, output_filname),
            row.names = F, col.names = T, quote = F, 
            sep = ",",na = "NA")
