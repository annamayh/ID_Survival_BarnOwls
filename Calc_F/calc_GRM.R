.libPaths(c("/work/FAC/FBM/DEE/jgoudet/barn_owl/ahewett/R", .libPaths())) #specify library cluster path

library(hierfstat)
library(gaston)

## script calculates a GRM and save it to the scratch 
## trailing args for inputfile, output file directory and name of file
args = commandArgs(trailingOnly = TRUE)
input_file = as.character(args[1]) 
scratch = as.character(args[2]) 
output_file_name = as.character(args[3]) 

# read in vcf
vcf_dat = read.VCF(input_file)
print("Finished reading in vcf, starting kinship matrix calculation ...")
dim(vcf_dat)
# calculate kinship matrix
kinship_mat=beta.dosage(vcf_dat)
print("Finished kinship matrix calculation, starting kinship 2 grm ...")
#convert kinship matrix to GRM
GRM=kinship2grm(kinship_mat)
## for off diagonals GRM = 2 * kinship, for diags GRM = 1 + F 

saveRDS(GRM,file=paste0(scratch, output_file_name,".RDS")) ##

## can also save the kinship matrix
saveRDS(kinship_mat,file=paste0(scratch, "Kinship_mat_AllSwiss.RDS")) ##

