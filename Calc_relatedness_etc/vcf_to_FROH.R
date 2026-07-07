.libPaths(c("/work/FAC/FBM/DEE/jgoudet/barn_owl/ahewett/R", .libPaths())) #specify library cluster path

library(tools)
library(dplyr)
library(tibble)
library(RZooRoH)

args <- commandArgs(trailingOnly = TRUE)
## define trailing args
main_dir=args[1] # directory with vcf files 
output_dir=args[2] #output directory

all_chrs_file=args[3] # file containing all individuals and all scaffolds in vcf format

# main_dir="/work/FAC/FBM/DEE/jgoudet/barn_owl/Common/3000owls/6_TECHNICAL/2.Inbreeding/0.data"
# all_chrs_file="STITCH_random_50_n22_GT_dos.tab"
# temp_dir="/work/FAC/FBM/DEE/jgoudet/barn_owl/Common/3000owls/6_TECHNICAL/2.Inbreeding/0.data/per_ss_STITCH_random_50_n22/"
# output_dir=paste0(main_dir, "/FROHs") # for now write in the same dir

all_chrs_file_name=tools::file_path_sans_ext(basename(all_chrs_file))


# read in full GT file with all chrs 
full_gt_file=read.table(paste0(main_dir,"/",all_chrs_file), 
                        header = F)
#get list of chrs
chrs <- unique(as.character(full_gt_file[, 1]))

list_Fs=list()#creating list to populate with inbreeding coeffs
list_snps=list()# list to populate with number of snps
list_Fs_512=list()

for (chr in (1:length(chrs))){
    
      focal_chr=chrs[chr]
      
      # read phased vcf in
      ss_file = zoodata(genofile = paste0(temp_dir,"/tmp_",all_chrs_file_name,"_",focal_chr, ".tab"),
                         zformat = 'vcf', min_maf = 0.01)

      
      ## basic model with 10 classes + 1 non-HBD class
      basic_mod = zoomodel()
      # running model
      ROH_per_ss=zoorun(basic_mod, ss_file)
      
      print(paste("Model finished running for: ",focal_chr))
      
      #saving model output for each chr to allow plotting or other things later
      saveRDS(ROH_per_ss, 
              file = paste0(temp_dir,"/model_save_",all_chrs_file_name,"_",focal_chr,".RDS"))
      
      # 1-non-HBD class to get FROH for this chr 
      list_Fs[[chr]]=1-ROH_per_ss@realized[,11]
      # FROH with first 9 classes (T=512)
      list_Fs_512[[chr]]=rowSums(ROH_per_ss@realized[,1:9])
      #also get the number of SNPs per chr 
      list_snps[[chr]]=ss_file@nsnps

}


#unlist number of snps per chr
snpN=list_snps%>%
  unlist()

# get ring ids (note: this just uses the last loaded scaffold)
RingId = ss_file@sampleids

# unlist and create dataframe of all FROH per ss and calculates genomewide FROH weighted by number of snps
FROH=list_Fs%>%
  bind_cols() %>% # unlists all ss FROHs 
  rowwise() %>% # treating each line seperatly 
  mutate(FROH = weighted.mean(c_across(everything()), w = snpN)) %>% #calculating average weighted by number of snps
  ungroup()%>%
  select(FROH)
## same for FROH 512 (full non-HBD was weirdly high?)
FROH_512=list_Fs_512%>%
  bind_cols() %>% # unlists all ss FROHs 
  rowwise() %>% # treating each line seperatly 
  mutate(FROH_512 = weighted.mean(c_across(everything()), w = snpN))%>%
  ungroup()%>%
  select(FROH_512)


ss_Fs_df <- bind_cols(RingId=RingId, FROH, FROH_512)  

write.table(ss_Fs_df,
            file=paste0(output_dir, "/FROH_",all_chrs_file_name,".txt"),
            row.names = T, col.names = FALSE, quote = F, 
            sep = ",",na = "NA")
