## checking GRM
library(hierfstat)
library(gaston)
library(ggridges)
library(tidyverse)
library(pedigreemm)
library(pedigree)
library(kinship2)


setwd('~/Documents')
grm=readRDS("ID_surv/pheno_dfs/GRM_AllSwiss_5_2026.RDS")
ped = readRDS("Barn_owl_general/Eco_Pedigree_05_2026.RDS") %>%
  filter(!is.na(RingId), # removing RindIds with no ring 
          RingId != "",
          RingId != ' ')
# replacing spaces with NAs 
ped[ped == ""] <- NA 
ped[ped == " "] <- NA 

# Extract only IDs present in GRM
ids_in = colnames(grm)## ids in grm 
pruned<-prunePed(ped, ids_in) # prune pedigree
ord<-orderPed(pruned) ## find order of pedigree
ped_ordered=pruned[order(ord),] # finally order the pedigree

ped_fixed=ped_ordered%>% # fix pedigree
  ## adding in fake parent values for ids that need them
  fixParents(dadid = ped_ordered$MaleRing, 
             momid = ped_ordered$FemaleRing, 
             id = ped_ordered$RingId, 
             sex = ped_ordered$Sex)%>%
  mutate(dadid = ifelse(dadid == "0", NA, dadid), ## for the dummy 'fixed' ids now need to give them NAs for parents 
          momid = ifelse(momid == "0", NA, momid))


ped_obj = kinship2::pedigree(dadid = ped_fixed$dadid, 
                   momid = ped_fixed$momid, 
                   id = ped_fixed$id, 
                  sex = ped_fixed$sex)

## CALCULATUNG KINSHIP MATRIX FROM PED
kin_mat=kinship2::kinship(ped_obj)

## now filtering to compare Kinship to GRM

common_ids = intersect(rownames(kin_mat), rownames(grm))
# subset and reorder both matrices identically
kinship_filt = kin_mat[common_ids, common_ids]
kinship_mat=kinship_filt*2
GRM = grm[common_ids, common_ids]

## check for large differences between kinship and GRM
D = GRM - kinship_mat

## read in clutch info

clutch=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Bird.csv", header = T)%>%
  select(RingId, BornClutchId)

po_pairs <- ped_fixed %>%
  select(id, dadid, momid) %>%
  tidyr::pivot_longer(cols = c(dadid, momid),
                      names_to = "parent_type",
                      values_to = "parent") %>%
  filter(!is.na(parent)) %>%
  filter(parent %in% rownames(GRM), id %in% rownames(GRM))%>%
  left_join(clutch, by = c('id'='RingId'), relationship = "many-to-many")
  

po_pairs$grm <- mapply(function(i, j) {
  GRM[i, j]}, po_pairs$id, po_pairs$parent)

po_pairs1 = po_pairs %>%
  mutate(expected = 0.5,
        deviation = grm - expected)%>%
  filter((grm >= 0.2 & grm <= 0.35) |
      (grm >= 0.65 & grm <= 0.8)) %>%
  arrange(desc(abs(deviation)))


problem_clutches = po_pairs1%>%
  group_by(BornClutchId)%>%
  summarise(
    n_chicks = n())%>%
  filter(n_chicks>3)
problem_clutches
# A tibble: 9 × 2
# BornClutchId n_chicks
# <int>    <int>
# 1         1260        6
# 2         1308        4
# 3         1401        8
# 4         1552       10
# 5         1705        6
# 6         1712        4
# 7         1787       10
# 8         1971        4
# 9         2221        7

po_pairs1[po_pairs1$BornClutchId==1260,] ## all slightly higher than expected but not worrying ~0.7
po_pairs1[po_pairs1$BornClutchId==1308,]## all much lower .. but all with mum ? maybe auntie flagged before
po_pairs1[po_pairs1$BornClutchId==1401,] ## all much higher not too worrying ~0.7
po_pairs1[po_pairs1$BornClutchId==1552,] ## again all higher ~0.7
po_pairs1[po_pairs1$BornClutchId==1705,] ## <<<<< ISSUE parents = M032181 ; M022904 some chicks higher some chicks lower 
po_pairs1[po_pairs1$BornClutchId==1712,] ## all lower than expected and all with dadid 
po_pairs1[po_pairs1$BornClutchId==1787,] ## <<<<< ISSUE parents M027970 ; M027966 (OG problem clutch)
po_pairs1[po_pairs1$BornClutchId==1971,] ## all slightly higher - not worrying
po_pairs1[po_pairs1$BornClutchId==2221,] ## all higher ~0.7


###########################################
new_FuniW=read.table("ID_surv/Calc_Fs/FuniW_allswiss_ReimpRP_goodSS_5_2026.txt", sep=',', header = T) %>%## updated with new re-imp ids
filter(Funiw.t>-0.2) ## probably migrant but strange 

inb_FROH=read.table("Inbreeding_depression_owls/pheno_df/FHBD_512gen_goodQ_ss_only.txt",  sep=',')%>%
  select('V1', 'V39')%>% #only get genome-wide FROH (other cols are per chr FROH)
  rename(RingId=V1, FROH=V39) 


### checking two problem clutches 
parents_and_offspring_1787=c('M038423','M038424','M038425','M038426','M038427','M038442'
                        ,'M027966','M027970' )

grm_sub=grm[parents_and_offspring_1787, parents_and_offspring_1787]
grm_sub

new_FuniW%>%
  filter(RingId %in% c(parents_and_offspring_1787 ))
inb_FROH%>%
  filter(RingId %in% c(parents_and_offspring_1787 ))

## clutch 
parents_and_offspring_1705=c('M037799','M037797','M037798','M038166'
                             ,'M032181','M022904' )

grm_sub=grm[parents_and_offspring_1705, parents_and_offspring_1705]
grm_sub

new_FuniW%>%
  filter(RingId %in% c(parents_and_offspring_1705 ))
inb_FROH%>%
  filter(RingId %in% c(parents_and_offspring_1705 ))
## M037798 Funi is literally double FROH ?? 

## check if these clutches are somehow related

parents=c('M027966','M027970',## parents from 1787 (OG problem clutch)
          'M032181','M022904' ) ## parents from 1705 M022904 is ~0.15 related to the other 2 parents
## both parent pairs are related by 0.5 M032181 and M022904 are not siblings 
grm[parents, parents]

chicks_wopp_parents1=c('M038423','M038424','M038425','M038426','M038427','M038442',
                       'M032181','M022904')
grm[chicks_wopp_parents1, chicks_wopp_parents1]

chicks_wopp_parents2=c('M037799','M037797','M037798','M038166',
                       'M027966','M027970')
grm[chicks_wopp_parents2, chicks_wopp_parents2]

################################################################################

## Checking if issue is with the survival vs 3k 
seq_round = new_FuniW %>%
  mutate(Seq_round = if_else(
      RingId %in% inb_FROH$RingId,
      "3k",
      "Survival")) %>%
  select(RingId, Seq_round)

pairs_seq_round=seq_round%>%
  right_join(po_pairs, by = c('RingId'='id'))%>%
  mutate(expected = 0.5,
         deviation = grm - expected)

ggplot(pairs_seq_round, aes(x=Seq_round, y=deviation))+
  geom_boxplot()+
  theme_bw()+
  theme(text=element_text(size=13))+
  labs(y='Devation from expected value', title = 'Devation of GRM value from expected for parent offspring pairs')

### now looking at general patterns

# convert matrix to long format
D_df <- as.data.frame(as.table(D))
colnames(D_df) <- c("id1", "id2", "deviation")

# remove duplicate pairs + self comparisons
D_all <- D_df %>%
  ## attach seq round info
  left_join(seq_round, by = c("id1" = "RingId")) %>%
  rename(seq1 = Seq_round) %>%
  left_join(seq_round, by = c("id2" = "RingId")) %>%
  rename(seq2 = Seq_round)%>%
# define pair category
  mutate(pair_type = case_when(
      seq1 == "3k" & seq2 == "3k" ~ "3k-3k",
      seq1 == "Survival" & seq2 == "Survival" ~ "Survival-Survival",
      TRUE ~ "Survival-3k"))
 
ggplot(D_all, aes(x = pair_type, y = deviation)) +
  geom_boxplot(width = 0.15) +
  theme_bw()+
  theme(text=element_text(size=13))

p_o_groups=D_all%>%
  left_join(clutch, by = c('RingId'='id'), relationship = "many-to-many")

### comparing within clutch 
############################

clutch_members <- po_pairs %>%
  select(id, BornClutchId) %>%
  distinct() %>%
  left_join(seq_round, by = c("id" = "RingId"))

clutch_seq <- clutch_members %>%
  group_by(BornClutchId) %>%
  summarise(
    n_3k = sum(Seq_round == "3k", na.rm = TRUE),
    n_survival = sum(Seq_round == "Survival", na.rm = TRUE),
    n_total = n(),
    
    clutch_type = case_when(
      n_3k == n_total ~ "all_3k",
      n_survival == n_total ~ "all_survival",
      TRUE ~ "mixed"
    ),
    
    .groups = "drop"
  )


D_clutch <- D_all %>%
  left_join(clutch_members %>%
      select(id, BornClutchId),
    by = c("id1" = "id")
  ) %>%
  rename(clutch1 = BornClutchId) %>%
  
  left_join(clutch_members %>%
      select(id, BornClutchId),
    by = c("id2" = "id")) %>%
  rename(clutch2 = BornClutchId)
## keep within clutch comparisons 
D_clutch_filt <- D_clutch %>%
  filter(clutch1 == clutch2,
         id1!=id2)%>%
  left_join(clutch_seq,
            by = c("clutch1" = "BornClutchId"))


ggplot(D_clutch_filt, aes(x = clutch_type, y = deviation)) +
  geom_boxplot(width = 0.15) +
  theme_bw()+
  theme(text=element_text(size=13))


D_clutch_filt%>%
  filter(clutch_type=='mixed')%>%
  ggplot(aes(x=clutch1, y=deviation, colour=pair_type))+
  geom_point()+
  theme_bw()+
  labs(title = 'For all mixed clutches what is the deviation of the comparison\n between individuals within one clutch')


D_clutch_filt%>%
  filter(clutch_type=='all_survival')%>%
  ggplot(aes(x=clutch1, y=deviation, colour=pair_type))+
  geom_point()

comp=D_clutch_filt%>%
  filter(clutch_type=='all_survival',
         pair_type=='Survival-Survival')

comp%>%
  ggplot(aes(x=clutch1, y=deviation, colour=n_survival))+
  geom_point()

### and comparing to if parents were sequenced before
#######################################################

parent_seq_round = ped_fixed %>%
  select(id, dadid, momid) %>%
  left_join(
    seq_round,
    by = c("dadid" = "RingId")) %>%
  rename(dad_seq = Seq_round) %>%
  left_join(seq_round,
    by = c("momid" = "RingId")) %>%
  rename(mom_seq = Seq_round)%>%
  mutate(parent_group = case_when(
      dad_seq == "3k" &
      mom_seq == "3k" ~ "parents_3k",
      dad_seq == "Survival" &
      mom_seq == "Survival" ~ "parents_survival",
      TRUE ~ "mixed_parents"))

#summary(grm)
## general mean relatedness per id
diag(grm) <- NA #removing inbreeding coeffs
mean_rel=as.data.frame(colMeans(grm, na.rm = T))
max(mean_rel) ## M031623
min(mean_rel) ## M005214
ggplot(mean_rel, aes(`colMeans(grm, na.rm = T)`))+
  geom_histogram(bins = 100)+
  labs(title = 'Mean relatedness per individual')

#plot(grm)

# keep only upper triangle
grm_upper <- grm
grm_upper[lower.tri(grm_upper, diag = TRUE)] <- NA

top_idx <- order(grm_upper, decreasing = TRUE, na.last = NA)[1:110]
top_pairs <- arrayInd(top_idx, dim(grm_upper))

(highly_related=data.frame(ind1 = rownames(grm_upper)[top_pairs[,1]],
            ind2 = colnames(grm_upper)[top_pairs[,2]],
              relatedness = grm_upper[top_idx]))

## see if its the same repeat offenders that are highly related - 37 unique ids out of 100
relatedids=append(highly_related$ind1, highly_related$ind2)%>%
  unique()
relatedids

## all relatedness values plot
rel_values <- grm[upper.tri(grm)]
rel_values <- rel_values[!is.na(rel_values)]

df <- data.frame(relatedness = rel_values)

ggplot(df, aes(x = relatedness)) +
  geom_histogram(bins = 100) +
  theme_minimal() +
  labs(
    title = "Distribution of genomic relatedness",
    x = "Relatedness",
    y = "Frequency")


df%>%
  filter(relatedness>0.4)%>%
ggplot(aes(x = relatedness)) +
  geom_histogram(bins = 100) +
  theme_minimal() +
  labs(
    title = "Distribution of genomic relatedness",
    x = "Relatedness",
    y = "Frequency"
  )+
 # geom_vline(xintercept = 0.25)+
  geom_vline(xintercept = 0.5)



## check against coverage 

cov=read.table("../Downloads/3kowls_stats.txt")%>%
  rowid_to_column()

cov_rel=mean_rel%>%
  rownames_to_column(var = 'RingId')%>%
  left_join(cov, by = c('RingId'='New_name'))


seq_round_Fs = new_FuniW %>%
  mutate(Seq_round = if_else(
    RingId %in% inb_FROH$RingId,
    "3k",
    "Survival"))

ggplot(seq_round_Fs, aes(x=Seq_round, y=Funiw.t)) +
  geom_boxplot()
