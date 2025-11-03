## Hatching success and egg number ID ##


setwd("/Users/ahewett1/Documents")## for now we'll ise the old school way

clutch=read.csv("Barn_owl_general/Data_base_dfs/BarnOwls_Legacy_20251027183944_Clutch.csv", header = T)

egg_hatching_success=clutch%>%
  select(Id, Season, BornEggs, BornAliveEggs, BornDeadEggs, BornUnobservedEggs, CrossFostered, CrossFosteredPartial,
         BornBirds,BornNestlingsEstimated,BornNestlingsObserved,BornFledglingsEstimated,BornFledglingsObserved)%>%
  mutate(born_egg_mismatch=BornEggs-(BornAliveEggs+BornDeadEggs),## creating variables for sanity check filters
         born_nest_mismatch=BornBirds-BornNestlingsEstimated, ## no mismatches here 
         born_fledge_mismatch=BornBirds-BornFledglingsEstimated,  ## in some cases fledge and born dont match (usually because they died but might need extra sanity check if analysed)
         eggsVnest_mismatch=BornEggs-BornBirds,
         unoberved=BornEggs-BornUnobservedEggs, ## may come in useful? 0!=when all eggs are unobserved but not confirmed that column is good
         perc_hatched=BornBirds/BornEggs)%>%
  filter((CrossFostered==0|is.na(CrossFostered))& ## remove those that were cross fosters or partially CF
           (CrossFosteredPartial==0|is.na(CrossFosteredPartial)))## removing all CF = ~900 gone 

## find mothers age when she had the clutch
clutch_info=clutch%>%
  select(Id, MaleRing, FemaleRing, Season, BornEggs)%>%
  mutate(Season=as.factor(Season))

owl_birb=read.csv("Barn_owl_general/Data_base_dfs/BarnOwls_Legacy_20251027183944_Bird.csv", header = T)%>%
  select(RingId, GrowthStageWhenRinged, HatchDate, RingDate)%>%
  mutate(HatchingDate=as.Date(HatchDate, format = "%d/%m/%Y"))%>%
  separate_wider_delim(HatchingDate, delim = "-", names = c("MotherBirthYear",NA,NA))%>%
  mutate(MotherBirthYear=as.numeric(MotherBirthYear))

mother_age_clutch=clutch_info%>%
  filter(!is.na(Season))%>%
  mutate(Season=as.integer(as.character(Season)))%>%
  filter(FemaleRing!="")%>%
  left_join(owl_birb, by = c("FemaleRing"="RingId"), relationship = "many-to-many")%>%
  mutate(mother_age=Season-MotherBirthYear)%>%
  mutate(mother_status=case_when(
    mother_age==1 ~ "Naive",
    mother_age>1 ~ "Adult", 
    is.na(mother_age) ~ "Unknown"
  ))%>%
  select(Id, MaleRing, FemaleRing, Season, mother_status, BornEggs)%>%
  mutate(Season=as.factor(Season))

#################################
###  inbreeding coefficients ###
################################
inb=read.table("Inbreeding_depression_owls/pheno_df/FHBD_512gen_goodQ_ss_only.txt", sep = ',') %>%
  select('V1', 'V39')%>% #only get genome-wide FROH (other cols are per chr FROH)
  rename(RingId=V1, FROH=V39) 

inb_FuniW=read.table("Inbreeding_depression_owls/pheno_df/FuniW_goodQ_ss_only.txt", sep=',')%>%
  rename(RingId=V1, FuniW=V2) 

## merge into one df ##

clutch_full_parents=left_join(egg_hatching_success, mother_age_clutch, by = c("Id"="Id", 'Season'), relationship = "many-to-many")

full_hatching_success_df_wF=clutch_full_parents%>%
  right_join(inb, by = c('FemaleRing'='RingId'))%>%
  right_join(inb_FuniW, by = c('FemaleRing'='RingId'))%>%
  rename(mother_FROH= FROH, mother_FuniW= FuniW)%>%
  #mutate(Month=as.numeric(Month))%>%
  left_join(inb, by = c('MaleRing'='RingId'))%>%
  left_join(inb_FuniW, by = c('MaleRing'='RingId'))%>%  ##in some cases we have mother but not father 
  rename(father_FROH = FROH, father_FuniW = FuniW)#%>%
  #mutate(month_sq=(Month^2))



mod1=glmmTMB(perc_hatched ~ mother_FROH + BornEggs.x + (1|Season) , data = full_hatching_success_df_wF, 
                 family = ordbeta)
summary(mod1) #



## number of eggs 
hist(full_hatching_success_df_wF$BornEggs.x)

mod2=glmmTMB(BornEggs.x ~ mother_FROH + mother_status + (1|Season) , data = full_hatching_success_df_wF, 
             family = poisson())
summary(mod2) #1745.2


mod2.1=glmmTMB(BornEggs.x ~ mother_FuniW + mother_status + (1|Season) , data = full_hatching_success_df_wF, 
             family = poisson())
summary(mod2.1) #1745.2




mod2.2=glmmTMB(BornAliveEggs ~ mother_FROH + mother_status + (1|Season) , data = full_hatching_success_df_wF, 
               family = poisson())
summary(mod2.2) 


mod2.3=glmmTMB(BornDeadEggs ~ mother_FROH + mother_status + (1|Season) , data = full_hatching_success_df_wF, 
               family = poisson())
summary(mod2.3) 


mod2.4=glmmTMB(BornBirds ~ mother_FROH + mother_status + (1|Season) , data = full_hatching_success_df_wF, 
               family = poisson())
summary(mod2.4) 
