## df including all the early life survival traits and covariates ##


setwd("/Users/ahewett1/Documents")## for now we'll ise the old school way

clutch=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Clutch.csv", header = T) ## clutch records
egg_df=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Egg.csv", header = T) ## egg measurments
owl_birb=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Bird.csv", header = T) ## life hist info
mes=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_BirdMeasurement.csv", header = T) ## mesurements
molt=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_BirdMoult.csv", header = T) ## moult

####################################################
## intermediate df for hatching success for sanity checks
####################################################
egg_hatching_success_int=clutch%>%
  select(Id, Season, LayingDate, LayingDateErrorMargin, PredictedLayingDate, PredictedLayingDateErrorMargin, BornEggs, BornAliveEggs, BornDeadEggs, BornUnobservedEggs, CrossFostered, CrossFosteredPartial,
         BornBirds,BornNestlingsEstimated,BornNestlingsObserved,BornFledglingsEstimated,BornFledglingsObserved,
         RaisedNestlingsEstimated, RaisedFledglingsEstimated, RaisedAdultsObserved)%>%
  ## creating variables for sanity check filters
  mutate(born_egg_mismatch=BornEggs-(BornAliveEggs+BornDeadEggs),
         born_nest_mismatch=BornBirds-BornNestlingsEstimated, ## no mismatches here 
         born_fledge_mismatch=BornBirds-BornFledglingsEstimated,  ## in some cases fledge and born dont match (usually because they died but might need extra sanity check if analysed)
         unoberved=BornEggs-BornUnobservedEggs, ## may come in useful? 0!=when all eggs are unobserved but not confirmed that column is good
         nest_raised_born_mismatch=BornNestlingsEstimated-RaisedNestlingsEstimated,# should be the same number as all CF removed
         nest_egg_mismatch=BornEggs-RaisedNestlingsEstimated,
         ### early life traits - perc hatched and made it to 
         perc_hatched=BornBirds/BornEggs,
         unhatched_eggs=BornEggs-BornBirds)%>% ## for perc fledged preferrable to go into measurements and pull out ids that werent measured after 30 days?
         
### for month and year ### when lay date is unknown use predicted 
         separate_wider_delim(LayingDate, delim = " ", names = c("lay_date",NA), too_few = "align_start", cols_remove = F)%>%
          separate_wider_delim(PredictedLayingDate, delim = " ", names = c("pred_lay_date",NA), too_few = "align_start", cols_remove = F)%>%
           mutate(taken_lay_date=case_when((is.na(lay_date)|lay_date=='') ~ as.Date(pred_lay_date, format = "%d/%m/%Y"),
                                           .default = as.Date(lay_date, format = "%d/%m/%Y")
                                           ))%>%
           separate_wider_delim(taken_lay_date, delim = "-", names = c("Year","Month",NA),cols_remove = F
         )%>%
  ## QC filters
  filter((CrossFostered==0|is.na(CrossFostered))& ## remove those that were cross fosters or partially CF
           (CrossFosteredPartial==0|is.na(CrossFosteredPartial))&## removing all CF = ~900 gone 
           Season!='2025'&Season!='Unknown'&## removing current year as season not fully over (and some errors)
           BornEggs!=0 & ## not sure why these are even here?
           BornUnobservedEggs<BornEggs ## this alone removes 600 clutches - for when no eggs are seen - only inferred from number of born ids
           )



####################
#### Mothers status ####
####################

## When mother age = known because she was born in the study area ##
mum_birth_yr=owl_birb%>%
  filter(RingId!='')%>%
  select(RingId, GrowthStageWhenRinged, HatchDate, RingDate)%>%
  mutate(HatchingDate=as.Date(HatchDate, format = "%d/%m/%Y"))%>%
  separate_wider_delim(HatchingDate, delim = "-", names = c("MotherBirthYear",NA,NA))%>%
  mutate(MotherBirthYear=as.numeric(MotherBirthYear))

## When age unknown estimate from molting - if any regrowth then individual is >1 year because individual looses feathers ##
mum_molt=molt%>%
  filter(RingId!='')%>%
  group_by(RingId, ObservationDate, MoultType)%>%
  summarise(n=n())%>%
  filter(MoultType=='Regrow')%>% ## only keep years when ids are listed as regrowing 
  mutate(over_1yr=case_when(
    MoultType=='Regrow'&n>0 ~ 'yes', 
    .default = "Unknown" ## should be none unknown
  ))%>%
  mutate(ObservationDate=as.Date(ObservationDate, format = "%d/%m/%Y"))%>%
  separate_wider_delim(ObservationDate, delim = "-", names = c("mum_obs_year",NA,NA))%>%
  ungroup()%>%
  select(RingId, mum_obs_year, over_1yr)

## when age is unknown estimated from growth stage when ringed 
owl_measured_mum_age=mes%>%
  select(RingId, ObservationDate, EstimatedGrowthStage)%>%
  mutate(ObservationDate=as.Date(ObservationDate, format = "%d/%m/%Y"))%>%
  separate_wider_delim(ObservationDate, delim = "-", names = c("mum_obs_year",NA,NA))%>%
  mutate(
    adult_age=str_extract(EstimatedGrowthStage, '\\d') # extracting the adult age estimated from EstimatedGrowthStage in format Adult (year 1)
  )%>%
  unique()

mother_age_clutch=clutch%>%
  select(Id, MaleRing, FemaleRing, Season)%>%
  mutate(Season=as.factor(Season))%>%
  filter(!is.na(Season))%>%
  filter(FemaleRing!="")%>%
  left_join(mum_birth_yr, by = c("FemaleRing"="RingId"), relationship = "many-to-many")%>%
  left_join(mum_molt, by = c("FemaleRing"="RingId", 'Season'='mum_obs_year'), relationship = "many-to-many")%>%
  left_join(owl_measured_mum_age, by = c("FemaleRing"="RingId", 'Season'='mum_obs_year'), relationship = "many-to-many")%>%
  
mutate(Season=as.integer(as.character(Season)))%>%
mutate(mother_age=Season-MotherBirthYear)%>% ## mother age is when we are certain 
  
mutate(mother_status=case_when(
    mother_age==1 ~ "Naive", # so if born the year before having clutch would be first year
    mother_age>1 ~ "Adult", 
    is.na(mother_age) & over_1yr == 'yes' ~ "Adult", # if not born in study area then use moult info
    is.na(mother_age) & over_1yr %in% c("Unknown", NA) & adult_age == 1 ~ "Naive", # if not born in study area and no moult then use adult estimated age
    is.na(mother_age) & over_1yr %in% c("Unknown", NA) & adult_age > 1 ~ "Adult", 
   TRUE ~ "Unknown"
  ))%>%
  select(Id, FemaleRing, MaleRing, mother_status)%>%
    unique()


length(which(mother_age_clutch$mother_status=="Unknown")) # 176 - managed to retrieve >500 more mother statuses from measurement files

table(mother_age_clutch$mother_status)

##########################
#### Egg measurements ####
##########################
egg_size_indiv=egg_df%>%
  select(BornClutchId, RaisedClutchId,Rank,EggStatus,Width,Length,WeightGrams)%>%
  filter(Width>100&Length>100)%>% #remove eggs less than 100mm (2000 records)
  filter(Length>Width) %>%# remove eggs where lenght is longer than width (probably recorded wrong)
  mutate(Length_corrected=0.1*Length,
         Width_corrected=0.1*Width,
         volume_cm3=(((pi/6)*(Length_corrected*(Width_corrected)^2)))/1000)%>%
  group_by(BornClutchId)%>%
  distinct(Rank, .keep_all = T)%>% ## keep one record per egg (first measurement), could take ave?
  ungroup()
## V = (pi/6) * LB^2
## where L = length and B = maximum bredth
## 'The Volume of an Egg' Preston et al. 1974

#### Average size of egg per clutch ####
# (Var between clutches confirmed to be larger than within clutches)
egg_size_ave_clutch=egg_size_indiv%>%
  group_by(BornClutchId)%>%
  drop_na(Rank, Width, Length)%>%
  distinct(Rank, .keep_all = T)%>% #only keeping one record per egg (or rank) .. could see how it changes if we keep everything?
  mutate(ave_width=mean(Width),
         ave_length=mean(Length),
         ave_mass=mean(WeightGrams), 
         ave_volume_cm3=mean(volume_cm3))%>%
  ungroup()%>%
  select(BornClutchId, ave_width, ave_length, ave_mass, ave_volume_cm3)%>%
  distinct(BornClutchId, .keep_all = T)


#################################
####  inbreeding coefficients ####
################################
FROH=read.table("Inbreeding_depression_owls/pheno_df/FHBD_512gen_goodQ_ss_only.txt", sep = ',') %>%
  select('V1', 'V39')%>% #only get genome-wide FROH (other cols are per chr FROH)
  rename(RingId=V1, FROH=V39) 

new_FuniW=read.table("ID_surv/Calc_Fs/FuniW_allswiss_ReimpRP_goodSS_5_2026.txt", sep=',', header = T) %>%## updated with new re-imp ids
  filter(Funiw.t>-0.2) ## probably migrant but strange 
##################################################################################################################################

######################################
#### putting everything together #####
######################################



## Egg size inbreeding depression ##
## Individual measurements of eggs ## 

egg_size_ID=egg_size_indiv%>%
  select(BornClutchId, Rank, Length_corrected, Width_corrected, volume_cm3)%>%
  left_join(mother_age_clutch, by = c('BornClutchId'='Id'), relationship = "many-to-many")%>% ## many eggs in one clutch so matches many 
  left_join(FROH, by = c('FemaleRing'='RingId'))%>% # joining to inbreeding coeffs of mother
  left_join(new_FuniW, by = c('FemaleRing'='RingId'))%>% 
  rename(mother_FROH= FROH, mother_FuniW= Funiw.t)%>% # renaming to mothers F
  left_join(FROH, by = c('MaleRing'='RingId'))%>% # joining to inbreeding coeffs of father
  left_join(new_FuniW, by = c('MaleRing'='RingId'))%>%  ##in some cases we have mother but not father so left join
  rename(father_FROH = FROH, father_FuniW = Funiw.t)%>%
  inner_join(egg_hatching_success_int, by = c('BornClutchId'='Id'))%>%## inner join because we have already removed CF clutches from int df
  
  mutate(Rank=as.numeric(Rank), ## making both numeric and then squaring because fits better
         Month=as.numeric(Month))%>%
  mutate(rank_sq=(Rank^2),
         month_sq=(Month^2))%>%
  select(BornClutchId, Rank, Length_corrected, Width_corrected, volume_cm3, mother_status, FemaleRing,
         mother_FROH, mother_FuniW, father_FROH,father_FuniW, BornEggs, Season, Month, rank_sq, month_sq)%>%
  drop_na(mother_FuniW, Rank, volume_cm3)%>% ## remove any cases where rank, volume and mother F not known
  ungroup()

length(which(is.na(egg_size_ID$mother_FROH))) ## 37 more mother ids added
length(which(is.na(egg_size_ID$father_FROH))) 
length(which(is.na(egg_size_ID$father_FuniW))) ## 40 more father ids added

 
#### saving df ####

write.table(egg_size_ID,
            file = "ID_surv/egg_size_indiv_ID.txt",
            row.names = F, quote = F, sep = ",",na = "NA")



#### Hatching success df #####

hatching_suc_df=egg_hatching_success_int%>%
  left_join(mother_age_clutch, by = c('Id'='Id'), relationship = "many-to-many")%>% ## many eggs in one clutch so matches many 
  left_join(FROH, by = c('FemaleRing'='RingId'))%>% # joining to inbreeding coeffs of mother
  left_join(new_FuniW, by = c('FemaleRing'='RingId'))%>% 
  rename(mother_FROH= FROH, mother_FuniW= Funiw.t)%>% # renaming to mothers F
  left_join(FROH, by = c('MaleRing'='RingId'))%>% # joining to inbreeding coeffs of father
  left_join(new_FuniW, by = c('MaleRing'='RingId'))%>%  ##in some cases we have mother but not father so left join
  rename(father_FROH = FROH, father_FuniW = Funiw.t)%>%
  mutate(Month=as.numeric(Month),
         month_sq=(Month^2))%>%
  select(Id, Season, Month, month_sq, mother_status, perc_hatched, BornEggs, BornBirds, unhatched_eggs,
         mother_FROH, mother_FuniW, father_FROH, father_FuniW)%>%
  drop_na(mother_FuniW)


#### saving df ####
write.table(hatching_suc_df,
            file = "ID_surv/egg_hatching_success.txt",
            row.names = F, quote = F, sep = ",",na = "NA")

