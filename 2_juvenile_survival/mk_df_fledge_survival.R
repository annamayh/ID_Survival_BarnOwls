## creating df for fledging survival ##
library(tidyverse)
library(lubridate)

## reading in Dfs from database  
owl_birb=read.csv("Barn_owl_general/Data_base_dfs/06_2026_export/BarnOwls_Legacy_20260720162946_Bird.csv", header = T)%>% ## life hist info
  select(BirdId, RingId, Mark, HatchDate, HatchDateErrorMargin, DeathDate, DeathDateErrorMargin,
         PredictedDeathDate, PredictedDeathDateErrorMargin, FirstObservedDead, LastObservedAlive, 
         LatestBirdObservationDate, EarliestBirdObservationDate, BornClutchId, HatchClutchId, RaisedClutchId)

mes=read.csv("Barn_owl_general/Data_base_dfs/06_2026_export/BarnOwls_Legacy_20260720162946_BirdMeasurement.csv", header = T)%>% ## mesurements
  select(BirdId, RingId, ObservationDate, Mark, ClutchId, Mass, LeftTarsus, LeftWing)%>%
  mutate(ObservationDate = as.Date(ObservationDate, format = "%d/%m/%Y"))

############################################
## Calculate raised siblings and rank ####
############################################
#based on the assumption that if they were measured together then they were raised together 

mes_together=mes%>%
  select(-RingId, -Mark, -Mass, -LeftTarsus)%>%
  left_join(owl_birb, by = c('BirdId'), relationship = "many-to-many")%>%
  mutate(hatch_date = as.Date(HatchDate, format = "%d/%m/%Y"))%>%
  filter(year(hatch_date) == year(ObservationDate))%>%
  filter(year(hatch_date)>1990)%>%
  filter(!is.na(ClutchId))

# Make a bird-level table
# (one row per bird per clutch, rather than one row per measurement)
focal_birds = mes_together %>%
  distinct(BirdId,ClutchId,hatch_date)

eco_sib_count = focal_birds %>%
  left_join(
    mes_together %>%
      select(BirdId, ClutchId, ObservationDate, LeftWing),
    by = "ClutchId",
    relationship = "many-to-many",
    suffix = c("", "_other")) %>%
  mutate(
    ## counted as an eco sib if
    sibling_match = BirdId != BirdId_other & # isnt the focal bid
      ObservationDate >= (hatch_date - 14) & ## is observed 2 weeks before
      ObservationDate <= (hatch_date + 70)) %>% ## or 70 day after the hatch date
  group_by(BirdId, ClutchId, hatch_date) %>%
  summarise(
    n_eco_sibs = n_distinct(BirdId_other[sibling_match]),
    .groups = "drop")%>%
  ungroup()%>%
  ## estimating rank of chicks in the eco sibs
  group_by(ClutchId)%>%
  arrange(hatch_date, .by_group = TRUE) %>%
  mutate(sib_rank = dense_rank(hatch_date)) ## in case any sibs have the same hatch date they will be given the same rank

## for the ids that were cross fostered calculate the average number of sibs they had across the clutches
## and their average rank within the clutch
eco_sib_count_avg = eco_sib_count %>%
  group_by(BirdId) %>%
  summarise(
    ave_n_eco_sibs = mean(n_eco_sibs, na.rm = TRUE),
    n_clutches = n(),
    clutch_sib_counts = paste(n_eco_sibs, collapse = ", "),
    clutch_ids = paste(sort(unique(ClutchId)), collapse = "_"),
    ave_sib_rank = mean(sib_rank),
    .groups = "drop")


####################################
#### Calculating nestbox usage ###
####################################

nest=read.csv("Barn_owl_general/Data_base_dfs/06_2026_export/BarnOwls_Legacy_20260720162946_Clutch.csv")%>%
  select(Id, Season, Nestbox)%>%
  rename(ClutchId = Id)

first_last_nest = nest %>%
  group_by(Nestbox) %>%
  summarise(
    first_year = min(as.numeric(Season), na.rm = TRUE),## first year box was occupied
    last_year  = max(as.numeric(Season), na.rm = TRUE), ## last uear box was occupied
    est_yrs_active = last_year - first_year + 1, ## when no info on installation, removal and listed as not active then use estimated yrs active
    n = n(),
    .groups = "drop")%>%
  ungroup()

## calculating nestbox usage and grouping into high > low usage nextboxes 
box_use=read.csv("Barn_owl_general/Data_base_dfs/06_2026_export/BarnOwls_Legacy_20260720162946_Nestbox.csv")%>%
  left_join(first_last_nest, by = "Nestbox") %>%
  drop_na(n) %>% ## remove nestboxes that have never been used 
  mutate(
    InstallationDate = as.Date(InstallationDate, format = "%d/%m/%Y"),
    RemovalDate = as.Date(RemovalDate, format = "%d/%m/%Y"),
    # Calculate years nestbox is active
    yrs_active=case_when(
    !is.na(InstallationDate) & !is.na(RemovalDate)  ~ ceiling(as.numeric((RemovalDate - InstallationDate)/365)), # when installation and removal known calculate differece  
    !is.na(InstallationDate) & is.na(RemovalDate) & Active == 1 ~ ceiling(as.numeric((Sys.Date() - InstallationDate)/365)), # when installation known but no removal date and still recorded as active 
    !is.na(RemovalDate) & Active == 1 ~ ceiling(as.numeric((Sys.Date() - InstallationDate)/365)),
    is.na(RemovalDate) & Active == 1 & is.na(InstallationDate) ~ ceiling(as.numeric((as.numeric(format(Sys.Date(), "%Y")) - first_year))),
    
    TRUE ~ est_yrs_active), ## << if istalation info is missing use first and last yr nestbox was used 
    ## when no recorded nests n = 0
    n = case_when(
      is.na(n) ~ 0,
      TRUE ~ n))%>%
  
  filter(!(n==1 & yrs_active==1))%>% # removing nestboxes that only have 1 clutch 
  
  mutate(
    use_rate = n / yrs_active,
    nestbox_use_group = case_when(
      use_rate <= quantile(use_rate, 0.05, na.rm = TRUE) ~ "Very Low use",
      use_rate <= quantile(use_rate, 0.25, na.rm = TRUE) ~ "Low use",
      use_rate <  quantile(use_rate, 0.75, na.rm = TRUE) ~ "Medium use",
      use_rate <  quantile(use_rate, 0.95, na.rm = TRUE) ~ "High use",
      TRUE ~ "Very High use")
  )%>%
  select(Nestbox, nestbox_use_group, use_rate)


full_clutch=read.csv("Barn_owl_general/Data_base_dfs/06_2026_export/BarnOwls_Legacy_20260720162946_Clutch.csv")%>%
  ### for month and year ### when lay date is unknown use predicted 
  separate_wider_delim(LayingDate, delim = " ", names = c("lay_date",NA), too_few = "align_start", cols_remove = F)%>%
  separate_wider_delim(PredictedLayingDate, delim = " ", names = c("pred_lay_date",NA), too_few = "align_start", cols_remove = F)%>%
  mutate(taken_lay_date=case_when((is.na(lay_date)|lay_date=='') ~ as.Date(pred_lay_date, format = "%d/%m/%Y"),
                                  .default = as.Date(lay_date, format = "%d/%m/%Y")))%>%
  separate_wider_delim(taken_lay_date, delim = "-", names = c(NA,"Month",NA),cols_remove = F)%>%
  mutate(Month=as.numeric(Month))%>%
  select(Id, Season, Nestbox, MaleRing, FemaleRing, Month, 
         BornBirds, RaisedNestlingsEstimated, BornNestlingsEstimated, BornNestlingsObserved,
         CrossFostered, CrossFosteredPartial)%>%
  rename(ClutchId = Id)%>%
  left_join(box_use, by = c('Nestbox')) # joining with nestbox use info



################################
## CALULATE JUVENILE SURVIVAL ##
###############################
## converting things to usable dates 
survival_int=owl_birb%>%
  mutate(hatch_date = as.Date(HatchDate, format = "%d/%m/%Y"), #mutating dates to correct formatting
    death_date = as.Date(DeathDate, format = "%d/%m/%Y"),
    last_alive = as.Date(LastObservedAlive, format = "%d/%m/%Y"),
    age_at_death = death_date - hatch_date,
    age_missing = last_alive - hatch_date)%>%
  select(-HatchDate, -DeathDate, -LastObservedAlive) %>%# remove because have useful version now
  ## filter out ids not born in the study area (as wont have useful info)
  filter(!is.na(hatch_date))%>% 
  filter(HatchDateErrorMargin<183|is.na(HatchDateErrorMargin))## in the db these are ids that have an estimated hatch date (i.e. also not born in study area)

############################################################################
## 1. calculate last clutch visit based on measurements from siblings in clutch ##
############################################################################

## work out clutch visits based on measurements (which are individual based)
## and join them to clutch info
clutch_visits = survival_int %>%
  select(BirdId, RingId, hatch_date, RaisedClutchId) %>%
  left_join(mes, by = c('BirdId'), relationship = "many-to-many") %>%
  filter(year(ObservationDate) == year(hatch_date)) %>% ## filter observations to be the same year as birth
  select(RaisedClutchId, ObservationDate) %>%
  distinct()%>%
  drop_na()

## now we have a tibble with clutch ID and all the different visits
## time to link it to each individual to take the next visit AFTER the individual was last seen alive
calc_next_clutch_visit=survival_int%>%
  select(BirdId, RingId, hatch_date, last_alive, RaisedClutchId) %>%
  left_join(clutch_visits, by = "RaisedClutchId", relationship = "many-to-many")%>%
  group_by(BirdId, RaisedClutchId) %>%
  summarise(
    last_alive = first(last_alive), # to keep this column (summarise doesnt do this automtically)
    hatch_date = first(hatch_date),
    next_visit_date = {
      x <- ObservationDate[ObservationDate > last_alive] ## x = all observation dates after last alive
      if (length(x) == 0) NA ## if none exist then NA
      else min(x) ## if there are dates after the last alive then give the earliest (i.e. next visit)
    },
    .groups = "drop")%>%## now we have a table with ringID and the following visit date after the last alive
  ## calculate the predicted age at the following visit after it went missing
  mutate(predicted_age_at_next_visit=next_visit_date-hatch_date)%>%
  select(BirdId, predicted_age_at_next_visit)## just keeping the new variable we are interested in


############################
## 2. join to previous info
############################
survival_int2=survival_int%>%
  left_join(calc_next_clutch_visit)%>%
  unique()


################################################################################
### 3. Calculating known fledgling survival based on obs and records ##############
################################################################################
known_juve_surv=survival_int2%>%
  mutate( ## for context, clutches are visited ~twice: once when oldest is 30 days and second when oldest is 50 days 
    ## So for most ids this is actually survival >20 days - 60  
    fledge_survival=case_when(
    age_at_death<60 ~ 0, ## when death date is known to be before 60 days, fledge survival is 0
    age_at_death>60 & DeathDateErrorMargin==0 ~ 1, ## when age at death is after 60 days and no error in death date then survived 
    age_missing>=50 ~ 1,## when last alive is >50 days know they have probably survived the juvenile period (last visit to the clutch around this time)
    age_at_death<65 & DeathDateErrorMargin<14 ~ 0, ## in cases where death date is estimated but have been confirmed dead during the time in the nest then juvenile survial =0
    predicted_age_at_next_visit<=45 & age_missing <= 45 ~ 0, ## if went missing before 45 days and predicted age at the last visit was <45 then juvenile surv = 0, 
    predicted_age_at_next_visit>50 & age_missing > 45 ~ 1, ## if went missing after 40 days (but age at next visit was when it couldve fledged then juvenile survival = 1)
    TRUE ~ NA) ## any other cases = NA 
  )%>%
  filter(!is.na(BornClutchId)) # 

table(known_juve_surv$fledge_survival, useNA = "ifany")

##############################################################
### making into full df with inbreeding coeffs #######
###############################################################

metadata=read.table("New_owls_to_seq/Seq_SampleName_BirdId.txt", sep=',', header = T) 

new_FuniW=read.table("ID_surv/Calc_Fs/FuniW_allswiss_ReimpRP_goodSS_5_2026.txt", sep=',', header = T) %>%## updated with new re-imp ids
  filter(Funiw.t>-0.2)%>% ## probably migrant 
  left_join(metadata)


surv_merge_F=known_juve_surv%>%
  right_join(new_FuniW, by = c('BirdId'))%>%## join with inbreeding coeffs (not joining by ringId because unringed ids have no ringId)
  filter(!is.na(fledge_survival))%>% ## about 1000 unknown (likely born outside study area or visited clutch too late)
  rename(indv_Funi=Funiw.t, indiv_BirdId = BirdId, indiv_RingId=RingId.x)

ggplot(surv_merge_F, aes(x=indv_Funi, y=fledge_survival))+
  geom_point()

################################################################################
### Get mother and father (raised) inbreeding coeff and bring everything together ###
################################################################################
mum_dad_Fs_added_tidyup=surv_merge_F%>%
  ## nextbox usage and parental info
  left_join(full_clutch, by = c('RaisedClutchId' = 'ClutchId'))%>% # join by raised clutch to get info on parental inbreeding affects
  ## siblings 
  left_join(eco_sib_count_avg, by = c('indiv_BirdId' = 'BirdId' ))%>%
  # parent Fs
  left_join(new_FuniW, by = c('FemaleRing' = 'RingId'))%>%
  rename(mother_Funi=Funiw.t)%>%
  left_join(new_FuniW, by = c('MaleRing' = 'RingId'))%>%
  rename(father_Funi=Funiw.t)

################################################################################
################################################################################
## |||||| Final DF for all fledgling survival analysis #
################################################################################
################################################################################

# Includes : BirdId and RingId (some dont have a ring id), fledgling survival, individual inbreeding coeff (FuniW),
# Year and month of hatching, 
# Female ID, Male ID of the recorded raised clutch 
# mother and father inbreeding coefficient
# Nestbox use group - 5 groupings of usage over the years a nestbox was installed  
# Average number of siblings raised with (including cross fostered clutches) - defined as those that were measured in the same clutch within a certain time period


fledge_survival_df=mum_dad_Fs_added_tidyup%>%
  filter(n_clutches<3)%>% ## removing 16 ids that had more than 3 clutches (so only including those that were CF once)
  filter(ave_n_eco_sibs>2)%>% # realistic number of siblings 
  select(indiv_BirdId, indiv_RingId, fledge_survival, indv_Funi, Season, Month, 
         FemaleRing, MaleRing, mother_Funi, father_Funi, nestbox_use_group,
         ave_n_eco_sibs, ave_sib_rank, CrossFosteredPartial, CrossFostered,
         BornClutchId, HatchClutchId, RaisedClutchId)%>%
  unique()


  
#filter(CrossFostered==0|is.na(CrossFostered))%>%
#filter(CrossFosteredPartial==0|is.na(CrossFosteredPartial))%>%
#filter(BornClutchId==RaisedClutchId)%>% ## keeping ids that werent cross fostered themselves (around 1000 are remoed if we do this)


#### saving df ####
write.table(fledge_survival_df,
            file = "ID_surv/full_df_fledge_surv.txt",
            row.names = F, quote = F, sep = ",",na = "NA")





