## creating df for fledging survival ##
library(tidyverse)
library(lubridate)

## reading in Dfs from database and calculated inbreeding coeffs 
owl_birb=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Bird.csv", header = T)%>% ## life hist info
  select(BirdId, RingId, Mark, HatchDate, HatchDateErrorMargin, DeathDate, DeathDateErrorMargin,
         PredictedDeathDate, PredictedDeathDateErrorMargin, FirstObservedDead, LastObservedAlive, LatestBirdObservationDate, EarliestBirdObservationDate, BornClutchId, RaisedClutchId)
mes=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_BirdMeasurement.csv", header = T)%>% ## mesurements
  select(BirdId, RingId, ObservationDate, Mark, ClutchId, Mass, LeftTarsus, LeftWing)%>%
  mutate(ObservationDate = as.Date(ObservationDate, format = "%d/%m/%Y"))

nest=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Clutch.csv")%>%
  select(Id, Season, Nestbox)%>%
  rename(ClutchId = Id)

new_FuniW=read.table("ID_surv/Calc_Fs/FuniW_allswiss_ReimpRP_goodSS_5_2026.txt", sep=',', header = T) %>%## updated with new re-imp ids
  filter(Funiw.t>-0.2) ## probably migrant but strange 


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
## calculate last clutch visit based on measurements from siblings in clutch ##
############################################################################

## work out clutch visits based on measurements (which are individual based)
## and join them to clutch info
clutch_visits = survival_int %>%
  select(BirdId, RingId, hatch_date, RaisedClutchId) %>%
  left_join(mes, by = c('BirdId', 'RingId'), relationship = "many-to-many") %>%
  filter(year(ObservationDate) == year(hatch_date)) %>% ## filter observations to be the same year as birth
  select(RaisedClutchId, ObservationDate) %>%
  distinct()%>%
  drop_na()
## now we have a tibble with clutch ID and all the different visits
## time to link it to each individual to take the next visit AFTER the individual was last seen alive
calc_next_clutch_visit=survival_int%>%
  select(BirdId, RingId, hatch_date, last_alive, RaisedClutchId) %>%
  left_join(clutch_visits, by = "RaisedClutchId", relationship = "many-to-many")%>%
  group_by(BirdId, RingId, RaisedClutchId) %>%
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
  select(BirdId, RingId, predicted_age_at_next_visit)## just keeping the new variable we are interested in


## join to previous info
survival_int2=survival_int%>%
  left_join(calc_next_clutch_visit)



################################
## CALULATE JUVENILE SURVIVAL ##
###############################
## for those with RingIds ###
known_juve_surv=survival_int2%>%
  mutate( ## for context, clutches are visited ~twice: once when oldest is 30 days and second when oldest is 50 days 
    fledge_survival=case_when(
    age_at_death<60 ~ 0, ## when death date is known to be before 60 days, fledge survival is 0
    age_at_death>60 & DeathDateErrorMargin==0 ~ 1, ## when age at death is after 60 days and no error in death date then survived 
    age_missing>50 ~ 1,## when last alive is >50 days know they have probably survived the juvenile period (last visit to the clutch around this time)
    age_at_death<65 & DeathDateErrorMargin>14 ~ 0, ## in cases where death date is estimated but have been confirmed dead during the time in the nest then juvenile survial =0
    predicted_age_at_next_visit<=45 & age_missing <= 45 ~ 0, ## if went missing before 40 days and predicted age at the last visit was <45 then juvenile surv = 0, (about) 
    TRUE ~ NA) ## any other cases = NA 
  )

### making into full df
surv_merge=known_juve_surv%>%
  right_join(new_FuniW)%>%## join with inbreeding coeffs 
  filter(!is.na(fledge_survival))
  select(RingId,Funiw.t, fledge_survival)
  
owl_birb[owl_birb$RingId=='M026575',]

ggplot(surv_merge, aes(x=Funiw.t, y=fledge_survival))+
  geom_point()

####################################################
## And for ids that died before they could be ringed
####################################################
# i.e. without ringIds
unringed_ids=survival_int2%>%
  filter(RingId=='')%>% ## finding the unringed ones 
  left_join(mes, by = join_by(BirdId, RingId, Mark))%>% ## joining by birdid
  select(-Mass, -LeftTarsus, -LeftWing, -ObservationDate)%>% # removing usless columns (only need Bird Id and clutchId to link later)
  unique()%>%
  mutate( ## for context, clutches are visited ~twice: once when oldest is 30 days and second when oldest is 50 days 
    fledge_survival=case_when(
      age_at_death<60 ~ 0, ## when death date is known to be before 60 days, fledge survival is 0
      age_at_death>60 & DeathDateErrorMargin==0 ~ 1, ## when age at death is after 60 days and no error in death date then survived 
      age_missing>50 ~ 1,## when last alive is >50 days know they have probably survived the juvenile period (last visit to the clutch around this time)
      age_at_death<65 & DeathDateErrorMargin>14 ~ 0, ## in cases where death date is estimated but have been confirmed dead during the time in the nest then juvenile survial =0
      predicted_age_at_next_visit<=45 & age_missing <= 45 ~ 0, ## if went missing before 40 days and predicted age at the last visit was <45 then juvenile surv = 0, (about) 
      .default = NA) ## any other cases = NA 
  )%>%
  ## 'creating' name variable to link mark to id for unringed ids... the format is usually: N, nestbox, mark NB, nestbox, Mark 
  separate_wider_delim(hatch_date, delim = "-", names = c("Season",NA,NA),cols_remove = F)%>%
  left_join(nest, by = c('Season','ClutchId'))%>%
  mutate(nestbox_edit=gsub("[A-Za-z]", "", Nestbox))%>% ## stripping cases where nestbox is e.g. 78A to 78 (as this is how the sample name is written)
  mutate(Sample_Name_1 = paste0('NB', nestbox_edit,Mark))%>% # creating sample names based on nestbox and mark
  mutate(Sample_Name_2 = paste0('N', nestbox_edit,Mark)) # and for the other variation

## now joining genetic info with ecological info 
## we skip the step in the previous ids as most of these are known to be dead not just missing
unringed_survival1=unringed_ids%>%
  select(-RingId)%>%#since its usless for the unringed ids
  inner_join(new_FuniW, by = c('Sample_Name_1' = 'RingId'), keep = T) #created sample equals labeled ring id

unringed_survival2=unringed_ids%>%
  select(-RingId)%>%#since its usless for the unringed ids
  inner_join(new_FuniW, by = c('Sample_Name_2' = 'RingId'), keep = T)

all_unringed_survival=rbind(unringed_survival1, unringed_survival2)


tail(new_FuniW)

tail(unringed_ids$Sample_Name_1)



unringed_survival_dups=all_unringed_survival[duplicated(all_unringed_survival$RingId),]




###

table(unringed_ids$fledge_survival)




owl_birb%>%
  filter(Mark=='NB98RB')

########
sum(str_detect(new_FuniW$RingId, '^N'))

surv_merg_unringed1=unringed_ids%>%
  inner_join(new_FuniW, by = c('Sample_Name_1'='RingId'))
length(unique(surv_merg_unringed1$BirdId))

surv_merg_unringed2=unringed_ids%>%
  inner_join(new_FuniW, by = c('Sample_Name_2'='RingId'))
length(unique(surv_merg_unringed2$BirdId))


surv_merge%>%
  filter(RaisedClutchId=='2538')

length(unique(surv_merge$RingId))
  
table(surv_merge$fledge_survival)## check how many records of juve survival we have

surv_merge%>%
  filter(RingId=='M049440')

## with juve surv = NA and F
unknowns_wF=surv_merge%>%
  filter(is.na(fledge_survival))

owl_birb%>%
  filter(BornClutchId==1650)%>%
  select(BirdId, RingId, BornClutchId, LastObservedAlive, LatestBirdObservationDate)

