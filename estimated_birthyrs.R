
library(tidyverse)
library(janitor)
setwd("/Users/ahewett1/")
owl_birb=read.csv("Documents/Barn_owl_general/Data_base_dfs/12.2025/BarnOwls_Legacy_20251208160630_Bird.csv", header = T) ## life hist info
molt=read.csv("Documents/Barn_owl_general/Data_base_dfs/12.2025/BarnOwls_Legacy_20251208160630_BirdMoult.csv", header = T) ## moult
clutch=read.csv("Documents/Barn_owl_general/Data_base_dfs/12.2025/BarnOwls_Legacy_20251208160630_Clutch.csv", header = T) ## clutch records

id_birthyr=owl_birb%>%
  select(RingId, HatchDate)

inferred_ids=read.csv('Downloads/ids_inferred_snipar.csv', header = T)%>%
  rename('RingId'='ID')%>%
  select(RingId)


id_birth_yr=owl_birb%>%
  filter(RingId!='')%>%
  select(RingId, GrowthStageWhenRinged, HatchDate, RingDate)%>%
  mutate(HatchingDate=as.Date(HatchDate, format = "%d/%m/%Y"))%>%
  separate_wider_delim(HatchingDate, delim = "-", names = c("IdBirthYear",NA,NA))%>%
  mutate(IdBirthYear=as.numeric(IdBirthYear))%>%
  select(RingId, IdBirthYear)%>%
  drop_na(IdBirthYear)


## when id unknown take earliest record from clutch

inferred_birthyrs=clutch%>%
  select(Season, MaleRing, FemaleRing)



ped=read.table('Documents/sequioa/coreccted_consensus_pedigree.txt', sep = ',', header = T)

sum(inferred_ids$RingId %in% ped$DadId)

## when inferred id is parent take ped and link to clutch info

all_estimated_birthyr_mum=ped%>%
  right_join(inferred_ids, by = c('MumId'='RingId'))%>%
  left_join(id_birth_yr, by = join_by(RingId))%>%
  select(MumId, IdBirthYear)%>%
  group_by(MumId)%>%
  filter(IdBirthYear==min(IdBirthYear))%>% ## taking minimum year mother was found with a clutch 
  ungroup()%>%
  mutate(mum_est_birthyr=IdBirthYear-2) ## assume she was born 2yrs before

## no dads were inferred??
all_estimated_birthyr_dad=ped%>%
  right_join(inferred_ids, by = c('DadId'='RingId'))%>%
  left_join(id_birth_yr, by = join_by(RingId))%>%
  select(DadId, IdBirthYear)#%>%
  group_by(DadId)%>%
  filter(IdBirthYear==min(IdBirthYear))%>% ## taking minimum year mother was found with a clutch 
  ungroup()%>%
  mutate(dad_est_birthyr=IdBirthYear-2) ## assume she was born 2yrs before




## When age unknown estimate from molting - if any regrowth then individual is >1 year because individual looses feathers ##
id_molt=molt%>%
  filter(RingId!='')%>%
  group_by(RingId, ObservationDate, MoultType)%>%
  summarise(n=n())%>%
  filter(MoultType=='Regrow')%>% ## only keep years when ids are listed as regrowing 
  mutate(over_1yr=case_when(
    MoultType=='Regrow'&n>0 ~ 'yes', 
    .default = "Unknown" ## should be none unknown
  ))%>%
  mutate(ObservationDate=as.Date(ObservationDate, format = "%d/%m/%Y"))%>%
  separate_wider_delim(ObservationDate, delim = "-", names = c("obs_year",NA,NA))%>%
  ungroup()%>%
  select(RingId, obs_year, over_1yr)%>%
  mutate(obs_year=as.numeric(obs_year))%>%
  group_by(RingId)%>%
  filter(obs_year==min(obs_year))%>%
  ungroup()%>%
  unique()%>%
  mutate(predicted_birthyr=obs_year-2)


inferred_ids_birthyears=inferred_ids%>%
  filter(!stringr::str_starts(RingId, "X"))%>%
  left_join(id_birth_yr)


missing_birthyr=inferred_ids_birthyears%>%
  filter(is.na(IdBirthYear))%>%
  left_join(id_molt)
