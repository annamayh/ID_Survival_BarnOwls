
library(tidyverse)

setwd("/Users/ahewett1/Documents")## for now we'll ise the old school way

egg_df=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Egg.csv", header = T) ## egg measurments


##########################
#### Egg measurements ####
##########################
egg_size_indiv=egg_df%>%
  select(BornClutchId, RaisedClutchId,Rank,EggStatus,Width,Length,WeightGrams)%>%
  filter(Width>100&Length>100)%>% #remove eggs less than 1cm (2000 records)
  filter(Length>Width) %>%# remove eggs where length is longer than width (probably recorded wrong)
  ## filter out eggs without rank or measurement estimates (most from <2005, and some from later seasons often with no measurements)
  drop_na(Rank, Width, Length)%>% 
  ## convert to mm and calclate egg volume : 
  ## V = (pi/6) * LB^2
  ## where L = length and B = maximum bredth
  ## 'The Volume of an Egg' Preston et al. 1974
  mutate(Length_corrected=0.1*Length, # = mm 
         Width_corrected=0.1*Width,
         volume_cm3=(((pi/6)*(Length_corrected*(Width_corrected)^2)))/1000)%>%
  group_by(BornClutchId)%>% ## grouping by clutch and keeping one record per egg (first measurement)
  distinct(Rank, .keep_all = T) %>% # given the first measurement is usually the control better as this is when the rank is determined too
  ungroup()


#### Average size of egg per clutch ####
# (Var between clutches confirmed to be larger than within clutches)
egg_size_ave_clutch=egg_size_indiv%>%
  group_by(BornClutchId)%>%
  mutate(ave_width=mean(Width),
         ave_length=mean(Length),
         ave_mass=mean(WeightGrams), 
         ave_volume_cm3=mean(volume_cm3))%>%
  ungroup()%>%
  select(BornClutchId, ave_width, ave_length, ave_mass, ave_volume_cm3)%>%
  ## keep first record (as they're all the same df with averages across clutch)
  distinct(BornClutchId, .keep_all = T)

### F coefficients ###
new_FuniW=read.table("ID_surv/Calc_Fs/FuniW_allswiss_ReimpRP_goodSS_5_2026.txt", sep=',', header = T) %>%## updated with new re-imp ids
  filter(Funiw.t>-0.2) ## probably migrant but strange 

