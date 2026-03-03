## creating df for fledging survival ##

owl_birb=read.csv("Barn_owl_general/Data_base_dfs/12.2025/BarnOwls_Legacy_20251208160630_Bird.csv", header = T)%>% ## life hist info
  select(BirdId, RingId, HatchDate, DeathDate, DeathDateErrorMargin, 
         PredictedDeathDate, PredictedDeathDateErrorMargin, FirstObservedDead, LastObservedAlive, BornClutchId)
mes=read.csv("Barn_owl_general/Data_base_dfs/12.2025/BarnOwls_Legacy_20251208160630_BirdMeasurement.csv", header = T) ## mesurements


survival_int=owl_birb%>%
  mutate(
    hatch_date = as.Date(HatchDate, format = "%d/%m/%Y"), #mutating dates to correct formatting
    death_date = as.Date(DeathDate, format = "%d/%m/%Y"),
    last_alive = as.Date(LastObservedAlive, format = "%d/%m/%Y"),
    age_at_death = death_date - hatch_date,
    age_missing = last_alive - hatch_date)%>%
  select(-HatchDate, -DeathDate, -LastObservedAlive) %>%# remove because have useful version now
  filter(!is.na(hatch_date))%>% ## filter out ids not born in the study area (as wont have useful info)
  ## check
  

  mutate( ## for context, clutches are visited ~twice: once when oldest is 30 days and second when oldest is 50 days 
    fledge_survival=case_when(
    age_at_death<60 ~ 0, ## when death date is known to be before 60 days, fledge survival is 0
    
    age_at_death>60 & DeathDateErrorMargin==0 ~ 1, ## when age at death is after 60 days and no error in death date then survived 
    age_missing>50 ~ 1,## when last alive is >50 days know they have probably survived the juvenile period (last visit to the clutch around this time)
    age_at_death<65 & DeathDateErrorMargin>14 ~ 0, ## in cases where death date is estimated but have been confirmed dead during the time in the nest then juvenile survial =0
    TRUE ~ NA
  )
  )

table(survival_int$fledge_survival)
  