library(myDBPackageUNIL)
library(tidyverse)
library(ggeffects)
library(DHARMa)

# Barnowls_DB <- db_connect_Barnowls()
# 
# DB_Bird=tbl(Barnowls_DB, "Bird") %>% collect()
# 
# db_disconnect(Barnowls_DB)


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
         perc_hatched=BornBirds/BornEggs, 
         died=BornEggs-BornBirds,
         survived=BornEggs-died)%>%
  filter((CrossFostered==0|is.na(CrossFostered))& ## remove those that were cross fosters or partially CF
           (CrossFosteredPartial==0|is.na(CrossFosteredPartial)))## removing all CF = ~900 gone 
           

## checking clutches where number of eggs laid is less than the number of neslings
mismatched_eggsVnest=egg_hatching_success%>%
  filter(perc_hatched>1)

# A tibble: 12 × 17
#       Id Season BornEggs BornAliveEggs BornDeadEggs CrossFostered CrossFosteredPartial BornBirds
# 1  2452   2020        4             4            0            NA                   NA         5
# 2  2453   2020        3             3            0            NA                   NA         5
# 3  2454   2020        4             4            0            NA                   NA         6
# 4  2455   2020        3             3            0            NA                   NA         4
# 5  2456   2020        6             6            0            NA                   NA         7
# 6  2552   2022        0             0            0            NA                   NA         4
# 7  2553   2022        0             0            0            NA                   NA         6
# 8  2595   2023        7             6            1            NA                   NA         8
# 9  2643   2023        1             1            0            NA                   NA         4
# 10  2649   2023        5             5            0            NA                   NA         7
# 11  2684   2023        0             0            0            NA                   NA         7
# 12  2708   2023        0             0            0            NA                   NA         4

egg_hatching_success_filtered=egg_hatching_success%>%
  filter(born_egg_mismatch==0&
           unoberved!=0&## removing nests where no eggs were observed (also wont have egg measurements so no point keeping them)
           perc_hatched<=1
           ) %>%
  select(Id, Season, perc_hatched, BornEggs,survived,died)

hist(egg_hatching_success_filtered$perc_hatched)




egg_df=read.csv("Barn_owl_general/Data_base_dfs/BarnOwls_Legacy_20251027183944_Egg.csv", header = T)

egg_size=egg_df%>%
  select(BornClutchId, RaisedClutchId,Rank,EggStatus,Width,Length,WeightGrams)%>%
  filter(Width>100&Length>100)%>% #remove eggs less than 100mm (2000 records)
  filter(Length>Width) %>%# remove eggs where lenght is longer than width (probably recorded wrong)
  mutate(Length_corrected=0.1*Length,
         Width_corrected=0.1*Width,
        volume_cm3=(((pi/6)*(Length_corrected*(Width_corrected)^2)))/1000)
## V = (pi/6) * LB^2
## where L = length and B = maximum bredth
## 'The Volume of an Egg' Preston et al. 1974

ave_egg_size=egg_size%>%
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

ave_egg_size%>%
  filter(BornClutchId==1455)

egg_size_surv=egg_hatching_success_filtered%>%
  inner_join(ave_egg_size, by = join_by(Id==BornClutchId))%>%
  mutate(Season=as.factor(Season))
 



mod1.5=glm(perc_hatched ~ ave_volume_cm3 , data = egg_size_surv, 
           family = binomial(link = 'logit'), weights = BornEggs)
summary(mod1.5) #AIC: 5601.9

(unique(egg_size_surv$Season))## missing some entire years


mod1.6=glmer(perc_hatched ~ ave_volume_cm3 + (1|Season), data = egg_size_surv, 
             family = binomial(link = 'logit'), weights = BornEggs)
summary(mod1.6) #AIC: 5419.4

#######################
### binomial
## models 1.7 and 1.8 are the same 
mod1.7=glmmTMB(perc_hatched ~ ave_volume_cm3 + BornEggs + (1|Season) , data = egg_size_surv, 
             family = binomial(link = 'logit'), weights = BornEggs)
summary(mod1.7) ## 5406.3

mod1.8=glmmTMB(cbind(survived,died) ~ ave_volume_cm3 + BornEggs + (1|Season) , data = egg_size_surv, 
               family = binomial(link = 'logit'))
summary(mod1.8) ## 5406.3


### orderedbeta
mod1.7.1=glmmTMB(perc_hatched ~ ave_volume_cm3 + BornEggs + (1|Season) , data = egg_size_surv, 
             family = ordbeta, weights = BornEggs)
summary(mod1.7.1) #1745.2

### orderedbeta
mod1.7.2=glmmTMB(perc_hatched ~ ave_volume_cm3 + BornEggs + (1|Season) , data = egg_size_surv, 
                 family = betabinomial)
summary(mod1.7.1) #1745.2



predict_response(mod1.7.1, terms = 'ave_volume_cm3')
hist(egg_size_surv$ave_volume_cm3)

predict_response(mod1.7, terms = 'ave_volume_cm3')

owls_OB <- simulateResiduals(mod1.8)
plot(owls_OB)
testDispersion(owls_OB)



owls_Bi <- simulateResiduals(mod1.7)
plot(owls_Bi)
testDispersion(owls_Bi)
