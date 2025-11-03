## df including all the early life survival traits and covariates ##


setwd("/Users/ahewett1/Documents")## for now we'll ise the old school way

clutch=read.csv("Barn_owl_general/Data_base_dfs/BarnOwls_Legacy_20251027183944_Clutch.csv", header = T) ## clutch records
egg_df=read.csv("Barn_owl_general/Data_base_dfs/BarnOwls_Legacy_20251027183944_Egg.csv", header = T) ## egg measurments
owl_birb=read.csv("Barn_owl_general/Data_base_dfs/BarnOwls_Legacy_20251027183944_Bird.csv", header = T) ## life hist info

## intermediate df for hatching success for sanity checks
egg_hatching_success_int=clutch%>%
  select(Id, Season, LayingDate, LayingDateErrorMargin, PredictedLayingDate, PredictedLayingDateErrorMargin, BornEggs, BornAliveEggs, BornDeadEggs, BornUnobservedEggs, CrossFostered, CrossFosteredPartial,
         BornBirds,BornNestlingsEstimated,BornNestlingsObserved,BornFledglingsEstimated,BornFledglingsObserved,
         RaisedNestlingsEstimated, RaisedFledglingsEstimated, RaisedAdultsObserved)%>%
  ## creating variables for sanity check filters
  mutate(born_egg_mismatch=BornEggs-(BornAliveEggs+BornDeadEggs),
         born_nest_mismatch=BornBirds-BornNestlingsEstimated, ## no mismatches here 
         born_fledge_mismatch=BornBirds-BornFledglingsEstimated,  ## in some cases fledge and born dont match (usually because they died but might need extra sanity check if analysed)
         eggsVnest_mismatch=BornEggs-BornBirds,
         unoberved=BornEggs-BornUnobservedEggs, ## may come in useful? 0!=when all eggs are unobserved but not confirmed that column is good
         nest_raised_born_mismatch=BornNestlingsEstimated-RaisedNestlingsEstimated,# should be the same number as all CF removed
         nest_egg_mismatch=BornEggs-RaisedNestlingsEstimated,
         ### early life traits - perc hatched and made it to 
         perc_hatched=BornBirds/BornEggs,
         perc_fledged=BornFledglingsEstimated/BornBirds ## cant really trust this? - preferrable to go into measurements and pull out ids that werent measured after 30 days?
         )%>%
  ## QC filters
  filter((CrossFostered==0|is.na(CrossFostered))& ## remove those that were cross fosters or partially CF
           (CrossFosteredPartial==0|is.na(CrossFosteredPartial))&## removing all CF = ~900 gone 
           Season!='2025'&Season!='Unknown'&## removing current year as season not fully over (and some errors)
           BornEggs!=0 & ## not sure why these are even here?
           BornUnobservedEggs<BornEggs ## this alone removes 600 clutches - for when no eggs are seen - only inferred from number of born ids
           )
