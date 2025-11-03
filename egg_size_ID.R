### Egg size ###
library(glmmTMB)

egg_df=read.csv("Barn_owl_general/Data_base_dfs/BarnOwls_Legacy_20251027183944_Egg.csv", header = T)%>%
  select(BornClutchId, RaisedClutchId, Rank, Width, Length, WeightGrams, ObservationDate)%>%
  separate_wider_delim(ObservationDate, delim = " ", names = c("obs_date",NA), too_few = "align_start")%>%
  mutate(obs_date=as.Date(obs_date, format = "%d/%m/%Y"))%>%
  separate_wider_delim(obs_date, delim = "-", names = c("Season","Month",NA))

hist(egg_df$Width, breaks = 50) ## checking dist of the egg widths etc 
hist(egg_df$Length, breaks = 50)

## doing some QC 
eggs=egg_df%>%
  drop_na(Rank, Width, Length)%>% ## n=13146 gone 
  filter(Width>100&Length>100)%>% #remove eggs recorded in the wrong scale (now n=0)
  filter(Length>Width)%>%# remove eggs where length is longer than width (n=6)
  group_by(BornClutchId)%>%
  distinct(Rank, .keep_all = T)%>% #only keeping one record per egg (or rank)
  ungroup()%>%
  mutate(Length_corrected=0.1*Length,
         Width_corrected=0.1*Width,
         volume_cm3=(((pi/6)*(Length_corrected*(Width_corrected)^2)))/1000)

#################################
## clutch parent info
#################################
clutch_info=read.csv("Barn_owl_general/Data_base_dfs/BarnOwls_Legacy_20251027183944_Clutch.csv", header = T)%>%
  select(Id, MaleRing, FemaleRing, Season, BornEggs)%>%
  mutate(Season=as.factor(Season))
head(clutch_info)
#################################
## mother status
#################################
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


##### Combine everything ####


clutch_full_parents=left_join(eggs, mother_age_clutch, by = c("BornClutchId"="Id", 'Season'), relationship = "many-to-many")
## mother 
full_egg_df_wF=clutch_full_parents%>%
  right_join(inb, by = c('FemaleRing'='RingId'))%>%
  right_join(inb_FuniW, by = c('FemaleRing'='RingId'))%>%
  rename(mother_FROH= FROH, mother_FuniW= FuniW)%>%
  mutate(Rank=as.numeric(Rank), 
         Month=as.numeric(Month))%>%
  left_join(inb, by = c('MaleRing'='RingId'))%>%
  left_join(inb_FuniW, by = c('MaleRing'='RingId'))%>%  ##in some cases we have mother but not father 
  rename(father_FROH = FROH, father_FuniW = FuniW)%>%
  mutate(rank_sq=(Rank^2),
         month_sq=(Month^2))



## running some quick models
## with brms 
prior_vol=c(prior(student_t(3, 20, 10), class = "Intercept"), ## 
               prior(student_t(3,0,10), class = "sd"),
               prior(student_t(3,0,10), class = "sigma"))
mod_vol=brm(volume_cm3 ~ 1 + mother_FROH + Rank + mother_status + (1 | Season) + (1 | BornClutchId) + (1 | Month), 
               data = full_egg_df_wF, 
               cores = 4, 
               chains = 4, 
               prior = prior_vol,
               control=list(adapt_delta=0.95),
               iter = 10000)

summary(mod_vol)
pp_check(mod_vol)

## trying with glmmTMB - same estimates and mixed well so can maybe stick with glmmTMB
mod_vol1.1=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = full_egg_df_wF)
summary(mod_vol1.1)
## removing rank
mod_vol1.1.1=glmmTMB(volume_cm3 ~ 1 + mother_FROH + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = full_egg_df_wF) ## slighty lower AIC but barely better
summary(mod_vol1.1.1)

## looking at rank squared 
mod_vol1.1.2=glmmTMB(volume_cm3 ~ 1 + Rank + rank_sq +
                       (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                     data = full_egg_df_wF) ##
summary(mod_vol1.1.2)


## --- low AIC (not by much though): 15302.1
mod_vol1.1.3=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + rank_sq + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = full_egg_df_wF)
summary(mod_vol1.1.3)

#########################################################################
## better without month (v small amount of var explained)
## even better with month sq AIC: 15298.8 LL: -7638.4
## Preferred full model 
mod_vol1.1.4=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + rank_sq + mother_status + Month + month_sq +
                       (1 | Season) + (1 | BornClutchId) , 
                     data = full_egg_df_wF)
summary(mod_vol1.1.4)

# Family: gaussian  ( identity )
# Formula:          volume_cm3 ~ 1 + mother_FROH + Rank + rank_sq + mother_status +  
#   Month + month_sq + (1 | Season) + (1 | BornClutchId)
# Data: full_egg_df_wF
# 
# AIC      BIC   logLik deviance df.resid 
# 15298.8  15369.4  -7638.4  15276.8     4527 
# 
# Random effects:
#   
#   Conditional model:
#   Groups       Name        Variance Std.Dev.
# Season       (Intercept) 0.05772  0.2402  
# BornClutchId (Intercept) 2.18217  1.4772  
# Residual                 1.14294  1.0691  
# Number of obs: 4538, groups:  Season, 20; BornClutchId, 707
# 
# Dispersion estimate for gaussian family (sigma^2): 1.14 
# 
# Conditional model:
#   Estimate Std. Error z value Pr(>|z|)    
# (Intercept)           20.121247   0.427755   47.04  < 2e-16 ***
#   mother_FROH          -12.353249   5.554477   -2.22  0.02615 *  
#   Rank                   0.089220   0.029588    3.02  0.00257 ** 
#   rank_sq               -0.010090   0.003392   -2.97  0.00293 ** 
#   mother_statusNaive     0.300625   0.155112    1.94  0.05261 .  
#   mother_statusUnknown   0.212274   0.144560    1.47  0.14199    
#   Month                 -0.301570   0.141534   -2.13  0.03311 *  
#   month_sq               0.021911   0.011418    1.92  0.05498 .  
#########################################################################

### including the total number of eggs -- has no effect on volume
## AIC : 15300.7 logLik: -7638.3
mod_vol1.1.5=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + rank_sq + mother_status + Month + month_sq + BornEggs +
                       (1 | Season) + (1 | BornClutchId) , 
                     data = full_egg_df_wF)
summary(mod_vol1.1.5)

mod_vol1.1.6=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + rank_sq + mother_status +BornEggs* (Month + month_sq) +
                       (1 | Season) + (1 | BornClutchId) , 
                     data = full_egg_df_wF)
summary(mod_vol1.1.6)

## with father FROH - less records 
mod_vol1.2=glmmTMB(volume_cm3 ~ 1 + mother_FROH + father_FROH + Rank + rank_sq + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = full_egg_df_wF)
summary(mod_vol1.2)

## checking its because of the less records - yes, is not sig when using the subset 
mod_vol1.2.2=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = mod_vol2.1$frame)
summary(mod_vol1.2.2)

##note: same when mc FROH

##################
### With Funi ####
##################

mod_vol2.1=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = full_egg_df_wF)
summary(mod_vol2.1)


mod_vol2.2=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + father_FuniW + Rank + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = full_egg_df_wF)
summary(mod_vol2.2)
## in this case both are significant 

##################
### Length ###
##################

## both 1.1 and 1.2 are significant 
mod_length1.1=glmmTMB(Length ~ 1 + mother_FROH + Rank + mother_status + 
                        (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                      data = full_egg_df_wF)
summary(mod_length1.1)

mod_length1.2=glmmTMB(Length ~ 1 + mother_FuniW + Rank + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = full_egg_df_wF)
summary(mod_length1.2)

# Has trouble mixing
# mod_length1.3=glmmTMB(Length ~ 1 + mother_FROH + father_FROH + Rank + mother_status + 
#                         (1 | Season) + (1 | BornClutchId) + (1 | Month), 
#                       data = full_egg_df_wF)
# summary(mod_length1.3)



##################
### Width ###
##################

mod_width1.1=glmmTMB(Width ~ 1 + mother_FROH + Rank + mother_status + 
                        (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                      data = full_egg_df_wF)
summary(mod_width1.1)## not sig

mod_width1.2=glmmTMB(Width ~ 1 + mother_FuniW + Rank + mother_status + 
                        (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                      data = full_egg_df_wF)
summary(mod_width1.2)## is sig 










