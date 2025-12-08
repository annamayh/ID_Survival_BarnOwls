### Egg size ###
library(glmmTMB)

egg_indivs=read.table("ID_surv/egg_size_indiv_ID.txt",sep=",", header=T)


ggplot(egg_indivs, aes(x=volume_cm3))+
  geom_histogram(bins = 50,  fill="#69b3a2", color="black")+
  theme_linedraw()+
  labs(x='Egg volume (cm3)', y='Count')+
  theme(text=element_text(size=15))
 

egg_indivs$mother_status=as.factor(egg_indivs$mother_status)
egg_indivs$BornClutchId=as.factor(egg_indivs$BornClutchId)
egg_indivs$Season=as.factor(egg_indivs$Season)


egg_indivs$Month=as.numeric(egg_indivs$Month)
egg_indivs$month_sq=as.numeric(egg_indivs$month_sq)



## running some quick models
## with brms 
# prior_vol=c(prior(student_t(3, 20, 10), class = "Intercept"), ## 
#                prior(student_t(3,0,10), class = "sd"),
#                prior(student_t(3,0,10), class = "sigma"))
# mod_vol=brm(volume_cm3 ~ 1 + mother_FROH + Rank + mother_status + (1 | Season) + (1 | BornClutchId) + (1 | Month), 
#                data = full_egg_df_wF, 
#                cores = 4, 
#                chains = 4, 
#                prior = prior_vol,
#                control=list(adapt_delta=0.95),
#                iter = 10000)
# 
# summary(mod_vol)
# pp_check(mod_vol)

## trying with glmmTMB - same estimates and mixed well so can maybe stick with glmmTMB
mod_vol1.1=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = egg_indivs)
summary(mod_vol1.1)
## removing rank
mod_vol1.1.1=glmmTMB(volume_cm3 ~ 1 + mother_FROH + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = egg_indivs) ## slighty lower AIC but barely better
summary(mod_vol1.1.1)

## looking at rank squared 
mod_vol1.1.2=glmmTMB(volume_cm3 ~ 1 + Rank + rank_sq +
                       (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                     data = egg_indivs) ##
summary(mod_vol1.1.2)


## --- low AIC (not by much though): 15302.1
mod_vol1.1.3=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + rank_sq + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = egg_indivs)
summary(mod_vol1.1.3)

#########################################################################
## better without month (v small amount of var explained)
## even better with month sq AIC: 15298.8 LL: -7638.4
## Preferred full model 
mod_vol1.1.4=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + rank_sq + mother_status + Month + month_sq +
                       (1 | Season) + (1 | BornClutchId) , 
                     data = egg_indivs)
summary(mod_vol1.1.4)

#### This one makes the most sense ##
mod_vol1.1.5=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + rank_sq + mother_status + Month + month_sq +
                       (1 | Season) + (1 | BornClutchId) , 
                     data = egg_indivs)
summary(mod_vol1.1.5)

mod_vol1.1.6=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + rank_sq + mother_status +BornEggs* (Month + month_sq) +
                       (1 | Season) + (1 | BornClutchId) , 
                     data = egg_indivs)
summary(mod_vol1.1.6)

## with father FROH - less records 
mod_vol1.2=glmmTMB(volume_cm3 ~ 1 + mother_FROH + father_FROH + Rank + rank_sq + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = egg_indivs)
summary(mod_vol1.2)

## checking its because of the less records - yes, is not sig when using the subset 
mod_vol1.2.2=glmmTMB(volume_cm3 ~ 1 + mother_FROH + Rank + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = mod_vol1.2$frame)
summary(mod_vol1.2.2)

##note: same when mc FROH

##################
### With Funi ####
##################

mod_vol2.1=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = egg_indivs)
summary(mod_vol2.1)


mod_vol2.2=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + father_FuniW + Rank + mother_status + 
                     (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                   data = egg_indivs)
summary(mod_vol2.2)

mod_vol2.3=glmmTMB(volume_cm3 ~ 1 + mother_FuniW  + Rank + rank_sq + Month + month_sq + BornEggs +
                     (1 | Season) + (1 | BornClutchId) +  (1|mother_status), 
                   data = egg_indivs)
summary(mod_vol2.3)



mod_vol2.2.5=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq + Month + month_sq + BornEggs +
                       (1 | Season) + (1 | BornClutchId) , 
                     data = egg_indivs)
summary(mod_vol2.2.5)


mod_vol2.2.7=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq + Month + month_sq + BornEggs +
                       (1 | Season) + (1 | BornClutchId) + (1|mother_status), 
                     data = egg_indivs)
summary(mod_vol2.2.7)



mod_vol2.2.6=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq + Month + month_sq + BornEggs*mother_status +
                       (1 | Season) + (1 | BornClutchId) , 
                     data = egg_indivs)
summary(mod_vol2.2.6)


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










