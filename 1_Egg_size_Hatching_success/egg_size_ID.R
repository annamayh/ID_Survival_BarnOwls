### Egg size ###
library(glmmTMB)
library(brms)
egg_indivs=read.table("ID_surv/egg_size_indiv_ID.txt",sep=",", header=T)


ggplot(egg_indivs, aes(x=volume_cm3))+
  geom_histogram(bins = 50,  fill="#69b3a2", color="black")+
  theme_linedraw()+
  labs(x='Egg volume (cm3)', y='Count')+
  theme(text=element_text(size=15))
 

egg_indivs$mother_status=as.factor(egg_indivs$mother_status)
egg_indivs$BornClutchId=as.factor(egg_indivs$BornClutchId)
egg_indivs$Season=as.factor(egg_indivs$Season)
egg_indivs$FemaleRing=as.factor(egg_indivs$FemaleRing)

egg_indivs$Month=as.numeric(egg_indivs$Month)
egg_indivs$month_sq=as.numeric(egg_indivs$month_sq)

length(unique(egg_indivs$father_FROH))

# check=egg_indivs%>%
#   group_by(FemaleRing)%>%
#   mutate(n_clutches=n_distinct(BornClutchId))%>%
#   ungroup()%>%
#   filter(n_clutches==1)

 # 143/236 females only had 1 clutch 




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




#########################################################################
mod_vol1.1.4=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq + Month + month_sq + BornEggs + mother_status +
                       (1 | Season) + (1|FemaleRing), 
                     data = egg_indivs)
summary(mod_vol1.1.4)
## AIC really improves with female Ring as random (makes sense because is a female trait)


## with father FROH - less records 
mod_vol1.2=glmmTMB(volume_cm3 ~ 1 + mother_FROH + father_FROH + Rank + rank_sq + Month + month_sq + BornEggs + mother_status +
                     (1 | Season) + (1 | BornClutchId) + (1|FemaleRing),
                   data = egg_indivs)
summary(mod_vol1.2)




##note: same when mc FROH

##################
### With Funi ####
##################

mod_vol2.1=glmmTMB(volume_cm3 ~ 1 + mother_FuniW  + Rank + rank_sq + Month + month_sq + BornEggs + mother_status +
                     (1 | Season) + (1 | BornClutchId) , 
                   data = egg_indivs) ## sig 
summary(mod_vol2.1)


mod_vol2.2=glmmTMB(volume_cm3 ~ 1 + mother_FuniW  + Rank + rank_sq + Month + month_sq + BornEggs + mother_status +
                     (1 | Season) + (1|FemaleRing) , 
                   data = egg_indivs) ## not sig and lower AIC
summary(mod_vol2.2)


# mod_vol2.2=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + father_FuniW + Rank + mother_status + 
#                      (1 | Season) + (1 | BornClutchId) + (1 | Month), 
#                    data = egg_indivs)
# summary(mod_vol2.2) ## has trouble mixing

mod_vol2.3=glmmTMB(volume_cm3 ~ 1 + mother_FuniW  + Rank + rank_sq + Month + month_sq + BornEggs +
                     (1 | Season) + (1 | BornClutchId) +  (1|mother_status), 
                   data = egg_indivs)
summary(mod_vol2.3)



mod_vol2.2.5=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq + Month + month_sq + BornEggs +
                       (1 | Season) + (1 | BornClutchId) , 
                     data = egg_indivs)
summary(mod_vol2.2.5)
##############################################################################
#### Preferred models ####
mod_vol2.2.7=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq + Month + month_sq + BornEggs + mother_status +
                       (1 | Season) + (1 | BornClutchId), 
                     data = egg_indivs)
summary(mod_vol2.2.7)

predict_mod_vol2.2.7=predict_response(mod_vol2.2.7, terms = 'mother_FuniW')%>%
  as.data.frame()

mum_egg=ggplot(predict_mod_vol2.2.7, aes(x = x, y = predicted)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              alpha = 0.2) +
  geom_line(linewidth = 1) +
  labs(x = "Mothers Inbreeding coefficient",
       y = "Predicted egg volume (cm3)") +
  theme_classic()+
  theme(text=element_text(size=16))


ggsave(mum_egg,
       file = "presentations/mum_egg.pdf",
       width = 5,
       height = 4)



## Number of obs: 2680, groups:  Season, 16; BornClutchId, 445
##############################################################################

## using father FuniW
mod_vol2.2.8=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + father_FuniW + Rank + rank_sq + Month + month_sq + BornEggs + mother_status +
                       (1 | Season) + (1 | BornClutchId), 
                     data = egg_indivs)
summary(mod_vol2.2.8)
# Number of obs: 1721, groups:  Season, 13; BornClutchId, 280

predict_mod_vol2.2.8=predict_response(mod_vol2.2.8, terms = 'father_FuniW')%>%
  as.data.frame()

dad_egg=ggplot(predict_mod_vol2.2.8, aes(x = x, y = predicted)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              alpha = 0.2) +
  geom_line(linewidth = 1) +
  labs(x = "Fathers Inbreeding coefficient",
       y = "Predicted egg volume (cm3)") +
  theme_classic()+
  theme(text=element_text(size=16))


ggsave(dad_egg,
       file = "presentations/dad_egg.pdf",
       width = 5,
       height = 4)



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

mod_width1.1=glmmTMB(Width_corrected ~ 1 + mother_FROH + Rank + mother_status + 
                        (1 | Season) + (1 | BornClutchId) + (1 | Month), 
                      data = egg_indivs)
summary(mod_width1.1)## not sig

mod_width1.2=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + mother_status + Month + month_sq+ BornEggs+
                        (1 | Season) + (1 | BornClutchId), 
                      data = egg_indivs)
summary(mod_width1.2)## is sig 










