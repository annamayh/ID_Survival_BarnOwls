### Egg size ###
library(glmmTMB)
library(brms)
egg_indivs=read.table("ID_surv/egg_size_indiv_ID.txt",sep=",", header=T)

egg_indivs$mother_status=as.factor(egg_indivs$mother_status)
egg_indivs$BornClutchId=as.factor(egg_indivs$BornClutchId)
egg_indivs$Season=as.factor(egg_indivs$Season)
egg_indivs$FemaleRing=as.factor(egg_indivs$FemaleRing)
egg_indivs$Month=as.numeric(egg_indivs$Month)
egg_indivs$month_sq=as.numeric(egg_indivs$month_sq)


egg_mean=egg_indivs%>%
  group_by(BornClutchId)%>%
  summarise(egg_num=n(),
            mean_vol=mean(volume_cm3),
            mean_length=mean(Length_corrected),
            mean_width=mean(Width_corrected),
            across(c(FemaleRing, mother_status, mother_FROH, 
                     mother_FuniW, father_FROH,father_FuniW,BornEggs, Season,
                     Month,month_sq), first))%>%
  filter(egg_num>1) %>%## remove clutches with one record
  ungroup()


females_egg_mean=egg_mean%>%
  group_by(FemaleRing)%>%
  mutate(n_clutches=n_distinct(BornClutchId))%>%
  ungroup()%>%
  filter(n_clutches>1)

 
egg_mean$egg_num ==egg_mean$BornEggs

length(unique(egg_mean$FemaleRing))

ggplot(egg_mean, aes(x=mean_vol))+
  geom_histogram(bins = 50,  fill="#69b3a2", color="black")+
  theme_linedraw()+
  labs(x='Egg volume (cm3)', y='Count')+
  theme(text=element_text(size=15))

## some with vol <15cm3 which is very small, so check number 

## using mean egg size of the clutch and only females that have had >1 clutch 
mod_vol1.1=glmmTMB(mean_vol ~ 1 + mother_FuniW + BornEggs +
                       (1|FemaleRing), 
                     data = females_egg_mean)
summary(mod_vol1.1)

mod_vol1.2=glmmTMB(mean_vol ~ 1 + mother_FuniW + BornEggs +
                     (1|FemaleRing) + (1|Season), 
                   data = females_egg_mean)
summary(mod_vol1.2) ## increases AIC and explains minimal var

mod_vol1.3=glmmTMB(mean_vol ~ 1 + mother_FuniW + BornEggs + mother_status +
                     (1|FemaleRing), 
                   data = females_egg_mean)
summary(mod_vol1.3) ## increases AIC again

mod_vol1.4=glmmTMB(mean_vol ~ 1 + mother_FuniW + BornEggs + Month  +
                     (1|FemaleRing), 
                   data = females_egg_mean)
summary(mod_vol1.4) ## reduces AIC



mums=egg_mean%>%
  group_by(FemaleRing)%>%
  summarise(num_clutches=n())%>%
  filter(num_clutches==1)%>%
  left_join(egg_mean)

hist(mums$num_clutches)


mod_vol2.1=glmmTMB(mean_vol ~ 1 + mother_FuniW + Month + month_sq + BornEggs + mother_status +
                     (1 | Season), 
                   data = mums)
summary(mod_vol2.1)

