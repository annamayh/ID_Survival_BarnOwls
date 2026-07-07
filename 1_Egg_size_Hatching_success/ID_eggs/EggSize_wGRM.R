## is egg size heritable and does inbreeding of mother have an effect?

library(glmmTMB)
library(brms)
library(corpcor)

setwd("/Users/ahewett1/Documents")

egg_indivs=read.table("ID_surv/egg_size_indiv_ID.txt",sep=",", header=T)%>%
  mutate(FemaleRing_pe=FemaleRing)

plot(egg_indivs$mother_FuniW, egg_indivs$mother_FROH)

mt_one_egg=egg_indivs%>%
  group_by(BornClutchId)%>%
  summarise(egg_num=n())%>%
  filter(egg_num>1) ## 15 clutches with only one egg measured 

egg_indivs <- egg_indivs[egg_indivs$BornClutchId %in% mt_one_egg$BornClutchId, ] # remove clutches with only one egg measured

egg_indivs$mother_status=as.factor(egg_indivs$mother_status)
egg_indivs$BornClutchId=as.factor(egg_indivs$BornClutchId)
egg_indivs$Season=as.factor(egg_indivs$Season)
egg_indivs$FemaleRing=as.factor(egg_indivs$FemaleRing)
egg_indivs$Month=as.numeric(egg_indivs$Month)
egg_indivs$month_sq=as.numeric(egg_indivs$month_sq)

## using all records of eggs 
mod_vol1.1=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq +
                    (1|BornClutchId), 
                   data = egg_indivs)
summary(mod_vol1.1)
mod_vol1.2=glmmTMB(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq +
                     (1|FemaleRing) + (1|BornClutchId) + (1|Season), 
                   data = egg_indivs)
summary(mod_vol1.2)
## Note: AIC lower when including both female ring id and born clutch id, also slightly lower with rank sq
## Not much effect of including month, season or mother status
## Supports Cristians et al 2001 where meta analysis showed that while dietary requirements do increase egg size, its not much

## And in brms 
# brm_mod_vol1.1=brm(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq +
#                      (1|FemaleRing) + (1|BornClutchId) + (1|Season), 
#                    data = egg_indivs,
#                    chains=4, 
#                    cores = 4)
# summary(brm_mod_vol1.1)## essentially the same estimates but female ring less var

################################################
## now including GRM ########################
################################################
grm=read_rds("ID_surv/pheno_dfs/GRM_AllSwiss_5_2026.RDS")
grm_filt=grm[rownames(grm)%in%egg_indivs[["FemaleRing"]],colnames(grm)%in%egg_indivs[["FemaleRing"]]]##filtering grm for ids only in df
grm_filt_pd <- make.positive.definite(grm_filt)
GRM <- as(grm_filt_pd, "dgCMatrix")

priors_egg_size=c(prior(normal(20, 5), class = "Intercept"), ## 
             prior(normal(0, 5), class = "sd", lb = 0),
             prior(normal(0, 5), class = "sigma", lb = 0))


brm_mod_vol1.2=brm(volume_cm3 ~ 1 + mother_FuniW + Rank + rank_sq +
                     (1|BornClutchId) + (1|gr(FemaleRing, cov=GRM)) + (1|Season), 
                   data = egg_indivs,
                   data2 = list(GRM = GRM),
                   prior=priors_egg_size,
                   control=list(adapt_delta=0.9),
                   chains=4, 
                   cores = 4, 
                   iter = 10000, 
                   warmup = 5000,
                   thin = 5)

summary(brm_mod_vol1.2)##
plot(brm_mod_vol1.2)
## saving
saveRDS(brm_mod_vol1.2,file=paste0("ID_surv/Model_outputs/Eggs/volume_ID_GRM.RDS")) ##


fixed_effs=brms::fixef(brm_mod_vol1.2, pars = 'mother_FuniW', probs = c(0.025, 0.975, 0.055, 0.945))%>%
  as.data.frame()%>%
  add_column('Stage'='Egg size')

ggplot(fixed_effs, aes(y = Estimate, x = Stage)) +
  geom_pointrange(aes(ymin = `Q2.5`, ymax = `Q97.5`), linewidth = 1 ) +
  geom_pointrange(aes(ymin = `Q5.5`, ymax = `Q94.5`), fatten = 10, linewidth=3)+
  coord_flip()+
  geom_hline(yintercept = 0, lty=2)+
  theme_minimal()


## same model for width, height

priors_width=c(prior(normal(30, 5), class = "Intercept"), ## 
                  prior(normal(0, 5), class = "sd", lb = 0),
                  prior(normal(0, 5), class = "sigma", lb = 0))


mod_1.2_width=brm(Width_corrected ~ 1 + mother_FuniW + Rank + rank_sq +
                     (1|BornClutchId) + (1|gr(FemaleRing, cov=GRM)) + (1|Season), 
                   data = egg_indivs,
                   data2 = list(GRM = GRM),
                   prior=priors_width,
                   control=list(adapt_delta=0.9),
                   chains=4, 
                   cores = 4, 
                   iter = 10000, 
                   warmup = 5000,
                   thin = 5)

summary(mod_1.2_width)##
plot(mod_1.2_width)

saveRDS(mod_1.2_width,file=paste0("ID_surv/Model_outputs/Eggs/width_ID_GRM.RDS")) ##

# length

priors_length=c(prior(normal(40, 5), class = "Intercept"), ## 
               prior(normal(0, 5), class = "sd", lb = 0),
               prior(normal(0, 5), class = "sigma", lb = 0))


mod_1.2_length=brm(Length_corrected ~ 1 + mother_FuniW + Rank + rank_sq +
                    (1|BornClutchId) + (1|gr(FemaleRing, cov=GRM)) + (1|Season), 
                  data = egg_indivs,
                  data2 = list(GRM = GRM),
                  prior=priors_length,
                  control=list(adapt_delta=0.9),
                  chains=4, 
                  cores = 4, 
                  iter = 10000, 
                  warmup = 5000,
                  thin = 5)

summary(mod_1.2_length)##
plot(mod_1.2_length)

saveRDS(mod_1.2_length,file=paste0("ID_surv/Model_outputs/Eggs/length_ID_GRM.RDS")) ##

