
library(gghalves)

## meta data for cov
meta_RP=read.csv("ID_surv/Calc_Fs/Metadata_3kOwls - metadata_Bioproject_v5.csv", header = T)%>%
  filter(REF_Panel==1)%>%
  select(New_name, Coverage)%>%
  rename(RingId=New_name)

meta_low_cov=read.csv("ID_surv/Calc_Fs/Metadata_3kOwls - metadata_lowcov.csv")%>%
  select(New_name, Coverage)%>%
  rename(RingId=New_name)

all_metaData=rbind(meta_RP, meta_low_cov)%>%
  group_by(RingId)%>%
  top_n(1, abs(Coverage)) ## only keeping highest coverage for ids that were done twice


## First check whether heterozygosity is affected by coverage

het_goodSS_old=read.table("ID_surv/Calc_Fs/het_AllSwiss_GoodSS.het", header = T)%>%
  rename(RingId=INDV)%>%
  left_join(all_metaData)%>%
  mutate(het=1-(O.HOM./N_SITES))%>%
  select(RingId, Coverage, het)


ggplot(het_goodSS_old, aes(x=Coverage, y=het))+
  geom_point()

## And with new RE-imputed

het_goodSS_reimp=read.table("ID_surv/Calc_Fs/het_AllSwiss_REIMP__GoodSS.het", header = T)%>%
  rename(RingId=INDV)%>%
  left_join(all_metaData)%>%
  mutate(het_reimp=1-(O.HOM./N_SITES))%>%
  select(RingId, Coverage, het_reimp)

ggplot(het_goodSS_reimp, aes(x=Coverage, y=het_reimp))+
  geom_point()

## And show difference for mid covs only (swiss only)

compare_reimp_het=het_goodSS_reimp%>%
  left_join(het_goodSS_old)

het_v_cov=(ggplot(compare_reimp_het, aes(x = Coverage)) +
  geom_point(data = compare_reimp_het %>% filter(Coverage < 5),
    aes(y = het_reimp, color = "LowCov")) +
  
  geom_point(data = compare_reimp_het %>% filter(Coverage > 5),
    aes(y = het, color = "RP old")) +
  
  geom_point(data = compare_reimp_het %>% filter(Coverage > 5),
    aes(y = het_reimp, color = "RP re-imputed")) +
  
  geom_smooth(data = compare_reimp_het %>% filter(Coverage > 5),
    aes(y = het, color = "RP old"),method = "lm") +
  
  geom_smooth(data = compare_reimp_het %>% filter(Coverage > 5),
    aes(y = het_reimp, color = "RP re-imputed"),method = "lm") +
  
  scale_color_manual(name = element_blank(),
    values = c(LowCov = "grey",
      'RP old' = "gold2",
      'RP re-imputed' = "grey50")) +
  theme_bw() +
  theme(text = element_text(size = 15)) +
  labs(y = "Heterozygosity")

)
## And check for FuniW

old_Funi=read.table("ID_surv/Calc_Fs/FuniW_allswiss_goodSS.txt",  sep = ",", header = T)%>%
  left_join(all_metaData)
  
new_Funi=read.table("ID_surv/Calc_Fs/FuniW_allswiss_REIMP502_goodSS.txt",sep = ",", header = T)%>%
  rename(Re_imp_FuniW=Funiw.t)%>%
  left_join(all_metaData)


compare_reimp_Funi=old_Funi%>%
  left_join(new_Funi)

Funi_v_cov=(ggplot(compare_reimp_Funi, aes(x = Coverage)) +
  geom_point(data = compare_reimp_Funi %>% filter(Coverage < 5),
             aes(y = Re_imp_FuniW, color = "LowCov")) +
  
  geom_point(data = compare_reimp_Funi %>% filter(Coverage > 5),
             aes(y = Funiw.t, color = "RP old")) +
  
  geom_point(data = compare_reimp_Funi %>% filter(Coverage > 5),
             aes(y = Re_imp_FuniW, color = "RP re-imputed")) +
  
  geom_smooth(data = compare_reimp_Funi %>% filter(Coverage > 5),
              aes(y = Funiw.t, color = "RP old"),method = "lm") +
  
  geom_smooth(data = compare_reimp_Funi %>% filter(Coverage > 5),
              aes(y = Re_imp_FuniW, color = "RP re-imputed"),method = "lm") +
  
  scale_color_manual(name = element_blank(),
                     values = c(LowCov = "grey",
                                'RP old' = "gold2",
                                'RP re-imputed' = "grey50")) +
  theme_bw() +
  theme(text = element_text(size = 15)) +
  labs(y = "FuniW")

)


### Now to show increased spread of FuniW

compare_all_newFs=compare_reimp_Funi%>%
  mutate(F_group=case_when(
    Coverage<5 ~ 'Old FuniW',
    Coverage>5 ~ 'Re-imputed RP', 
    is.na(Coverage) ~ 'Survival Ids',
    .default = 'NA'
  ), 
  all='all')
    

Funi_dist=
  ggplot(compare_all_newFs,aes(y=Re_imp_FuniW, x=all, colour = F_group, shape = F_group))+
  geom_jitter(size=2, alpha=0.8, data = compare_all_newFs%>%filter(F_group=='Old FuniW'))+
  geom_jitter(size=2, alpha=0.8, data = compare_all_newFs%>%filter(F_group!='Old FuniW'))+
  theme_bw()+
  scale_colour_manual(values=c("grey","coral","coral"))+
  labs(y='FuniW')+
  theme(text=element_text(size = 15), 
        axis.title.x = element_blank(), 
        axis.text.x = element_blank(), 
        legend.title = element_blank())


## saving plots

ggsave('ID_surv/Calc_Fs/Funi_v_cov.png' , plot = Funi_v_cov)
ggsave('ID_surv/Calc_Fs/het_v_cov.png' , plot = het_v_cov)
ggsave('ID_surv/Calc_Fs/FuniDist.png' , plot = Funi_dist)


new_Funi%>%
  filter(Coverage<5)%>%
  distinct(RingId)%>%
  nrow()
