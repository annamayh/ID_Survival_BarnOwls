### Egg size ###
library(glmmTMB)
library(brms)
library(tidyverse)

fledge_df=read.table("ID_surv/full_df_fledge_surv.txt",sep=",", header=T)


egg_indivs$mother_status=as.factor(egg_indivs$mother_status)
