## Hatching success and egg number ID ##
library(tidyverse)
library(glmmTMB)
library(ggeffects)
setwd("/Users/ahewett1/Documents")## for now we'll ise the old school way


full_hatching_success_df=read.table("ID_surv/egg_hatching_success.txt",sep=",", header=T)
full_hatching_success_df$mother_status=as.factor(full_hatching_success_df$mother_status)
full_hatching_success_df$Id=as.factor(full_hatching_success_df$Id)
full_hatching_success_df$Season=as.factor(full_hatching_success_df$Season)

full_hatching_success_df$Month=as.numeric(full_hatching_success_df$Month)
full_hatching_success_df$month_sq=as.numeric(full_hatching_success_df$month_sq)

table(full_hatching_success_df$mother_status)
# Adult   Naive Unknown 
# 358     189      28 

ggplot(full_hatching_success_df, aes(x=perc_hatched))+
  geom_histogram(bins = 20,  fill="#69b3a2", color="black")+
  theme_linedraw()+
  labs(x='Survival percentage', y='Count')+
  theme(text=element_text(size=15))



############################################################################################################

## using ordered beta 
mod2.3=glmmTMB(perc_hatched ~ 1 + mother_FROH + mother_status + Month + month_sq +  (1|Season) , data = full_hatching_success_df, 
               family = ordbeta(), weights = BornEggs)
summary(mod2.3) 

predict_response(mod2.3, terms = 'mother_FROH')


mod2.4=glmmTMB(perc_hatched ~ 1 + mother_FROH + father_FROH + mother_status + Month + month_sq +  (1|Season) , data = full_hatching_success_df, 
               family = ordbeta(), weights = BornEggs)
summary(mod2.4) 

############################################################################################################



mod1.2=glmmTMB(perc_hatched ~ 1 + mother_FROH + mother_status + (1|Season) , data = full_hatching_success_df, 
               family = ordbeta, weights = BornEggs)
summary(mod1.2) 


mod1.3=glmmTMB(perc_hatched ~ 1 + mother_FROH + BornEggs + (1|Season) , data = full_hatching_success_df, 
               family = ordbeta)
summary(mod1.3) 



### Building up complexity
mod1.2.1=glmmTMB(perc_hatched ~ 1 + mother_FROH + mother_status + (1|Season) , data = full_hatching_success_df, 
               family = ordbeta, weights = BornEggs)
summary(mod1.2.1) 

mod1.2.2=glmmTMB(perc_hatched ~ 1 + mother_FROH + mother_status + Month + (1|Season) , data = full_hatching_success_df, 
                 family = ordbeta, weights = BornEggs)
summary(mod1.2.2) 


mod1.2.3=glmmTMB(perc_hatched ~ 1 + mother_FROH + mother_status + Month + month_sq + (1|Season) , data = full_hatching_success_df, 
                 family = ordbeta, weights = BornEggs)
summary(mod1.2.3) 

predict_1.2.3=predict_response(mod1.2.3, terms = 'mother_FROH')%>%
  as.data.frame()

mum_hatch=ggplot(predict_1.2.3, aes(x = x, y = predicted)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              alpha = 0.2) +
  geom_line(linewidth = 1) +
  labs(x = "Mother Inbreeding coefficient",
       y = "Predicted proportion hatched") +
  theme_classic()+
  theme(text=element_text(size=16))

ggsave(mum_hatch,
       file = "presentations/mum_hatch.pdf",
       width = 5,
       height = 4)




## with father

mod2.1=glmmTMB(perc_hatched ~ 1 + mother_FROH + father_FROH + mother_status + Month + month_sq + (1|Season) , data = full_hatching_success_df, 
                 family = ordbeta, weights = BornEggs)
summary(mod2.1) 
predict_response(mod2.1, terms = 'mother_FROH')

predict_mod2.1=predict_response(mod2.1, terms = 'father_FROH')%>%
  as.data.frame()

dad_hatch=ggplot(predict_mod2.1, aes(x = x, y = predicted)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              alpha = 0.2) +
  geom_line(linewidth = 1) +
  labs(x = "Fathers Inbreeding coefficient",
       y = "Predicted proportion hatched") +
  theme_classic()+
  theme(text=element_text(size=16))

ggsave(dad_hatch,
       file = "presentations/dad_hatch.pdf",
       width = 5,
       height = 4)



#### with funi


mod3.1=glmmTMB(perc_hatched ~ 1 + mother_FROH + mother_status + Month + month_sq + (1|Season) , data = full_hatching_success_df, 
               family = ordbeta, weights = BornEggs)
summary(mod3.1) 

predict_response(mod3.1, terms = 'mother_FuniW')

## checking non-sig mother is because of sample size


mod4=glmmTMB(perc_hatched ~ 1 + mother_FROH + mother_status + Month + month_sq + (1|Season) , data = full_hatching_success_df%>%
               filter(!is.na(father_FROH)), 
                 family = ordbeta, weights = BornEggs)
summary(mod4) 

