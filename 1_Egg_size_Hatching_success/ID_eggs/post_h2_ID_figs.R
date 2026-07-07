library(glmmTMB)
library(brms)
library(corpcor)
library(posterior)
library(viridis)

setwd("/Users/ahewett1/Documents")

vol=readRDS('ID_surv/Model_outputs/Eggs/volume_ID_GRM.RDS')
wid=readRDS('ID_surv/Model_outputs/Eggs/width_ID_GRM.RDS')
leng=readRDS('ID_surv/Model_outputs/Eggs/length_ID_GRM.RDS')

## get h2 and var explained func
get_h2_etc <- function(model) {
  
  draws = as_draws_df(model)
  
  # random intercept SD parameter names
  effects = names(ranef(model))
  pars = c(paste0("sd_", effects, "__Intercept"),"sigma")
  
  # variance draws for each component
  vars <- lapply(pars, function(p) draws[[p]]^2)
  names(vars) <- c(effects, "Residual")
  
  # total variance per posterior draw
  total_var <- Reduce('+', vars)
  
  # proportion of variance explained
  out <- lapply(names(vars), function(nm) {
    
    prop <- vars[[nm]] / total_var
    qs <- unname(quantile(prop, c(0.025, 0.975)))
    
    data.frame(
      effect = nm,
      Mean = mean(prop),
      Lwr = qs[1],
      Upr = qs[2]
    )
  })
  
  do.call(rbind, out)
}

## figs for ID
## getting 95% and 90% CIs for mother inbreeding depression 
fixed_effs_vol=brms::fixef(vol, pars = 'mother_FuniW', probs = c(0.025, 0.975, 0.05, 0.95))%>%
  as.data.frame()%>%
  add_column('Phenotype'='Egg Volume')

fixed_effs_width=brms::fixef(wid, pars = 'mother_FuniW', probs = c(0.025, 0.975, 0.05, 0.95))%>%
  as.data.frame()%>%
  add_column('Phenotype'='Egg Width')

fixed_effs_length=brms::fixef(leng, pars = 'mother_FuniW', probs = c(0.025, 0.975, 0.05, 0.95))%>%
  as.data.frame()%>%
  add_column('Phenotype'='Egg Length')

all_ID_mum=rbind(fixed_effs_length, fixed_effs_vol)%>%
  rbind(fixed_effs_width)

ggplot(all_ID_mum, aes(y = Estimate, x = Phenotype)) +
  geom_pointrange(aes(ymin = `Q2.5`, ymax = `Q97.5`), linewidth = 1 ) +
  geom_pointrange(aes(ymin = `Q5`, ymax = `Q95`), fatten = 10, linewidth=3)+
  coord_flip()+
  geom_hline(yintercept = 0, lty=2)+
  theme_minimal()


## var explained plot


vol_h2=get_h2_etc(vol)%>%
  add_column(trait="Egg Volume")

length_h2=get_h2_etc(wid)%>%
  add_column(trait="Egg Height") ## 

width_h2=get_h2_etc(leng)%>%
  add_column(trait="Egg Width") ## d

all_h2=vol_h2%>% ## df for plotting 
  rbind(length_h2)%>%
  rbind(width_h2)

all_h2$effect = factor(
  all_h2$effect,
  levels = c("Residual","BornClutchId", "Season","FemaleRing"))

var=ggplot(all_h2, aes(fill=effect, y=Mean, x=1)) + 
  facet_wrap(~trait)+
  geom_bar(position="stack", stat="identity")+
  scale_fill_viridis(discrete = T, direction = -1, option = 'magma', begin=0.1, end = 0.96) +
  theme_bw()+
  theme(text = element_text(size = 15), 
        axis.title.x = element_blank(),
        legend.text = element_text(size = 15),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())+
  labs(fill="Variance \ncomponents", y="Proportion of variance explained")

var
