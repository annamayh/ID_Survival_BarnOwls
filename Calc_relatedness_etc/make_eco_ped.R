

owl_birb=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Bird.csv", header = T)%>%
  select(BirdId, RingId, BornClutchId, PhenotypeSex)


clutch=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Clutch.csv")%>%
    select(Id, Season, MaleRing, FemaleRing)%>%
    rename(BornClutchId = Id)


ped=owl_birb%>%
  left_join(clutch, by = c('BornClutchId'))%>%
  mutate(Sex=case_when(
    PhenotypeSex=='Male' ~ 1, 
    PhenotypeSex=='Female' ~ 2,
    TRUE ~ 3
  ))%>%
  select(RingId, MaleRing, FemaleRing, Sex)%>%
  mutate(Sex = case_when(
      # anyone used as a father must be male
      RingId %in% MaleRing ~ 1,
      # anyone used as a mother must be female
      RingId %in% FemaleRing ~ 2,
      # otherwise keep existing sex
      TRUE ~ Sex))


saveRDS(ped, file = 'Barn_owl_general/Eco_Pedigree_05_2026.RDS')
