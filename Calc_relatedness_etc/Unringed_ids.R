## linking unringed ids to birdIds


new_FuniW=read.table("ID_surv/Calc_Fs/FuniW_allswiss_ReimpRP_goodSS_5_2026.txt", sep=',', header = T) %>%## updated with new re-imp ids
  filter(Funiw.t>-0.2) ## probably migrant but strange 

grm=readRDS("ID_surv/pheno_dfs/GRM_AllSwiss_5_2026.RDS")

# for all the birds in the database 1427 of them have no ringId (but they do have a birdId)
# now we need to link the genetic blood sample to the bird id in the database
unringed_ids=read.csv("Barn_owl_general/Data_base_dfs/03_2026_export/BarnOwls_Legacy_20260323171334_Bird.csv", header = T)%>% ## life hist info
  select(BirdId, RingId, Mark, HatchDate, DeathDate,
         BornClutchId, RaisedClutchId)%>%
  filter(RingId=='')
