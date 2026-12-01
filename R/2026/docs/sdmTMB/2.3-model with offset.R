
library(tidyverse)
library(sdmTMB)
library(sf)
library(DHARMa)

setwd("R/2026")
source("0.0_settings.R")
setwd("../..")
#df2 <- readRDS("data/2026/PL_Bongo_Scomber_eggs_larvae_Counts_L2_2026.RDS")
 load("data/2026/eggt1.RData")
df2 <- eggt1

df2$station <- as.factor(df2$station)

df2$date <- as.Date(paste(df2$year,df2$month,df2$day,sep='-'))
df2$day_of_year <- lubridate::yday(df2$date)

mesh <- readRDS(paste0("data/2026/INLA/mesh150km_2026_trajet1.rds"))
#not compatible with sdmTMB
Water.lcc<- st_read(paste0("data/",year,"/INLA/prediction_grid_area",year,"_trajet",trajet,".shp"))


eggt1a<- df2 %>%  st_as_sf(coords=c("longitude", "latitude"), crs=4326, remove=F) %>% 
  st_transform(crs=st_crs(Water.lcc))


eggt1b<- bind_cols(eggt1a %>%  st_drop_geometry(), st_coordinates(eggt1a)/1000) %>% 
  mutate(fstation =as.factor(station),
         fyear=as.factor(year))

mesh <- sdmTMB::make_mesh(
  eggt1b, c("X", "Y"),
  fmesher_func = fmesher::fm_mesh_2d_inla,
  cutoff = 8, # minimum triangle edge length
  max.edge = c(40, 80), # inner and outer max triangle lengths
  offset = c(10, 80))
plot(mesh)
#### family ####
#------------#

#----nbinom---#
fit1 <- sdmTMB(maq_eggs_stage1 ~ 1,
               data=eggt1b,
               mesh=mesh,
               #offset = log(df2$effort),
               time = 'year',
               family = delta_gamma(),
               spatial = 'on',
               spatiotemporal = 'iid'
)

sanity(fit1)
tidy(fit1)

set.seed(123)
dharma <- simulate(fit1, nsim = 2000, type = "mle-mvn",refit = TRUE) |>
  dharma_residuals(fit1, return_DHARMa = TRUE)
plot(dharma)
DHARMa::testZeroInflation(dharma)
DHARMa::testDispersion(dharma)

#Residuals
rq_res <- residuals(fit1,type='mle-mvn') # randomized quantile residuals
qqnorm(rq_res);abline(0, 1)

fit1$data$resid <- residuals(fit1)


#############Fit 2##########
fit2 <- sdmTMB(maq_eggs_stage1 ~ 1+
                (1|station)
               ,
               data=eggt1b,
               mesh=mesh,
               #offset = log(df2$effort),
               time = 'year',
               family = delta_gamma(),
               spatial = 'on',
               spatiotemporal = 'iid'
)

sanity(fit2)

my.year=2026
loc_egg1 <- make_boundary(dat = eggt1, year=my.year, trajet = 1)

grid<- readRDS("data/2026/INLA/prediction_grid_station2026.RDS") |>  mutate(X=X.m/1000, Y=Y.m/1000) |>  dplyr::select(year, X, Y)

grids<- grid |> summarize(X.min=min(X),X.max=max(X), Y.min=min(Y), Y.max=max(Y))
rg<- raster(xmn=grids$X.min*1000, xmx=grids$X.max*1000,
       ymn=grids$Y.min*1000, ymx=grids$Y.max*1000, res= 10000, crs=32198)

rg_sf<- st_as_sf(rasterToPoints(rg, spatial=T))

coords <- st_intersection(rg_sf, Water.lcc) |>
  st_coordinates() |>
  as_tibble() |>
  mutate(
    X = X / 1000,
    Y = Y / 1000
  )

grid.cyear <- coords |>
  crossing(year = unique(eggt1$year))

pred2 <- predict(
  fit1,
  newdata=grid.cyear,
  #offset = rep(0, nrow(grid)),
  re_form_iid = NA,
  return_tmb_object = TRUE
)
spawning.season=read.delim("results/2026/spawning/table_nlmeAR_2026.txt") |>  dplyr::select(year, prob_at_med)

index_data2 <- left_join(data.frame(year=1979:2026),left_join(get_index(pred2, area = 10000, bias_correct = TRUE),
                         spawning.season) |>  mutate(TEP=est/prob_at_med))

nrow(coords)*10000 #= #7 770 000 m2
#7770000 /6.945^10 There is a difference in surface??


par(mfrow=c(2,2))
index_data2%>%ggplot(aes(x=year,y=TEP))+geom_line()+geom_point()+ylim(c(0,max(index_data2$TEP)))#without stations

DHARMa::testZeroInflation(dharma)
DHARMa::testDispersion(dharma)
  
  


