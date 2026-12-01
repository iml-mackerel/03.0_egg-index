
setwd("R/2026")
source("0.0_settings.R")
my.year=2026
lookup <-  read.delim(paste0("../../data/lookup_station_egg.txt"))


test<- read.delim(file=paste0("../../data/2026/PL_Bongo_Herring_larvae_Counts_n_nm2_L2_2026.tsv"))
test2<- test |>  distinct(year, latitude, longitude) |>  st_as_sf(coords=c("longitude", "latitude"),crs=4326)
test<- read.delim(file=paste0("../../data/2026/PL_Bongo_SampleID_2026.tsv")) %>%
  mutate(
    across(c(year, latitude, longitude), as.numeric)
  ) |>  dplyr::select(year, latitude, longitude) |>  distinct() |>  
  filter(!is.na(latitude), !is.na(longitude)) |>  
  st_as_sf(coords=c("longitude", "latitude"),crs=4326)



basemap2 + geom_sf(data=test) +coord_sf(xlim=c(-66.5,-60), ylim=c(45.5,49.5))  + facet_wrap(~year)


test<- read.delim(file=paste0("../../data/2026/PL_Bongo_SampleID_2026.tsv"))
test2<- test |>  filter(year %in% 2006:2008)  |> mutate(across(
  where(is.character),
  ~ iconv(.x, from = "", to = "ASCII//TRANSLIT", sub = ""))) |> mutate(
    across(c(year, latitude, longitude), as.numeric)
  ) |>  dplyr::select(year, collector_station_name,latitude, longitude, mission_name) |>  distinct() |>  
  filter(!is.na(latitude), !is.na(longitude),
         !grepl(mission_name, pattern="poisson"),
         !grepl(mission_name, pattern="capelan"),
         !collector_station_name %in% lookup$station,
         !grepl(collector_station_name, pattern="a"),
         !grepl(collector_station_name, pattern="b")) |>  
  st_as_sf(coords=c("longitude", "latitude"),crs=4326)
                  

basemap2 + geom_sf(data=test2) +coord_sf(xlim=c(-66.5,-60), ylim=c(45.5,49.5))  + facet_wrap(~year)

    
ntb<- read.delim(file=paste0("../../data/2026/PL_Bongo_SampleID_2026.tsv")) |>
  filter(year %in% 2006:2008)  |> mutate(across(
    where(is.character),
    ~ iconv(.x, from = "", to = "ASCII//TRANSLIT", sub = ""))) |> mutate(
      across(c(year, latitude, longitude), as.numeric)
    ) |>   
  filter(!is.na(latitude), !is.na(longitude),
         !grepl(mission_name, pattern="poisson"),
         !grepl(mission_name, pattern="capelan"),
         !collector_station_name %in% lookup$station,
         !grepl(collector_station_name, pattern="a"),
         !grepl(collector_station_name, pattern="b")) 

counts= read.delim(file=paste0("../../data/2026/PL_Bongo_Counts_L0_2026.tsv")) 

ntb_h<- merge(ntb, counts |>  filter(sample_id %in% ntb$sample_id,
                                     taxonomic_name=="Clupea harengus"))


basemap2 + geom_sf(data=ntb_h, aes(size=counts)) +coord_sf(xlim=c(-66.5,-60), ylim=c(45.5,49.5))  + facet_wrap(~year)

write.table(ntb_h,"../../data/2026/Northernberland_herring_2006_200.tsv", row.names=F, sep="\t", dec=".")
