# PURPOSE: to fit sdmTMB models to Tanner abundance/biomass

# Author: Emily Ryznar

# NOTES:


# LOAD LIBS/PARAMS -----
source("./Scripts/Sourced scripts/load_libs_params.R")

# LOAD CPUE DATA -----
tanner_cpue <-  read.csv("./Data/tanner_cpue.csv") %>% 
                  dplyr::select(!X) %>%
                  st_as_sf(., coords = c("LONGITUDE", "LATITUDE"), crs = "+proj=longlat +datum=WGS84") %>% # make spatial
                  st_transform(., crs = "+proj=utm +zone=2") %>% # transform to utm
                  cbind(st_coordinates(.)) %>%
                  as.data.frame(.) %>%
                  mutate(LATITUDE = Y/1000, # scale to km so values don't get too large
                         LONGITUDE = X/1000,
                         YEAR_F = as.factor(YEAR),
                         PERIOD = case_when(YEAR <1982 ~ "pre1982",
                                            TRUE ~ "post1982"))

# TANNER SDMTMB FUNCTION ----
fit.tanner.sdmTMB <- function(data, category, period){
  # Filter to function params
  data2 <- data %>%
            filter(CATEGORY == category, PERIOD == period)
  
  # Make mesh
  tan.msh <- sdmTMB::make_mesh(data2, c("LONGITUDE","LATITUDE"), n_knots = 50, type = "kmeans")
  
  # Specify extra time
  xtra.time <- c(2020) # missing years across all size bins
  
  # Fit models (model parameters have already been vetted as the "best")
  print(paste0("Fitting abundance model (", category, ", ", period, ")"))
  abund <- sdmTMB(CPUE_KM ~ 0 + YEAR_F, #the 0 is there so there is a factor predictor for each time slice
                  spatial = "on",
                  spatiotemporal = "iid",
                  mesh = tan.msh,
                  family = delta_gamma(type = "poisson-link"),
                  time = "YEAR",
                  anisotropy = TRUE,
                  extra_time = xtra.time,
                  data = data2)
  
  sanity(abund)
  
  saveRDS(abund, paste0(model.dir, "Tanner models/", category, "_abundance_", period, "_sdmTMB.rda"))
  
  print(paste0("Fitting biomass model (", category, ", ", period, ")"))
  bio <- sdmTMB(CPUE_KG_KM ~ 0 + YEAR_F, #the 0 is there so there is a factor predictor for each time slice
                spatial = "on",
                spatiotemporal = "iid",
                mesh = tan.msh,
                family = delta_gamma(type = "poisson-link"),
                time = "YEAR",
                anisotropy = TRUE,
                extra_time = xtra.time,
                data = data2)

  
  sanity(bio)
  
  saveRDS(bio, paste0(model.dir, "Tanner models/", category, "_biomass_", period, "_sdmTMB.rda"))
}

# FIT SDMTMB ----
# Map function over categories and periods, running sanity() and saving each model (check each for passing sanity!) ----
cats <- c("Male", "Mature female", "Immature female")

cats %>%
  purrr::map(~fit.tanner.sdmTMB(tanner_cpue, .x, "pre1982")) -> pre1982.fits

cats %>%
  purrr::map(~fit.tanner.sdmTMB(tanner_cpue, .x, "post1982")) -> post1982.fits
