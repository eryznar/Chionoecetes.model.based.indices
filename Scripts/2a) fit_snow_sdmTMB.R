# PURPOSE: to fit sdmTMB models to snow crab abundance

# Author: Emily Ryznar

# NOTES:


# LOAD LIBS/PARAMS -----
source("./Scripts/Sourced scripts/load_libs_params.R")

# LOAD CPUE DATA -----
snow_cpue <-  read.csv("./Data/snow_cpue.csv") %>% 
  dplyr::select(!X) %>%
  st_as_sf(., coords = c("LONGITUDE", "LATITUDE"), crs = "+proj=longlat +datum=WGS84") %>% # make spatial
  st_transform(., crs = "+proj=utm +zone=2") %>% # transform to utm
  cbind(st_coordinates(.)) %>%
  as.data.frame(.) %>%
  mutate(LATITUDE = Y/1000, # scale to km so values don't get too large
         LONGITUDE = X/1000,
         YEAR_F = as.factor(YEAR))

# FIT LARGE MALE SDMTMB (BIOMASS ONLY)-----
# Filter to category
lgmale_cpue <- snow_cpue %>%
  filter(CATEGORY == "Large male")

# Make mesh
lgmale_msh <- sdmTMB::make_mesh(lgmale_cpue, c("LONGITUDE","LATITUDE"), n_knots = 90, type = "kmeans")

# Specify extra time
xtra.time <- c(2020) # missing years across all size bins

# Fit models (model parameters have already been vetted as the "best")
lgmale_bio<- sdmTMB(CPUE_KG_KM ~ 0 + YEAR_F, #the 0 is there so there is a factor predictor for each time slice
             spatial = "on",
             spatiotemporal = "iid",
             mesh = lgmale_msh,
             family = delta_gamma(type = "poisson-link"),
             time = "YEAR",
             anisotropy = TRUE,
             extra_time = xtra.time,
             data = lgmale_cpue,
             silent = FALSE)

sanity(lgmale_bio)

saveRDS(lgmale_bio, paste0(model.dir, "Snow models/Large male_biomass_sdmTMB.rda"))

# FIT MATURE FEMALE SDMTMB (BIOMASS ONLY)-----
# Filter to category
matfem_cpue <- snow_cpue %>%
  filter(CATEGORY == "Mature female")

# Make mesh
matfem_msh <- sdmTMB::make_mesh(matfem_cpue, c("LONGITUDE","LATITUDE"), n_knots = 50, type = "kmeans")

# Specify extra time
xtra.time <- c(2020) # missing years across all size bins

# Fit models (model parameters have already been vetted as the "best")
matfem_bio<- sdmTMB(CPUE_KG_KM ~ 0 + YEAR_F, #the 0 is there so there is a factor predictor for each time slice
                    spatial = "on",
                    spatiotemporal = "iid",
                    mesh = matfem_msh,
                    family = tweedie(link = "log"),
                    time = "YEAR",
                    anisotropy = TRUE,
                    extra_time = xtra.time,
                    data = matfem_cpue,
                    silent = FALSE)

sanity(matfem_bio)

saveRDS(matfem_bio, paste0(model.dir, "Snow models/Mature female_biomass_sdmTMB.rda"))





# Filter to function params
data2 <- snow_cpue %>%
  filter(CATEGORY == "Mature female")

# Make mesh
snow.msh <- sdmTMB::make_mesh(data2, c("LONGITUDE","LATITUDE"), n_knots = 50, type = "kmeans")

# Specify extra time
xtra.time <- c(2020) # missing years across all size bins

# Fit models (model parameters have already been vetted as the "best")
bio<- sdmTMB(CPUE ~ 0 + YEAR_F, #the 0 is there so there is a factor predictor for each time slice
             spatial = "on",
             spatiotemporal = "iid",
             mesh = snow.msh,
             family = tweedie(link = "log"),
             time = "YEAR",
             anisotropy = TRUE,
             extra_time = xtra.time,
             data = data2,
             silent = FALSE)
