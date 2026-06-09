# PURPOSE: 
# To get updated survey CPUE data by year for model fitting

# Notes:

# LOAD LIBS/PARAMS -----
source("./Scripts/Sourced scripts/load_libs_params.R")

# Set channel
channel <- "API"

# Set recent year
current_yr <- 2025

# GET SNOW SURVEY SPECIMEN DATA FROM CRABPACK ----
# Pull specimen data
species <- "SNOW"
snow_specimen <- crabpack::get_specimen_data(species = species,
                                             region = "EBS",
                                             years = 1980:current_yr,
                                             channel = channel)

saveRDS(snow_specimen, "./Data/snow_survey_specimenEBS.rda")
snow_specimen <- readRDS("./Data/snow_survey_specimenEBS.rda")

# Calculate per-station CPUE for snow assessment categories (Large males (>=95), mature females)
snow_cpue <- rbind(crabpack::calc_cpue(crab_data = snow_specimen,
                                    species = species,
                                    region = "EBS",
                                    years = 1980:current_yr,
                                    sex = "male",
                                    size_min = 95) %>%
                        mutate(CATEGORY = "Large male") %>%
                        dplyr::select(!SEX_TEXT),
                      crabpack::calc_cpue(crab_data = snow_specimen,
                                    species = species,
                                    region = "EBS",
                                    years = 1980:current_yr,
                                    crab_category = "mature_female") %>%
                        mutate(CATEGORY = "Mature female")) %>%
              mutate(CPUE_KM = CPUE/3.429904, # num crab per nmi2 to km2
                     CPUE_KG_KM = (CPUE_MT * 1000)/3.429904)# crab kg per km2

write.csv(snow_cpue, "./Data/snow_cpue.csv")

# Calculate design-based biomass (for comparison later)
snow_biomass <- rbind(crabpack::calc_bioabund(crab_data = snow_specimen,
                                              species = species,
                                              region = "EBS",
                                              years = 1980:current_yr,
                                              sex = "male",
                                              size_min = 95) %>%
                                          mutate(CATEGORY = "Large male") %>%
                                          dplyr::select(!SEX_TEXT),
                      crabpack::calc_bioabund(crab_data = snow_specimen,
                                              species = species,
                                              region = "EBS",
                                              years = 1980:current_yr,
                                              crab_category = "mature_female") %>%
                                            mutate(CATEGORY = "Mature female")) %>%
                                          dplyr::select(c(SPECIES, YEAR, REGION, DISTRICT, TOTAL_AREA, BIOMASS_MT,
                                                          BIOMASS_MT_CI, CATEGORY))

write.csv(snow_biomass, "./Data/snow_biomass.csv")


# GET TANNER SURVEY SPECIMEN DATA FROM CRABPACK ----
# Pull specimen data
species <- "TANNER"
tanner_specimen <- crabpack::get_specimen_data(species = species,
                                             region = "EBS",
                                             years = 1975:current_yr,
                                             channel = channel)

saveRDS(tanner_specimen, "./Data/tanner_survey_specimenEBS.rda")
tanner_specimen <- readRDS("./Data/tanner_survey_specimenEBS.rda")

# Calculate per-station CPUE for tanner assessment categories (All males, immature females, mature females (all > 25mm))
tanner_cpue <- rbind(crabpack::calc_cpue(crab_data = tanner_specimen,
                                       species = species,
                                       region = "EBS",
                                       years = 1975:current_yr,
                                       sex = "male",
                                       size_min = 25) %>%
                     mutate(CATEGORY = "Male") %>%
                     dplyr::select(!SEX_TEXT),
                   crabpack::calc_cpue(crab_data = tanner_specimen,
                                       species = species,
                                       region = "EBS",
                                       years = 1975:current_yr,
                                       crab_category = "mature_female",
                                       size_min = 25) %>%
                     mutate(CATEGORY = "Mature female"),
                   crabpack::calc_cpue(crab_data = tanner_specimen,
                                       species = species,
                                       region = "EBS",
                                       years = 1975:current_yr,
                                       crab_category = "immature_female",
                                       size_min = 25) %>%
                     mutate(CATEGORY = "Immature female")) %>%
                    mutate(CPUE_KM = CPUE/3.429904, # num crab per nmi2 to km2
                           CPUE_KG_KM = (CPUE_MT * 1000)/3.429904) # crab kg per km2

write.csv(tanner_cpue, "./Data/tanner_cpue.csv")

# Calculate design-based biomass (for comparison later)
tanner_bioabund <- rbind(crabpack::calc_bioabund(crab_data = tanner_specimen,
                                             species = species,
                                             region = "EBS",
                                             years = 1975:current_yr,
                                             sex = "male",
                                             size_min = 25) %>%
                           mutate(CATEGORY = "Male") %>%
                           dplyr::select(!SEX_TEXT),
                         crabpack::calc_bioabund(crab_data = tanner_specimen,
                                             species = species,
                                             region = "EBS",
                                             years = 1975:current_yr,
                                             crab_category = "mature_female",
                                             size_min = 25) %>%
                           mutate(CATEGORY = "Mature female"),
                         crabpack::calc_bioabund(crab_data = tanner_specimen,
                                             species = species,
                                             region = "EBS",
                                             years = 1975:current_yr,
                                             crab_category = "immature_female",
                                             size_min = 25) %>%
                           mutate(CATEGORY = "Immature female")) %>%
  dplyr::select(c(SPECIES, YEAR, REGION, DISTRICT, TOTAL_AREA, ABUNDANCE, ABUNDANCE_CI, BIOMASS_MT,
                  BIOMASS_MT_CI, CATEGORY))

write.csv(tanner_bioabund, "./Data/tanner_bioabund.csv")
