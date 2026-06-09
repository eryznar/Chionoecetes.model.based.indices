# PURPOSE: to run model DHARMa residual diagnostics for maturity models (they should already have passed sanity())

# Author: Emily Ryznar

# NOTES:

# LOAD LIBS/PARAMS ------
source("./Scripts/Sourced scripts/load_libs_params.R")

# DIAGOSTIC FUNCTION ----
plot.resids <- function(model, species){
  mod <- readRDS(paste0(model.dir, species, " models/", model))
  mod_name <- sub("_sdmTMB\\.rda$", "", model)
  
  print(paste("DHARMa for", mod_name))
  
  resids <- simulate(mod, nsim = 300, type = "mle-mvn") |>
    dharma_residuals(mod, return_DHARMa = TRUE)
  
  dat <- cbind(mod$data, DHARMa_resid = resids$scaledResiduals)
  
  rr_yr <- dat %>%
    group_by(YEAR) %>%
    arrange(DHARMa_resid, .by_group = TRUE) %>%
    mutate(
      n        = n(),
      expected = ppoints(n),
      observed = sort(DHARMa_resid)
    ) %>%
    ungroup()
  
  by_yr <- ggplot() +
    theme_bw() +
    geom_point(
      data = rr_yr,
      mapping = aes(expected, observed),
      size = 1, fill = "black"
    ) +
    geom_abline(slope = 1, intercept = 0, color = "red", linewidth = 1) +
    ylab("observed") +
    xlab("expected") +
    facet_wrap(~YEAR) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    theme(
      axis.text  = element_text(size = 12),
      axis.title = element_text(size = 12),
      strip.text = element_text(size = 12)
    ) +
    ggtitle(paste(species, mod_name))
  
  dat2 <- dat %>%
    group_by(STATION_ID) %>%
    mutate(
      LONGITUDE = mean(LONGITUDE),
      LATITUDE  = mean(LATITUDE)
    ) %>%
    ungroup()
  
  by_yr_sp <- ggplot(dat2, aes(LONGITUDE, LATITUDE, fill = DHARMa_resid)) +
    geom_point(shape = 21, size = 1.75, stroke = NA) +
    facet_wrap(~YEAR) +
    scale_fill_gradient2(midpoint = 0.5) +
    theme_bw() +
    theme(
      legend.position  = "bottom",
      legend.direction = "horizontal",
      strip.text       = element_text(size = 10)
    ) +
    ggtitle(paste(species, mod_name))
  
  list(
    mod_name = mod_name,
    by_yr    = by_yr,
    by_yr_sp = by_yr_sp
  )
}

# SNOW RESIDUALS ----
# Load model
snow_mods <- list.files(paste0(model.dir, "Snow models/"))

snow_mods %>%
  purrr::map(~plot.resids(.x, "Snow")) -> snow_resids

names(snow_resids) <- sub("_sdmTMB\\.rda$", "", snow_mods)

# Check residuals
snow_resids$`Large male_biomass`$by_yr # do residuals follow 1-1 line by year?
snow_resids$`Mature female_biomass`$by_yr # do residuals follow 1-1 line by year?

snow_resids$`Large male_biomass`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
snow_resids$`Mature female_biomass`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?


# TANNER RESIDUALS ----
# Load model
tanner_mods <- list.files(paste0(model.dir, "Tanner models/"))

tanner_mods %>%
  purrr::map(~plot.resids(.x, "Tanner")) -> tanner_resids

names(tanner_resids) <- sub("_sdmTMB\\.rda$", "", tanner_mods)

# Check residuals
# Males
tanner_resids$`Male_biomass_pre1982`$by_yr # do residuals follow 1-1 line by year?
tanner_resids$`Male_abundance_pre1982`$by_yr # do residuals follow 1-1 line by year?
tanner_resids$`Male_biomass_post1982`$by_yr # do residuals follow 1-1 line by year?
tanner_resids$`Male_abundance_post1982`$by_yr # do residuals follow 1-1 line by year?

tanner_resids$`Male_biomass_pre1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
tanner_resids$`Male_abundance_pre1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
tanner_resids$`Male_biomass_post1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
tanner_resids$`Male_abundance_post1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?

# Mature females
tanner_resids$`Mature female_biomass_pre1982`$by_yr # do residuals follow 1-1 line by year?
tanner_resids$`Mature female_abundance_pre1982`$by_yr # do residuals follow 1-1 line by year?
tanner_resids$`Mature female_biomass_post1982`$by_yr # do residuals follow 1-1 line by year?
tanner_resids$`Mature female_abundance_post1982`$by_yr # do residuals follow 1-1 line by year?

tanner_resids$`Mature female_biomass_pre1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
tanner_resids$`Mature female_abundance_pre1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
tanner_resids$`Mature female_biomass_post1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
tanner_resids$`Mature female_abundance_post1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?

# Immature females
tanner_resids$`Immature female_biomass_pre1982`$by_yr # do residuals follow 1-1 line by year?
tanner_resids$`Immature female_abundance_pre1982`$by_yr # do residuals follow 1-1 line by year?
tanner_resids$`Immature female_biomass_post1982`$by_yr # do residuals follow 1-1 line by year?
tanner_resids$`Immature female_abundance_post1982`$by_yr # do residuals follow 1-1 line by year?

tanner_resids$`Immature female_biomass_pre1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
tanner_resids$`Immature female_abundance_pre1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
tanner_resids$`Immature female_biomass_post1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?
tanner_resids$`Immature female_abundance_post1982`$by_yr_sp # do residuals look uniformly distributed in space and across years (no clustering)?

