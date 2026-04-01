# How do water variable relate/affect species richness?

habitat <- read.csv("habitat_matrix_yukon.csv")

#Keep only water chemistry rows

water_quality <- habitat %>%
  mutate(Type = trimws(Type)) %>%
  filter(Type == "Water Chemistry")

nrow(water_quality)

# average all samples by 'Site' and 'Variable'
# note, not grouping by year
water_means <- water_quality %>%
  group_by(Site, Variable) %>%
  summarise(MeanValue = mean(Value, na.rm = TRUE),
            .groups = "drop")
print(water_means)

water_site <- water_means %>%
  pivot_wider(names_from = Variable,
              values_from = MeanValue)

head(water_site)

#----------------------------------------------------

benthic <- read.csv("benthic_matrix_yukon.csv")
#check sampling effort
benthic %>%
  group_by(Site) %>%
  summarise(TotalIndividuals = sum(Count))

# building a 'Site' x 'Genus'
# filter(!is.na(Genus) -> removes missing genus names
# summarise(Abundance...) -> adds up all count values for each Site-Genus
#pivot_wider -> makes one row per 'Site' and one column per 'Genus'
# this yields total abundance across all sampling events at that site
benthic_wide <- benthic %>%
  filter(!is.na(Genus),
         Genus != "") %>%
  group_by(Site, Genus) %>%
  summarise(Abundance = sum(Count, na.rm = TRUE), .groups ="drop") %>%
  pivot_wider(names_from = Genus,
              values_from = Abundance,
              values_fill = 0)

# convert the wide table into a matrix
# benthic_wide$Site -> grabs the first column 'Site' as a vector like c("BISY-001", etc)
# as.matrix() converts into numeric matrix, benthic_wide[, -1] means all rows, all columns except the first one
site_names <- benthic_wide$Site
benthic_matrix <- as.matrix(benthic_wide[ , -1])
rownames(benthic_matrix) <- site_names
storage.mode(benthic_matrix) <- "integer"

#------------------------------------------

# calculate rarefied richness
sample_n <- 50

totals <- rowSums(benthic_matrix)
benthic_matrix_good <- benthic_matrix[totals >= sample_n, , drop = FALSE]

# rarefied richness
rarefied_richness <- rarefy(benthic_matrix_good, sample = sample_n)

# turn into dataframe
rarefied_df <- data.frame(
  Site = names(rarefied_richness),
  RarefiedRichness = as.numeric(rarefied_richness)
)

#head(rarefied_richness)

# Join rarefied richness with all water variables
richness_all <- rarefied_df %>%
  inner_join(water_site, by = "Site")

# so that slopes will represent standardized effect sizes
richness_all_scaled <- richness_all %>%
  mutate(across(-c(Site, RarefiedRichness), scale))

# screen numeric water variables

candidate_vars <- richness_all %>%
  select(-Site, -RarefiedRichness) %>%
  select(where(is.numeric)) %>%
  names()

screen_results <- purrr::map_dfr(candidate_vars, function(v) {
  
  dat <- richness_all_scaled %>%
    select(RarefiedRichness, all_of(v)) %>%
    drop_na()
  
  # skip variables with too few observations or no variation
  if (nrow(dat) < 30 || sd(dat[[v]], na.rm = TRUE) == 0) {
    return(NULL)
  }
  
  # use backticks because some variable names contain dashes
  fit <- lm(as.formula(paste0("RarefiedRichness ~ `", v, "`")), data = dat)
  
  tid <- broom::tidy(fit) %>%
    dplyr::filter(term != "(Intercept)")
  
  gl <- broom::glance(fit)
  
  tibble::tibble(
    variable = v,
    n = nrow(dat),
    estimate = tid$estimate,
    std.error = tid$std.error,
    statistic = tid$statistic,
    p.value = tid$p.value,
    r.squared = gl$r.squared,
    adj.r.squared = gl$adj.r.squared
  )
})

# correct for multiple testing
screen_results <- screen_results %>%
  mutate(p_adj = p.adjust(p.value, method = "fdr")) %>%
  arrange(p_adj)

# view top results
significant_vars <- screen_results %>%
  filter(p_adj < 0.05)
print(significant_vars)

#---------------------------------------------
# select top 6 predictors for model
top_vars <- significant_vars$variable[1:6]

#create dataset
final_data <- richness_all %>%
  select(RarefiedRichness, all_of(top_vars)) %>%
  drop_na()

final_model <- lm(
  as.formula(
    paste(
      "RarefiedRichness ~",
      paste(paste0("`", top_vars, "`"), collapse = " + ")
    )
  ),
  data = final_data
)

summary(final_model)

car::vif(final_model)

#-------------------------------------
# physical ecological model

phys_vars <- c("General-TempWater", "General-TempAir", "Nitrogen-NO2+NO3")

phys_data <- richness_all %>%
  select(RarefiedRichness, all_of(phys_vars)) %>%
  drop_na() %>%
  rename(
    TempWater = `General-TempWater`,
    TempAir = `General-TempAir`,
    NO2_NO3 = `Nitrogen-NO2+NO3`
  )

phys_model <- lm(RarefiedRichness ~ TempWater + TempAir + NO2_NO3,
                 data = phys_data)

summary(phys_model)
car::vif(phys_model)

par(mfrow = c(2,2))
plot(phys_model)
par(mfrow = c(1,1))

# plot water temperature is the strongest predictor for species richness

waterT <- ggplot(phys_data, aes(x = TempWater, y = RarefiedRichness)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", color = "blue") +
  theme_minimal() +
  labs(
    x = "Water Temperature (°C)",
    y = "Rarefied Benthic Species Richness"
  )

#plot air temperature

airT <- ggplot(phys_data, aes(x = TempAir, y = RarefiedRichness)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", color = "darkorange") +
  theme_minimal() +
  labs(
    x = "Air Temperature (°C)",
    y = "Rarefied Species Richness"
  )

#plot Nitrogen-NO2_NO3 levels
nitrogen <- ggplot(phys_data, aes(x = NO2_NO3, y = RarefiedRichness)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", color = "darkgreen") +
  theme_minimal() +
  labs(
    x = "Nitrogen (NO2+NO3)",
    y = "Rarefied Species Richness"
  )



#-----------------------------
#trace metals model

metal_vars <- c("Se", "Pb", "Cr", "Ba", "Sb")

metal_data2 <- richness_all %>%
  select(RarefiedRichness, all_of(metal_vars)) %>%
  drop_na()

# overall metal pollution vs richness
metal_data2$MetalIndex <- rowMeans(
  metal_data2[, c("Se","Pb","Cr","Ba","Sb")],
  na.rm = TRUE
)

metal_index_model <- lm(RarefiedRichness ~ MetalIndex, data = metal_data2)
summary(metal_index_model)

car::vif(metal_model2)

# figure for overall metal pollution vs richness
metals <- ggplot(metal_data2, aes(x = MetalIndex, y = RarefiedRichness)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", color = "red") +
  theme_minimal() +
  labs(
    x = "Trace Metal Index",
    y = "Rarefied Species Richness"
  )

#------------------
combined_figure <- (waterT | airT) / (nitrogen | metals)

combined_figure
