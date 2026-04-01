# CCA data analysis

# Prepare species matrix

species_mat <- benthic_matrix_good

# Optional: remove very rare taxa to reduce noise
# Keeps taxa with at least 5 individuals total across all sites
species_mat <- species_mat[, colSums(species_mat) >= 5, drop = FALSE]


# Prepare environmental matrix
env_data <- water_site %>%
  filter(Site %in% rownames(species_mat)) %>%
  column_to_rownames("Site")

# Keep only variables you want in the CCA
# Start simple with ecologically meaningful predictors
env_selected <- env_data %>%
  select(
    `General-TempWater`,
    `General-TempAir`,
    `Nitrogen-NO2+NO3`,
    Se,
    Pb,
    Cr,
    Ba,
    Sb
  )

# match sites and remove missing variables

# Ensure same site order
common_sites <- intersect(rownames(species_mat), rownames(env_selected))

species_mat <- species_mat[common_sites, , drop = FALSE]
env_selected <- env_selected[common_sites, , drop = FALSE]

# Remove rows with missing environmental data
complete_rows <- complete.cases(env_selected)

species_cca <- species_mat[complete_rows, , drop = FALSE]
env_cca <- env_selected[complete_rows, , drop = FALSE]

# standardize environmental variables
env_cca_scaled <- as.data.frame(scale(env_cca))

# Check dimensions
dim(species_cca)
dim(env_cca_scaled)

# run CCA
cca_model <- cca(species_cca ~ ., data = env_cca_scaled)

# View summary
summary(cca_model)

anova(cca_model)
anova(cca_model, by = "term")
anova(cca_model, by = "axis")

