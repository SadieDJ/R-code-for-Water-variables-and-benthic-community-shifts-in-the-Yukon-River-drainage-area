# how has benthic community composition changed from 1997-2023?

#year-level benthic community matrix
benthic_year <- benthic %>%
  filter(between(Year, 1997, 2023)) %>%
  filter(!is.na(Genus), Genus != "") %>%
  group_by(Site, Year, Genus) %>%
  summarise(Abundance = sum(Count, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Genus,
              values_from = Abundance,
              values_fill = 0)

# site-year matrix
site_year <- paste(benthic_year$Site, benthic_year$Year, sep = "_")

benthic_matrix_year <- as.matrix(benthic_year[, -(1:2)])
rownames(benthic_matrix_year) <- site_year

# Hellinger transformation

benthic_hell_year <- decostand(benthic_matrix_year, method = "hellinger")
year_vector <- benthic_year$Year
adonis2(benthic_hell_year ~ year_vector)

nmds_year <- metaMDS(benthic_hell_year, k = 2)

plot(nmds_year, type = "n")
points(nmds_year, display = "sites",
       col = heat.colors(length(year_vector))[rank(year_vector)],
       pch = 19)


scr_year <- as.data.frame(scores(nmds_year, display = "sites"))
scr_year$Year <- year_vector

ggplot(scr_year, aes(NMDS1, NMDS2, color = Year)) +
  geom_point(size = 2, alpha = 0.7) +
  theme_classic() +
  labs(title = "NMDS of benthic communities across years",
       subtitle = paste0("Stress = ", round(nmds_year$stress, 3)))

adonis2(benthic_hell_year ~ year_vector)
