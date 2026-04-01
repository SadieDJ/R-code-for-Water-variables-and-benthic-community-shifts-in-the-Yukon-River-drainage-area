#How has benthic genus change over the years?

genus_year <- benthic %>%
  filter(!is.na(Genus), Genus != "") %>%
  group_by(Genus, Year) %>%
  summarise(Abundance = sum(Count, na.rm = TRUE),
            .groups = "drop")

# fit linear trend for every genus
# removes genera that are seen in only a few years
genus_trends <- genus_year %>%
  group_by(Genus) %>%
  filter(n_distinct(Year) >= 3,
         sum(Abundance, na.rm = TRUE) >= 20) %>%
  group_modify(~{
    
    model <- lm(log1p(Abundance) ~ Year, data = .x)
    coefs <- summary(model)$coefficients
    
    if (!"Year" %in% rownames(coefs)) {
      return(data.frame(slope = NA, p_value = NA))
    }
    
    data.frame(
      slope = coefs["Year", "Estimate"],
      p_value = coefs["Year", "Pr(>|t|)"]
    )
    
  }) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p_value, method = "fdr"))

genus_trends %>%
  arrange(p_adj)

genus_trends %>%
  arrange(desc(slope)) %>%
  head(10)

genus_trends %>%
  arrange(slope) %>%
  head(10)


#plot the most important taxa

top_genera <- genus_trends %>%
  arrange(p_adj) %>%
  slice(1:9) %>%
  pull(Genus)

genus_year %>%
  filter(Genus %in% top_genera) %>%
  ggplot(aes(Year, Abundance)) +
  geom_point() +
  geom_smooth(method = "lm") +
  facet_wrap(~Genus, scales = "free_y") +
  theme_classic()


