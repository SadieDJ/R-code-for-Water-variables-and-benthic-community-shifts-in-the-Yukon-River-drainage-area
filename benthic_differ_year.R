#Do benthic communities differ between (1997-2005) vs (2015-2023)?

#Creating grouping variable

benthic_period <- benthic %>%
  filter(between(Year, 1997, 2005) | between(Year, 2015, 2023)) %>%
  mutate(YearGroup = ifelse(Year <= 2005, "1997-2005", "2015-2023")) %>%
  filter(!is.na(Genus), Genus != "")

table(benthic_period$YearGroup)

#check how many sited in each period
benthic_period %>%
  distinct(Site, YearGroup) %>%
  count(Site, name = "n_periods") %>%
  count(n_periods, name = "n_sites")

benthic_comm <- benthic_period %>%
  group_by(Site, YearGroup, Genus) %>%
  summarise(Abundance = sum(Count, na.rm = TRUE),
            .groups = "drop") %>%
  pivot_wider(names_from = Genus,
              values_from = Abundance,
              values_fill = 0)
head(benthic_comm)

site_period <- paste(benthic_comm$Site, benthic_comm$YearGroup, sep="_")

benthic_matrix2 <- as.matrix(benthic_comm[, -(1:2)])
rownames(benthic_matrix2) <- site_period

benthic_hell <- decostand(benthic_matrix2, method = "hellinger")

period_factor <- benthic_comm$YearGroup

adonis2(benthic_hell ~ period_factor)

nmds <- metaMDS(benthic_hell, k = 2)


#----------------------------
# Why do benthic communities differ
water_period <- habitat %>%
  mutate(Type = trimws(Type)) %>%
  filter(Type == "Water Chemistry") %>%
  filter(between(Year, 1997, 2005) | between(Year, 2015, 2023)) %>%
  mutate(YearGroup = ifelse(Year <= 2005, "1997-2005", "2015-2023")) %>%
  filter(Variable %in% c("General-pH","General-DO","General-SpCond", "General-TempWater")) %>%
  group_by(Site, YearGroup, Variable) %>%
  summarise(Value = mean(Value, na.rm = TRUE), .groups="drop") %>%
  pivot_wider(names_from = Variable, values_from = Value)


water_period$SitePeriod <- paste(water_period$Site, water_period$YearGroup, sep="_")

env_matrix <- water_period %>%
  filter(SitePeriod %in% rownames(benthic_matrix2)) %>%
  arrange(match(SitePeriod, rownames(benthic_matrix2)))

env_matrix <- env_matrix %>% select(-Site, -YearGroup, -SitePeriod)


keep_env <- complete.cases(env_matrix)

env_matrix2 <- env_matrix[keep_env, , drop = FALSE]

# subset benthic matrix to the exact same rows
benthic_hell2 <- benthic_hell[keep_env, , drop = FALSE]

# RDA
rda_model2 <- rda(benthic_hell2 ~ ., data = as.data.frame(scale(env_matrix2)))

anova(rda_model2)
anova(rda_model2, by = "term")


RsquareAdj(rda_model2)
anova(rda_model2, by="axis")

plot(rda_model2, scaling = 2, display = c("sites","bp"))

#what are the outliers
scr <- as.data.frame(scores(nmds, display = "sites"))
scr$YearGroup <- period_factor
scr$SitePeriod <- rownames(scr)

p_full <- ggplot(scr, aes(NMDS1, NMDS2, color = YearGroup)) +
  geom_point(alpha = 0.7, size = 2) +
  stat_ellipse(type="t", level=0.68, linewidth=1) +
  theme_classic() +
  labs(title="NMDS of benthic communities by period",
       subtitle=paste0("Stress = ", round(nmds$stress, 3)))

p_zoom <- p_full + coord_cartesian(xlim = c(-1.5, 1.5))

p_full
p_zoom



#-------------------
# permanova dispersion

dist_mat <- vegdist(benthic_hell, method = "euclidean")

disp <- betadisper(dist_mat, period_factor)

anova(disp)

simper(benthic_hell, period_factor)
