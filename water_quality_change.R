# How does water quality change from 1997-2005 and 2015-2023

#water quality dataset
water_period <- habitat %>%
  mutate(Type = trimws(Type)) %>%
  filter(Type == "Water Chemistry") %>%
  filter((Year >= 1997 & Year <= 2005) | (Year >= 2015 & Year <= 2023)) %>%
  mutate(YearGroup = ifelse(Year <= 2005, "1997-2005", "2015-2023")) %>%
  filter(Variable %in% c("General-TempWater", "General-TempAir", "Nitrogen-NO3")) %>%
  group_by(Site, YearGroup, Variable) %>%
  summarise(MeanValue = mean(Value, na.rm = TRUE), .groups = "drop")

#summary statistic by period
period_tests <- water_period %>%
  filter(Variable %in% c("General-TempWater", "General-TempAir", "Nitrogen-NO3")) %>%
  group_by(Variable) %>%
  summarise(
    p_value = wilcox.test(MeanValue ~ YearGroup)$p.value,
    n_early = sum(YearGroup == "1997-2005"),
    n_late = sum(YearGroup == "2015-2023"),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "fdr"))

period_tests


# plot the differences
ggplot(water_period, aes(x = YearGroup, y = MeanValue, fill = YearGroup)) +
  geom_boxplot(alpha = 0.7) +
  facet_wrap(~ Variable, scales = "free_y") +
  theme_minimal() +
  labs(
    x = "Sampling Period",
    y = "Mean Water Variable Value",
    title = "Differences in water variables between time periods"
  )


ggplot(water_period, aes(x = YearGroup, y = MeanValue, fill = YearGroup)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
  facet_wrap(
    ~ Variable,
    scales = "fixed",
    labeller = as_labeller(c(
      "General-TempAir" = "Air Temperature",
      "General-TempWater" = "Water Temperature",
      "Nitrogen-NO3" = "Nitrate (NO3)"
    ))
  ) +
  scale_x_discrete(labels = c("1997-2005" = "Early", "2015-2023" = "Late")) +
  theme_minimal() +
  labs(
    x = "Sampling Period",
    y = "Mean Value",
    title = "Differences in key water variables between periods"
  )

#period dataset for nitrate
water_period_no3 <- habitat %>%
  mutate(Type = trimws(Type)) %>%
  filter(Type == "Water Chemistry") %>%
  filter((Year >= 1997 & Year <= 2005) | (Year >= 2015 & Year <= 2023)) %>%
  mutate(YearGroup = ifelse(Year <= 2005, "1997-2005", "2015-2023")) %>%
  filter(Variable == "Nitrogen-NO3") %>%
  group_by(Site, YearGroup) %>%
  summarise(MeanValue = mean(Value, na.rm = TRUE), .groups = "drop")

# boxplot
ggplot(water_period_no3, aes(x = YearGroup, y = MeanValue, fill = YearGroup)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
  scale_x_discrete(labels = c("1997-2005" = "Early", "2015-2023" = "Late")) +
  coord_cartesian(ylim = c(0, 0.4)) +
  theme_minimal() +
  labs(
    x = "Sampling Period",
    y = "Nitrate (NO3, mg/L)"
  )


wilcox.test(MeanValue ~ YearGroup, data = water_period_no3)
