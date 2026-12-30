install.packages(c(
  "tidyverse",
  "httr2",
  "jsonlite",
  "ranger",
  "yardstick"
))

library(tidyverse)
library(httr2)
library(jsonlite)
library(readr)

activities <- read_delim(
  "data/jak2_chembl_activities.csv",
  delim = ";"
)

glimpse(activities)
problems(activities)

activities %>%
  count(`Standard Relation`, `Standard Units`, `BAO Label`)

# 12,540 measurements from 9,036 unique molecules. some were tested multiple times
clean_candidates <- activities %>%
  filter(
    `Standard Relation` == "'='",
    `Standard Units` == "nM",
    `BAO Label` == "single protein format",
    `Standard Type` == "IC50",
    !is.na(Smiles),
    !is.na(`Standard Value`)
  ) %>%
  # makes the values easier to work with in a regression model
  mutate(
    pIC50 = 9 - log10(`Standard Value`)
  )

# mean was Inf, so there were some 0 values for Standard Value to be removed
clean_candidates <- clean_candidates %>%
  filter(is.finite(pIC50))

summary(clean_candidates$pIC50)

# single molecule can have multiple activity measurements in ChEMBL
clean_candidates %>%
  group_by(`Molecule ChEMBL ID`) %>%
  summarise(
    measurements = n(),
    pIC50_min = min(pIC50),
    pIC50_max = max(pIC50),
    .groups = "drop"
  ) %>%
  filter(measurements > 1) %>%
  arrange(desc(measurements))

# keep one representative activity value per molecule.
# median pIC50 is used to reduce the influence of outlier measurements.
molecule_data <- clean_candidates %>%
  group_by(`Molecule ChEMBL ID`) %>%
  summarise(
    Smiles = first(Smiles),
    pIC50 = median(pIC50),
    measurements = n(),
    .groups = "drop"
  )

# Check dimensions
dim(molecule_data)

# Inspect columns and data types
glimpse(molecule_data)

# Check missing values
colSums(is.na(molecule_data))

# Check for duplicate molecules
n_distinct(molecule_data$`Molecule ChEMBL ID`)

# Look at activity distribution
summary(molecule_data$pIC50)

pIC50_plot<- ggplot(molecule_data, aes(x = pIC50)) +
  geom_histogram(
    bins = 30,
    fill = "steelblue",
    color = "white"
  ) +
  labs(
    title = "Distribution of JAK2 pIC50 Values",
    x = "pIC50",
    y = "Number of Molecules"
  ) +
  theme_minimal()

dir.create(
  "data/processed",
  recursive = TRUE,
  showWarnings = FALSE
)

write_csv(
  molecule_data,
  "data/processed/jak2_molecule_data.csv"
)

ggsave(
  "figures/jak2_pIC50_distribution.png",
  plot = pIC50_plot,
  width = 8,
  height = 5,
  dpi = 300
)
