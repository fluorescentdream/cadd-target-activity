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
  count('Standard Relation', 'Standard Units', 'BAO Label')

# 12,540 measurements from 9,036 unique molecules. some were tested multiple times
clean_candidates <- activities %>%
  filter(
    `Standard Relation` == "'='",
    `Standard Units` == "nM",
    `BAO Label` == "single protein format",
    !is.na(Smiles),
    !is.na(`Standard Value`)
  ) %>%
  mutate(
    pIC50 = 9 - log10(`Standard Value`)
  )

# mean was Inf, so there were some 0 values for Standard Value to be removed
clean_candidates <- clean_candidates %>%
  filter(is.finite(pIC50))

summary(clean_candidates$pIC50)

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
