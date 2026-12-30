install.packages("reticulate")
library(reticulate)
library(tidyverse)

# tells reticulate that this project needs RDKit and manages the Python environment accordingly
py_require("rdkit")
py_config()

#before processing all molecules, test RDKit on simpler molecule; ethanol
Chem <- import("rdkit.Chem")
Descriptors <- import("rdkit.Chem.Descriptors")

# create ethanol from its SMILES string
mol <- Chem$MolFromSmiles("CCO")

# calculate molecular descriptors
Descriptors$MolWt(mol)
Descriptors$MolLogP(mol)
Descriptors$TPSA(mol)

# load cleaned JAK2 molecule dataset
molecule_data <- read_csv("data/processed/jak2_molecule_data.csv")

# function to calculate molecular descriptors for one SMILES string
calculate_descriptors <- function(smiles) {
  
  mol <- Chem$MolFromSmiles(smiles)
  
  # return missing values if RDKit cannot parse the SMILES
  if (is.null(mol)) {
    return(c(
      Molecular_Weight = NA,
      LogP = NA,
      TPSA = NA
    ))
  }
  
  # calculate molecular descriptors
  c(
    Molecular_Weight = Descriptors$MolWt(mol),
    LogP = Descriptors$MolLogP(mol),
    TPSA = Descriptors$TPSA(mol)
  )
}

# calculate descriptors for every molecule
descriptor_matrix <- t(
  vapply(
    molecule_data$Smiles,
    calculate_descriptors,
    numeric(3)
  )
)

dim(descriptor_matrix)
head(descriptor_matrix)

# combine molecular descriptors with molecule information
descriptor_data <- bind_cols(
  molecule_data %>%
    select(`Molecule ChEMBL ID`, pIC50, measurements),
  as_tibble(descriptor_matrix)
)

# inspect the combined dataset
glimpse(descriptor_data)
head(descriptor_data)

# inspect molecular descriptor distributions
summary(
  descriptor_data %>%
    select(Molecular_Weight, LogP, TPSA)
)

# check for missing descriptor values
colSums(is.na(descriptor_data))

write_csv(
  descriptor_data,
  "data/processed/jak2_molecule_and_descriptor_data.csv"
)
