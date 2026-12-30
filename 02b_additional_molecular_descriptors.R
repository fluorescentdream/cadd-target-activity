library(reticulate)
library(tidyverse)

# tells reticulate that this project needs RDKit and manages the Python environment accordingly
py_require("rdkit")
py_config()

#before processing all molecules, test RDKit on simpler molecule; ethanol
Chem <- import("rdkit.Chem")
Descriptors <- import("rdkit.Chem.Descriptors")
rdMolDescriptors <- import("rdkit.Chem.rdMolDescriptors")
QED <- import("rdkit.Chem.QED")

# load cleaned JAK2 molecule dataset containing SMILES
molecule_data <- read_csv("data/processed/jak2_molecule_data.csv")

# load previously calculated molecular descriptors
descriptor_data <- read_csv("data/processed/jak2_molecule_and_descriptor_data.csv")

# inspect datasets
glimpse(molecule_data)
glimpse(descriptor_data)

# calculate additional molecular descriptors for one SMILES string
calculate_additional_descriptors <- function(smiles) {
  
  mol <- Chem$MolFromSmiles(smiles)
  
  # return missing values if RDKit cannot parse SMILES
  if (is.null(mol)) {
    return(c(
      HBD = NA,
      HBA = NA,
      Rotatable_Bonds = NA,
      Ring_Count = NA,
      Aromatic_Rings = NA,
      Fraction_CSP3 = NA,
      Heavy_Atom_Count = NA,
      QED = NA
    ))
  }
  # calculate additional molecular descriptors
  c(
    HBD = rdMolDescriptors$CalcNumHBD(mol), # h bond donors
    HBA = rdMolDescriptors$CalcNumHBA(mol), # h bond acceptors
    Rotatable_Bonds = rdMolDescriptors$CalcNumRotatableBonds(mol), 
    Ring_Count = rdMolDescriptors$CalcNumRings(mol),
    Aromatic_Rings = rdMolDescriptors$CalcNumAromaticRings(mol),
    Fraction_CSP3 = rdMolDescriptors$CalcFractionCSP3(mol), # fraction of carbons that are sp3 hybridized
    Heavy_Atom_Count = rdMolDescriptors$CalcNumHeavyAtoms(mol), # non hydrogen atoms
    QED = QED$qed(mol) # estimate of drug likeness
  )
}

# calculate additional descriptors for every molecule
additional_descriptor_matrix <- t(
  vapply(
    molecule_data$Smiles,
    calculate_additional_descriptors,
    numeric(8)
  )
)

dim(additional_descriptor_matrix)
head(additional_descriptor_matrix)

# combine additional molecular descriptors with molecule IDs
additional_descriptor_data <- bind_cols(
  molecule_data %>%
    select(`Molecule ChEMBL ID`),
  as_tibble(additional_descriptor_matrix)
)

# inspect the combined dataset
glimpse(additional_descriptor_matrix)
head(additional_descriptor_matrix)

# combine original and additional molecular descriptors
expanded_descriptor_data <- descriptor_data %>%
  left_join(
    additional_descriptor_data,
    by = "Molecule ChEMBL ID"
  )

# inspect expanded dataset
glimpse(expanded_descriptor_data)
head(expanded_descriptor_data)

# inspect descriptor distributions
summary(
  expanded_descriptor_data %>%
    select(
      Molecular_Weight,
      LogP,
      TPSA,
      HBD,
      HBA,
      Rotatable_Bonds,
      Ring_Count,
      Aromatic_Rings,
      Fraction_CSP3,
      Heavy_Atom_Count,
      QED
    )
)

# check missing values
colSums(is.na(expanded_descriptor_data))

# check number of unique molecules
n_distinct(expanded_descriptor_data$`Molecule ChEMBL ID`)

# save expanded molecular descriptor dataset 
write_csv(
  expanded_descriptor_data,
  "data/processed/jak2_expanded_descriptor_data.csv"
)