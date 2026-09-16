# target-ligand activity prediction

this project investigates whether molecular properties and chemical structure
can be used to predict the activity of compounds against one protein target.

the analysis will use publicly available bioactivity data and R-based
cheminformatics and machine-learning methods.

## planned workflow

1. obtain compound activity data.
2. clean and standardize activity measurements.
3. convert IC50 values to pIC50.
4. calculate molecular descriptors.
5. train a Random Forest regression model.
6. evaluate predictions using RMSE and R².
7. interpret the model's strengths and limitations.

## tools

- R
- tidyverse
- rcdk or another cheminformatics tool
- ranger
- yardstick