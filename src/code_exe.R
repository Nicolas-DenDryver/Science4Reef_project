### EXECUTION DES SIMULATIONS

Architectures <- c(
  "Codes/2_Param_Scenarios_linear.R",
  "Codes/2_Param_Scenarios_modular.R",
  "Codes/2_Param_Scenarios_centralized.R"
)

for (i in Architectures) {
  
  print("==========================================")
  print(paste("Lancement de :", i))
  print("==========================================")
  
  # Nettoyage en conservant les variables de la boucle
  rm(list = setdiff(ls(), c("Architectures", "i")))
  
  # Chargement des fonctions
  source("Codes/1_Fonctions_modele_lag2.R")
  # source("Codes/1_Fonctions_modele_lag3.R")
  
  # Paramétrisation et scénarios
  source(i)
  
  # Simulations
  source("Codes/3_Simulations_x100.R")
  
  # Récupération de la mémoire inutilisée
  gc()
}