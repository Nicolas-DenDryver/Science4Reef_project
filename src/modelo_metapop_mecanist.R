# ============================================================================
# Chargement des bibliothèques
# ============================================================================
library(dplyr)
library(tidyverse)
library(ggplot2)
library(patchwork)

# ============================================================================
# 1. PARAMÈTRES GÉNÉRAUX ET MAILLAGE
# ============================================================================
L <- 0
U <- 5.7 
mesh <- 100
dz <- (U - L) / mesh
z <- seq(L + dz/2, U - dz/2, length = mesh)
Taille_reelle <- (10^z) - 1  
surface_max <- c(60000, 60000, 60000) # 6 m² par site




# ============================================================================
# 2. DÉFINITION DES SOUS-FONCTIONS
# ============================================================================

# --- A. Création des cohortes ---
creer_cohortes <- function(n_cohortes, taille_min, taille_max, 
                           sd_taille, n_individus, z, mesh) {
  cohortes <- matrix(0, nrow = n_cohortes, ncol = mesh)
  for(age in 1:n_cohortes) {
    taille_moyenne <- taille_min + (age-1) * (taille_max - taille_min) / n_cohortes
    dist_cohorte <- dnorm(z, mean = taille_moyenne, sd = sd_taille)
    dist_cohorte <- dist_cohorte / sum(dist_cohorte)
    survie <- exp(-0.05 * (age-1))
    cohortes[age, ] <- dist_cohorte * survie
  }
  dist_totale <- colSums(cohortes)
  dist_totale <- dist_totale / sum(dist_totale) * n_individus
  return(dist_totale)
}

# --- B. Calcul de la survie ---
calc_survie <- function(z, params) {
  z_bar <- mean(z)
  s_base <- 0.01^(1/params["LE"])
  logit_base <- log(s_base / (1 - s_base))
  logit_s <- logit_base + params["s_z"] * (z - z_bar)
  return(plogis(logit_s))
}

# --- C. Croissance ---
croissance_potentielle <- function(z, perte, dr) {
  x <- 10^z - 1
  x_apres_perte <- x * (1 - perte)
  r <- sqrt(x_apres_perte / pi)
  
  r_new <- r + dr
  x_potentiel <- pi * r_new^2
  z_prime <- log10(x_potentiel + 1)
  return(z_prime)
}

construire_matrice_croissance <- function(z, mesh, L, U, dz,
                                          perte, dr, g_sd,
                                          surface_totale_occupee, surface_max) {
  G <- matrix(0, nrow = mesh, ncol = mesh)
  competition <- min(1, surface_totale_occupee / surface_max)
  
  for (i in 1:mesh) {
    mu_theorique <- croissance_potentielle(z[i], perte, dr)
    col_theorique <- pnorm(z + dz/2, mean = mu_theorique, sd = g_sd) - 
      pnorm(z - dz/2, mean = mu_theorique, sd = g_sd)
    col_theorique[mesh] <- col_theorique[mesh] + (1 - pnorm(U, mean = mu_theorique, sd = g_sd))
    col_theorique[1]    <- col_theorique[1] + pnorm(L, mean = mu_theorique, sd = g_sd)
    col_theorique       <- col_theorique / sum(col_theorique)
    
    col_stase <- dnorm(z, mean = z[i], sd = g_sd * 0.1)
    col_stase <- col_stase / sum(col_stase)
    
    G[, i] <- (1 - competition) * col_theorique + competition * col_stase
  }
  return(G)
}

# --- D. Connectivité et dispersion ---
dispersal_kernel <- function(x, k, m, tau) {
  integrande <- function(t, x_val) {
    diffusion <- (1 / sqrt(4 * pi * k * t)) * exp(-(x_val^2) / (4 * k * t))
    survie <- exp(-m * t)
    competence <- ifelse(t >= tau, 1, 0)
    return(diffusion * survie * competence)
  }
  sapply(x, function(x_val) {
    res <- integrate(
      f = function(t) integrande(t, x_val),
      lower = tau,
      upper = Inf,
      rel.tol = 1e-6
    )
    return(res$value)
  })
}

# --- E. Recrutement ---
recrutement_surface_max <- function(pop_source, pop_cible, z, Taille_reelle, fecondite,
                                    prop_fixation, surface_max_cible, coef_dispersion,
                                    recr_zmean,dist_recrues) {
  mature_ind <- which(sqrt((10^z-1)/pi)*2 > 7) # selection des tailles d'individus mature à la production de larves
  surface_source <- pop_source[mature_ind] * Taille_reelle[mature_ind]
  surface_cible  <- sum(pop_cible * Taille_reelle)
  
  fec_z=0.5
  larves_produites <- sum((fec_base+fec_z*(z[mature_ind]-mean(z[mature_ind]))) * surface_source)
  larves_qui_arrivent <- larves_produites * coef_dispersion * prop_fixation
  
  surface_dispo <- max(0, surface_max_cible - surface_cible)
  alpha <- (3 * (10^recr_zmean - 1))^2
  n_max_recrue <- surface_dispo / alpha
  
  n_recrues <- min(larves_qui_arrivent, n_max_recrue)
  return(n_recrues * dist_recrues)
}




# ============================================================================
# 3. INITIALISATION DES DONNÉES (POUR INJECTER DANS LA FONCTION PRINCIPALE)
# ============================================================================
# Populations
dist1 <- creer_cohortes(10, 0.5, 1.5, 0.3, 10, z, mesh)
dist1[70:100] <- 0; dist1 <- dist1 / sum(dist1) * 10

dist2 <- creer_cohortes(10, 2.3, 3.3, 0.3, 30, z, mesh)
dist2[70:100] <- 0; dist2 <- dist2 / sum(dist2) * 30

dist3 <- creer_cohortes(10, 1.5, 2.5, 0.3, 20, z, mesh)
dist3[70:100] <- 0; dist3 <- dist3 / sum(dist3) * 20

populations <- list(dist1, dist2, dist3)

# Survie
surv_params <- list(Pop1 = c(s_z=1, LE=20), 
                    Pop2 = c(s_z=1, LE=20), 
                    Pop3 = c(s_z=1, LE=15))
survies <- list()
for(i in 1:3) survies[[i]] <- calc_survie(z, surv_params[[i]])

# Croissance
grow_params <- list(Pop1 = c(perte=0.1, dr=3, g_sd=0.1), 
                    Pop2 = c(perte=0.1, dr=3, g_sd=0.1), 
                    Pop3 = c(perte=0.2, dr=3, g_sd=0.1))

# Matrice de connectivité
dist_matrix <- matrix(c(0, 10, 10, 10, 0, 10, 10, 10, 0), nrow = 3, ncol = 3, byrow = TRUE)
k_diff <- 10; m_mort <- 0.2; tau_comp <- 2   
c_matrix <- matrix(0, nrow = 3, ncol = 3)
for(i in 1:3) for(j in 1:3) c_matrix[i, j] <- dispersal_kernel(dist_matrix[i, j], k = k_diff, m = m_mort, tau = tau_comp)

# Parametres de recrutement 
fec_base <- 100 
prop_fixation <- 0.03
recr_zmean <- 0.6
recr_zsd <- 0.2
dist_recrues <- dnorm(z, mean = recr_zmean, sd = recr_zsd)
dist_recrues <- dist_recrues / sum(dist_recrues)

# Parametres de blanchissement
freq_blanchissement <- c(0, 0.1, 0.2, 0.5, 1)
valeurs_surv_blanchissment <- seq(0.01, 0.3, length.out = 1000)
moyenne <- 0.15; ecart_type <- 0.1
poids <- dnorm(valeurs_surv_blanchissment, mean = moyenne, sd = ecart_type)
poids <- poids / sum(poids)

#temps de simulation
annees=50


# ============================================================================
# 4. FONCTION PRINCIPALE
# ============================================================================
executer_projection_temporelle <- function(annees = 50, 
                                           freq_blanchissement, 
                                           populations, 
                                           survies, 
                                           grow_params, 
                                           surface_max, 
                                           Taille_reelle, 
                                           z, mesh, L, U, dz, 
                                           c_matrix, fec_base, prop_fixation, 
                                           recr_zmean, recr_zsd,
                                           valeurs_surv_blanchissment, poids,seed = 42
                                           ) {
  
  traj_blanchissment <- list()
  episode_blanchissement <- list()
  
  for (freq_b in 1:length(freq_blanchissement)) {
    freq <- freq_blanchissement[freq_b]  
    set.seed(seed)
    
    episode_blanchissement[[freq_b]] <- data.frame(
      année = 1:annees,
      survie_blanchissement_pop1 = rep(1, annees),
      survie_blanchissement_pop2 = rep(1, annees),
      survie_blanchissement_pop3 = rep(1, annees),
      prop_fec_pop1 = rep(1, annees),
      prop_fec_pop2 = rep(1, annees),
      prop_fec_pop3 = rep(1, annees),
      prop_growth_pop1 = rep(1, annees),
      prop_growth_popé = rep(1, annees),
      prop_growth_pop3 = rep(1, annees)
    )
    
    traj <- list()
    for (i in 1:length(populations)) {
      traj[[i]] <- matrix(NA, nrow = annees, ncol = mesh)
      traj[[i]][1, ] <- populations[[i]]
    }
    
    for (t in 2:annees) {
      for (i in 1:length(populations)) {
        if (runif(1) < freq) {
          facteur_blanchiment <- sample(valeurs_surv_blanchissment, size = 1, prob = poids)
          prop_fec <- 0.25
          prop_growth <- 0.10
        } else {
          facteur_blanchiment <- 1
          prop_fec <- 1
          prop_growth <- 1
        }
        if (t > 1) {
          if (episode_blanchissement[[freq_b]][t-1, i + 1] < 1) {
            prop_fec <- prop_fec * 0.25
            prop_growth <- prop_growth * 0.25
          }
        }
        if (t > 2) {
          if (episode_blanchissement[[freq_b]][t-2, i + 1] < 1) {
            prop_fec <- prop_fec * 0.25
            prop_growth <- prop_growth * 0.25
          }
        }
        if (t > 3) {
          if (episode_blanchissement[[freq_b]][t-3, i + 1] < 1) {
            prop_fec <- prop_fec * 0.50
            prop_growth <- prop_growth * 0.50
          }
        }
        if (t > 4) {
          if (episode_blanchissement[[freq_b]][t-4, i + 1] < 1) {
            prop_fec <- prop_fec * 0.75
            prop_growth <- prop_growth * 0.75
          }
        }
        
        episode_blanchissement[[freq_b]][t, i + 1] <- facteur_blanchiment
        episode_blanchissement[[freq_b]][t, i + 4] <- prop_fec
        episode_blanchissement[[freq_b]][t, i + 7] <- prop_growth
        
        ##Survie
        survie_ajustee <- survies[[i]] * facteur_blanchiment
        pop_apres_survie <- traj[[i]][t-1, ] * survie_ajustee
        
        ##Croissance
        surface_totale_occupee <- sum(pop_apres_survie * Taille_reelle)
        params <- grow_params[[i]]
        
        G_dyn <- construire_matrice_croissance(
          z = z, mesh = mesh, L = L, U = U, dz = dz,
          perte = params["perte"], dr = params["dr"]*prop_growth, g_sd = params["g_sd"],
          surface_totale_occupee = surface_totale_occupee,
          surface_max = surface_max[i]
        )
        
        traj[[i]][t, ] <- G_dyn %*% pop_apres_survie
      }
      
      traj_temp <- traj
      
      dist_recrues <- dnorm(z, mean = recr_zmean, sd = recr_zsd)
      dist_recrues <- dist_recrues / sum(dist_recrues)
      for (i in 1:length(populations)) {
        prop_fec_local <- episode_blanchissement[[freq_b]][t, i + 4]
        
        recrut_local <- recrutement_surface_max(
          pop_source = traj_temp[[i]][t, ], 
          pop_cible = traj[[i]][t, ], 
          z=z,                
          Taille_reelle = Taille_reelle, 
          fecondite = fec_base * prop_fec_local,
          prop_fixation = prop_fixation,              
          surface_max_cible = surface_max[i], 
          coef_dispersion = c_matrix[i, i], 
          recr_zmean = recr_zmean,
          dist_recrues = dist_recrues
        )
        traj[[i]][t, ] <- traj[[i]][t, ] + recrut_local
        
        for (j in 1:length(populations)) {
          if (i != j && c_matrix[j, i] > 0) {
            prop_fec_source <- episode_blanchissement[[freq_b]][t, j + 4]
            
            recrut_externe <- recrutement_surface_max(
              pop_source = traj_temp[[j]][t, ], 
              pop_cible = traj[[i]][t, ],
              z=z,
              Taille_reelle = Taille_reelle, 
              fecondite = fec_base * prop_fec_source, 
              prop_fixation = prop_fixation,          
              surface_max_cible = surface_max[i], 
              coef_dispersion = c_matrix[j, i], 
              recr_zmean = recr_zmean,
              dist_recrues = dist_recrues
            )
            traj[[i]][t, ] <- traj[[i]][t, ] + recrut_externe
          }
        }
        traj[[i]][t, ][traj[[i]][t, ] < 0] <- 0
      }
    }
    traj_blanchissment[[freq_b]] <- traj
  }
  
  return(list(
    traj_blanchissment = traj_blanchissment,
    episode_blanchissement = episode_blanchissement
  ))
}




# ============================================================================
# 5. EXECUTION DE LA FONCTION
# ============================================================================
resultats_simulation <- executer_projection_temporelle(
  annees = annees,
  freq_blanchissement = freq_blanchissement,
  populations = populations,
  survies = survies,
  grow_params = grow_params,
  surface_max = surface_max,
  Taille_reelle = Taille_reelle,
  z = z, mesh = mesh, L = L, U = U, dz = dz,
  c_matrix = c_matrix,
  fec_base = fec_base,
  prop_fixation = prop_fixation,
  recr_zmean = recr_zmean,
  recr_zsd = recr_zsd,
  valeurs_surv_blanchissment = valeurs_surv_blanchissment,
  poids = poids,seed = 42
)




# ============================================================================
# 6. VISUALISATION DES RÉSULTATS 
# ============================================================================

# Liaison avec la fonction : On extrait les trajectoires des résultats de la simulation
traj_blanchissment <- resultats_simulation$traj_blanchissment

df_abondance_list <- list(); df_surface_list <- list()
df_abondance_moy_list <- list(); df_surface_moy_list <- list()

for (f in 1:length(freq_blanchissement)) {
  traj_f <- traj_blanchissment[[f]]
  freq <- freq_blanchissement[f]
  
  abond <- matrix(NA, nrow = annees, ncol = 3)
  surf <- matrix(NA, nrow = annees, ncol = 3)
  
  for(i in 1:3) {
    abond[, i] <- rowSums(traj_f[[i]])
    surf[, i] <- rowSums(sweep(traj_f[[i]], 2, Taille_reelle, "*"))
  }
  
  df_ab <- data.frame(
    annee = rep(1:annees, 3),
    abondance = c(abond[,1], abond[,2], abond[,3]),
    population = rep(c("Pop1 (Récente)", "Pop2 (Source)", "Pop3 (Puit)"), each = annees),
    frequence = freq
  )
  df_abondance_list[[f]] <- df_ab
  
  df_surf <- data.frame(
    annee = rep(1:annees, 3),
    surface = c(surf[,1], surf[,2], surf[,3]) / 10000,
    population = rep(c("Pop1 (Récente)", "Pop2 (Source)", "Pop3 (Puit)"), each = annees),
    frequence = freq
  )
  df_surface_list[[f]] <- df_surf
  
  df_ab_moy <- data.frame(annee = 1:annees, moyenne = rowMeans(abond, na.rm = TRUE), frequence = freq)
  df_abondance_moy_list[[f]] <- df_ab_moy
  
  df_surf_moy <- data.frame(annee = 1:annees, moyenne = rowMeans(surf, na.rm = TRUE) / 10000, frequence = freq)
  df_surface_moy_list[[f]] <- df_surf_moy
}

df_abondance <- bind_rows(df_abondance_list); df_surface <- bind_rows(df_surface_list)
df_abondance_moy <- bind_rows(df_abondance_moy_list); df_surface_moy <- bind_rows(df_surface_moy_list)

ab_plots <- list()
for (f in 1:length(freq_blanchissement)) {
  freq <- freq_blanchissement[f]
  df_f <- df_abondance %>% filter(frequence == freq)
  p <- ggplot(df_f, aes(x = annee, y = abondance, color = population)) +
    geom_line(size = 1) + labs(title = paste0("Fréquence = ", freq), x = "Années", y = "Abondance") +
    theme_minimal() + scale_color_manual(values = c("Pop1 (Récente)" = "#1E88E5", "Pop2 (Source)" = "#FFC107", "Pop3 (Puit)" = "#43A047")) +
    theme(legend.position = "none")
  ab_plots[[f]] <- p
}
g1 <- (ab_plots[[1]] + ab_plots[[2]]) / (ab_plots[[3]] + ab_plots[[4]]) / (ab_plots[[5]]+plot_spacer()) +
  plot_annotation(title = "Abondance des populations selon la fréquence de blanchiment", theme = theme(plot.title = element_text(hjust = 0.5, size = 16))) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

g2 <- ggplot(df_abondance_moy, aes(x = annee, y = moyenne, color = as.factor(frequence))) +
  geom_smooth(method = "loess", span = 0.3, se = FALSE, size = 1.2) + 
  labs(title = "Moyenne de l'abondance lissée (inter-populations)", x = "Années", y = "Abondance moyenne", color = "Fréquence") +
  theme_minimal() + scale_color_manual(values = c("0" = "grey40","0.1" = "#1E88E5", "0.2" = "#FFC107", "0.5" = "#43A047", "1" = "#D95F02"))

surf_plots <- list()
for (f in 1:length(freq_blanchissement)) {
  freq <- freq_blanchissement[f]
  df_f <- df_surface %>% filter(frequence == freq)
  p <- ggplot(df_f, aes(x = annee, y = surface, color = population)) +
    geom_line(size = 1) + labs(title = paste0("Fréquence = ", freq), x = "Années", y = "Surface (m²)") +
    theme_minimal() + scale_color_manual(values = c("Pop1 (Récente)" = "#1E88E5", "Pop2 (Source)" = "#FFC107", "Pop3 (Puit)" = "#43A047")) +
    theme(legend.position = "none")
  surf_plots[[f]] <- p
}
g3 <- (surf_plots[[1]] + surf_plots[[2]]) / (surf_plots[[3]] + surf_plots[[4]]) / (surf_plots[[5]]+plot_spacer()) +
  plot_annotation(title = "Surface totale des populations selon la fréquence de blanchiment", theme = theme(plot.title = element_text(hjust = 0.5, size = 16))) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

g4 <- ggplot(df_surface_moy, aes(x = annee, y = moyenne, color = as.factor(frequence))) +
  geom_smooth(method = "loess", span = 0.3, se = FALSE, size = 1.2) + 
  labs(title = "Moyenne de la surface lissée (inter-populations)", x = "Années", y = "Surface moyenne (m²)", color = "Fréquence") +
  theme_minimal() + scale_color_manual(values = c("0" = "grey40", "0.1" = "#1E88E5", "0.2" = "#FFC107", "0.5" = "#43A047", "1" = "#D95F02"))


# ============================================================================
# 7. DISTRIBUTION DES TAILLES À L'ÉQUILIBRE
# ============================================================================
df_final_list <- list()
annees_fin <- (annees-9):annees 

for (f in 1:length(freq_blanchissement)) {
  freq <- freq_blanchissement[f]
  traj_f <- traj_blanchissment[[f]]
  
  df_f <- data.frame(
    taille = z, 
    Pop1 = rep(0,mesh), 
    Pop2 = rep(0,mesh), 
    Pop3 = rep(0,mesh), 
    frequence = as.factor(paste0("fréq = ", freq))
  )
  
  for (i in 1:length(populations)){
    pop <- colMeans(traj_f[[i]][annees_fin, , drop = FALSE])
    if (sum(pop)>0.01){
      pop_dens <- pop / sum(pop)
      df_f[,i+1] <- pop_dens
    }
  }
  df_final_list[[f]] <- cbind(df_f)
}

df_final_all <- bind_rows(df_final_list) %>% 
  pivot_longer(cols = c(Pop1, Pop2, Pop3), names_to = "population", values_to = "densite")

df_final_all$population <- factor(
  df_final_all$population, 
  levels = c("Pop1", "Pop2", "Pop3"), 
  labels = c("Pop1 (Récente)", "Pop2 (Source)", "Pop3 (Puit)")
)

g_tailles <- ggplot(df_final_all, aes(x = taille, y = densite, color = population)) +
  geom_line(size = 1.2) + 
  facet_wrap(~ frequence, ncol = 2, scales = "free_y") +
  labs(
    title = "Distribution des tailles à l'équilibre selon la fréquence de blanchiment", 
    subtitle = paste0("Moyenne des années ", min(annees_fin), " à ", max(annees_fin)), 
    x = "Taille (log10(cm²))", 
    y = "Densité de probabilité", 
    color = "Population"
  ) +
  theme_minimal() + 
  theme(legend.position = "bottom") + 
  scale_color_manual(values = c("Pop1 (Récente)" = "#1E88E5", "Pop2 (Source)" = "#FFC107", "Pop3 (Puit)" = "#43A047"))


# ============================================================================
# 8. AFFICHAGE DES SORTIES ET RÉSULTATS NUMÉRIQUES
# ============================================================================

# --- Affichage des Graphiques ---
print(g1)
print(g2)
print(g3)
print(g4)
print(g_tailles)


# --- Calculs Console ---
cat("\n=== RÉSULTATS À L'ÉQUILIBRE (MOYENNE DES 25 DERNIÈRES ANNÉES) ===\n")
annees_fin_25 <- (annees - 24):annees 

for (f in 1:length(freq_blanchissement)) {
  freq <- freq_blanchissement[f]
  traj_f <- traj_blanchissment[[f]]
  
  abond_moy_25 <- numeric(3)
  surf_moy_25  <- numeric(3)
  
  for (i in 1:3) {
    abond_par_annee <- rowSums(traj_f[[i]])
    abond_moy_25[i] <- mean(abond_par_annee[annees_fin_25])
    
    surf_par_annee <- rowSums(sweep(traj_f[[i]], 2, Taille_reelle, "*")) / 10000
    surf_moy_25[i]  <- mean(surf_par_annee[annees_fin_25])
  }
  
  cat(paste0("\nFréquence de blanchiment = ", freq, "\n"))
  cat(paste0("  Pop1 (Récente) : ", round(abond_moy_25[1]), " colonies (moy.), ", round(surf_moy_25[1], 4), " m² (moy.)\n"))
  cat(paste0("  Pop2 (Source)  : ", round(abond_moy_25[2]), " colonies (moy.), ", round(surf_moy_25[2], 4), " m² (moy.)\n"))
  cat(paste0("  Pop3 (Puit)    : ", round(abond_moy_25[3]), " colonies (moy.), ", round(surf_moy_25[3], 4), " m² (moy.)\n"))
}



