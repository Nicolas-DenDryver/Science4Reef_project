# ============================================================================
# GÉNÉRATION DES FIGURES DÉMOGRAPHIQUES ET DE RECRUTEMENT
# ============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(truncnorm)
library(cowplot)

# --- 0. INITIALISATION DE LA GRILLE ET DES PARAMÈTRES ---
mesh <- 100
L <- 0.1
U <- 5.7
dz <- (U - L) / mesh
z <- seq(L + dz/2, U - dz/2, length.out = mesh)
Taille_reelle <- 10^z - 1
genres <- c("acropora", "porites", "pocillopora")

# Palette de couleurs personnalisée pour les genres
couleurs_genres <- c(
  "acropora"    = "#E69F00",
  "porites"     = "#56B4E9",
  "pocillopora" = "#009E73"
)

# Paramètres de recrutement
recru_params <- list(
  acropora    = c(fec_base = 200, prop_fixation = 0.01, recr_zmean = 0.6, recr_zsd = 0.2, taille_maturite = 7),
  porites     = c(fec_base = 20,  prop_fixation = 0.01, recr_zmean = 0.6, recr_zsd = 0.2, taille_maturite = 2 * sqrt(4 / pi)),
  pocillopora = c(fec_base = 100, prop_fixation = 0.01, recr_zmean = 0.6, recr_zsd = 0.2, taille_maturite = 14)
)

param_surv_blanchissement <- list(
  acropora    = c(mean = 0.10),
  porites     = c(mean = 0.95),
  pocillopora = c(mean = 0.20)
)

# --- 1. FONCTIONS DÉMOGRAPHIQUES ---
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

calc_survie <- function(z, LE, s_z) {
  z_bar <- mean(z)
  s_base <- 0.01^(1/LE)
  logit_base <- log(s_base / (1 - s_base))
  logit_s <- logit_base + s_z * (z - z_bar)
  return(plogis(logit_s))
}

croissance_potentielle <- function(z, perte, dr) {
  x <- 10^z - 1
  x_apres_perte <- x * (1 - perte)
  r <- sqrt(x_apres_perte / pi)
  
  r_new <- r + dr
  x_potentiel <- pi * r_new^2
  z_prime <- log10(x_potentiel + 1)
  return(z_prime)
}

param_scenarios <- function(nb_pop, nb_type1, nb_type2) {
  populations <- list()
  for (i in 1:nb_pop) {
    dist <- list()
    for (j in 1:3) {
      dist <- c(dist, list(creer_cohortes(10, 0.5, 1.5, 0.3, 150, z, mesh)))
      dist[[j]][70:100] <- 0
      dist[[j]] <- dist[[j]] / sum(dist[[j]]) * 150
    }
    names(dist) <- c("acropora", "porites", "pocillopora")
    populations <- c(populations, list(dist))
    names(populations)[i] <- paste0("Pop", i)
  }
  
  surv_params <- list()
  for (i in seq_len(nb_type1)) {
    surv_params <- c(surv_params, list(list(acropora = c(s_z=0.5, LE=40),  
                                            porites = c(s_z=0.5, LE=100),  
                                            pocillopora = c(s_z=0.5, LE=30))))
    names(surv_params)[i] <- paste0("Pop", i, "_type1")
  }
  for (i in seq_len(nb_type2)) {
    surv_params <- c(surv_params, list(list(acropora = c(s_z=0.5, LE=30),  
                                            porites = c(s_z=0.5, LE=75),  
                                            pocillopora = c(s_z=0.5, LE=23.5))))
    names(surv_params)[nb_type1 + i] <- paste0("Pop", nb_type1 + i, "_type2")
  }
  
  grow_params <- list()
  for (i in seq_len(nb_type1)) {
    grow_params <- c(grow_params, list(list(acropora = c(perte=0.1, dr=5.5),
                                            porites = c(perte=0.1, dr=1),
                                            pocillopora = c(perte=0.1, dr=3.5))))
    names(grow_params)[i] <- paste0("Pop", i, "_type1")
  }
  for (i in seq_len(nb_type2)) {
    grow_params <- c(grow_params, list(list(acropora = c(perte=0.1, dr=5.5*(2/3), g_sd=0.1),
                                            porites = c(perte=0.1, dr=1*(2/3), g_sd=0.1),
                                            pocillopora = c(perte=0.1, dr=3.5*(2/3), g_sd=0.1))))
    names(grow_params)[nb_type1 + i] <- paste0("Pop", nb_type1 + i, "_type2")
  }
  
  return(list(
    populations = populations,
    surv_params = surv_params,
    grow_params = grow_params
  ))
}

nb_pop <- 2
scenarios <- param_scenarios(nb_pop = nb_pop, nb_type1 = 1, nb_type2 = 1)


# ============================================================================
# FIGURE 1 : Probabilité de mortalité selon la taille z
# ============================================================================

df_demo <- data.frame()
types_pop <- c("Type 1", "Type 2")

for (i in 1:2) {
  type_actuel <- types_pop[i]
  
  for (g in genres) {
    p_surv <- scenarios$surv_params[[i]][[g]]
    p_grow <- scenarios$grow_params[[i]][[g]]
    
    s_val <- calc_survie(z = z, LE = p_surv["LE"], s_z = p_surv["s_z"])
    z_prime <- croissance_potentielle(z = z, perte = p_grow["perte"], dr = p_grow["dr"])
    
    df_demo <- rbind(df_demo, data.frame(
      z = z,
      genre = g,
      type_environnement = type_actuel,
      survie = s_val,
      z_prime = z_prime
    ))
  }
}

fig1_mortalite <- ggplot(
  df_demo,
  aes(x = z, y = 1 - survie, color = genre, linetype = type_environnement)
) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = couleurs_genres) +
  scale_linetype_manual(values = c("Type 1" = "solid", "Type 2" = "twodash")) +
  theme_minimal() +
  labs(
    title = "Figure 1 - Mortality probability",
    x = "Current size (z)",
    y = "Mortality probability",
    color = "Genus",
    linetype = "Environment"
  )

print(fig1_mortalite)


# ============================================================================
# FIGURE 2 : Survie au blanchissement (loi tronquée autour de la moyenne)
# ============================================================================

x_surv_blanch <- seq(0, 1, length.out = 500)

df_surv_blanch <- do.call(rbind, lapply(genres, function(g) {
  moy <- param_surv_blanchissement[[g]][["mean"]]
  ecart_type <- 0.1 * moy
  densite <- dtruncnorm(x_surv_blanch, a = 0.0001, b = 1, mean = moy, sd = ecart_type)
  
  data.frame(
    survie_blanchissement = x_surv_blanch,
    densite = densite,
    genre = g,
    moyenne = moy
  )
}))

fig2_survie_blanchissement <- ggplot(
  df_surv_blanch,
  aes(x = survie_blanchissement, y = densite, color = genre, fill = genre)
) +
  geom_area(alpha = 0.25, position = "identity") +
  geom_line(linewidth = 1.2) +
  geom_vline(
    data = distinct(df_surv_blanch, genre, moyenne),
    aes(xintercept = moyenne, color = genre),
    linetype = "dashed",
    linewidth = 0.8
  ) +
  scale_color_manual(values = couleurs_genres) +
  scale_fill_manual(values = couleurs_genres) +
  theme_minimal() +
  labs(
    title = "Figure 2 - Bleaching survival distribution around mean values",
    subtitle = "Truncated normal distribution on [0.0001, 1] with sd = 0.1 * mean (dashed lines: mean)",
    x = "Bleaching survival probability",
    y = "Density",
    color = "Genus",
    fill = "Genus"
  ) +
  theme(legend.position = "bottom")

print(fig2_survie_blanchissement)


# ============================================================================
# FIGURE 3 : Gain de surface net (A : tout z | B : zoom z in [0; 4])
# ============================================================================

df_croissance <- df_demo %>%
  mutate(
    gain_surface_net = (10^z_prime - 1) - (10^z - 1),
    gain_rayon_net   = sqrt((10^z_prime - 1) / pi) - sqrt((10^z - 1) / pi)
  )

df_croissance_zoom <- df_croissance %>%
  filter(z >= 0 & z <= 4)

fig3A_surface_tout_z <- ggplot(
  df_croissance,
  aes(x = z, y = gain_surface_net, color = genre, linetype = type_environnement)
) +
  geom_line(linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey40") +
  scale_color_manual(values = couleurs_genres) +
  scale_linetype_manual(values = c("Type 1" = "solid", "Type 2" = "twodash")) +
  theme_minimal() +
  labs(
    title = "A. Net surface gain (all z)",
    x = "Current size (z)",
    y = expression("Net surface gain ("*cm^2*")"),
    color = "Genus",
    linetype = "Environment"
  )

fig3B_surface_zoom <- ggplot(
  df_croissance_zoom,
  aes(x = z, y = gain_surface_net, color = genre, linetype = type_environnement)
) +
  geom_line(linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey40") +
  scale_color_manual(values = couleurs_genres) +
  scale_linetype_manual(values = c("Type 1" = "solid", "Type 2" = "twodash")) +
  coord_cartesian(xlim = c(0, 4)) +
  theme_minimal() +
  labs(
    title = "B. Net surface gain (zoom z in [0; 4])",
    x = "Current size (z)",
    y = expression("Net surface gain ("*cm^2*")"),
    color = "Genus",
    linetype = "Environment"
  )

fig3_gain_surface <- fig3A_surface_tout_z + fig3B_surface_zoom +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

print(fig3_gain_surface)


# ============================================================================
# FIGURE 4 : Gain de rayon net (A : tout z | B : zoom z in [0; 4])
# ============================================================================

fig4A_rayon_tout_z <- ggplot(
  df_croissance,
  aes(x = z, y = gain_rayon_net, color = genre, linetype = type_environnement)
) +
  geom_line(linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey40") +
  scale_color_manual(values = couleurs_genres) +
  scale_linetype_manual(values = c("Type 1" = "solid", "Type 2" = "twodash")) +
  theme_minimal() +
  labs(
    title = "A. Net radius gain (all z)",
    x = "Current size (z)",
    y = "Net radius gain (cm)",
    color = "Genus",
    linetype = "Environment"
  )

fig4B_rayon_zoom <- ggplot(
  df_croissance_zoom,
  aes(x = z, y = gain_rayon_net, color = genre, linetype = type_environnement)
) +
  geom_line(linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey40") +
  scale_color_manual(values = couleurs_genres) +
  scale_linetype_manual(values = c("Type 1" = "solid", "Type 2" = "twodash")) +
  coord_cartesian(xlim = c(0, 4)) +
  theme_minimal() +
  labs(
    title = "B. Net radius gain (zoom z in [0; 4])",
    x = "Current size (z)",
    y = "Net radius gain (cm)",
    color = "Genus",
    linetype = "Environment"
  )

fig4_gain_rayon <- fig4A_rayon_tout_z + fig4B_rayon_zoom +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

print(fig4_gain_rayon)


# ============================================================================
# FIGURE 5 : Distributions de taille (A priori & Recrues)
# ============================================================================

df_pops_long <- data.frame()
for (i in 1:nb_pop) {
  for (g in genres) {
    cohorte_init <- creer_cohortes(10, 0.5, 1.5, 0.3, 150, z, mesh)
    cohorte_init[70:100] <- 0
    cohorte_init <- cohorte_init / sum(cohorte_init) * 150
    
    df_pops_long <- rbind(df_pops_long, data.frame(
      Population = paste0("Pop", i),
      z = z,
      genre = g,
      abondance = cohorte_init
    ))
  }
}

df_recrues_long <- data.frame()
for (g in genres) {
  params <- recru_params[[g]]
  dist_rec <- dnorm(z, mean = params["recr_zmean"], sd = params["recr_zsd"])
  dist_rec <- dist_rec / sum(dist_rec)
  df_recrues_long <- rbind(df_recrues_long, data.frame(
    genre = g,
    z = z,
    densite = dist_rec
  ))
}

fig5A_pop_init <- df_pops_long %>%
  filter(Population == "Pop1") %>%
  ggplot(aes(x = z, y = abondance, fill = genre, color = genre)) +
  geom_area(alpha = 0.3, position = "identity") +
  geom_line(linewidth = 1) +
  scale_fill_manual(values = couleurs_genres) +
  scale_color_manual(values = couleurs_genres) +
  theme_minimal() +
  labs(
    title = "A. A priori population size distribution",
    x = "Size (z)",
    y = "Abundance / Density",
    fill = "Genus",
    color = "Genus"
  )

fig5B_recrues <- ggplot(df_recrues_long, aes(x = z, y = densite, fill = genre, color = genre)) +
  geom_area(alpha = 0.3, position = "identity") +
  geom_line(linewidth = 1) +
  scale_fill_manual(values = couleurs_genres) +
  scale_color_manual(values = couleurs_genres) +
  theme_minimal() +
  labs(
    title = "B. Recruit size distribution",
    x = "Size at settlement (z)",
    y = "Proportion / Density",
    fill = "Genus",
    color = "Genus"
  )

fig5_distributions <- fig5A_pop_init + fig5B_recrues + 
  plot_layout(guides = "collect") & 
  theme(legend.position = "bottom")

print(fig5_distributions)


# ============================================================================
# FIGURE 6 : Nombre de recrues produites et seuils de maturité sexuelle
# ============================================================================

diametre_reel <- sqrt((10^z - 1) / pi) * 2
fec_z <- 0.5
coef_dispersion_test <- 0.3

df_recrues_produites <- data.frame()
df_seuils <- data.frame()

for (g in genres) {
  p_rec <- recru_params[[g]]
  t_mat <- p_rec["taille_maturite"]
  fec_base <- p_rec["fec_base"]
  p_fix <- p_rec["prop_fixation"]
  
  mature_idx <- which(diametre_reel > t_mat)
  recrues_par_ind <- numeric(length(z))
  
  if (length(mature_idx) > 0) {
    z_mat_mean <- mean(z[mature_idx])
    larves_ind <- (fec_base + fec_z * (z[mature_idx] - z_mat_mean)) * Taille_reelle[mature_idx]
    recrues_par_ind[mature_idx] <- larves_ind * coef_dispersion_test * p_fix
  }
  
  surface_mat <- pi * (t_mat / 2)^2
  z_mat <- log10(surface_mat + 1)
  
  df_recrues_produites <- rbind(df_recrues_produites, data.frame(
    z = z,
    genre = g,
    recrues_produites = recrues_par_ind
  ))
  
  df_seuils <- rbind(df_seuils, data.frame(
    genre = g,
    z_mat = z_mat,
    taille_maturite = t_mat
  ))
}

fig6_recrues_produites <- ggplot(df_recrues_produites, aes(x = z, y = recrues_produites, color = genre)) +
  geom_line(linewidth = 1.2) +
  geom_vline(data = df_seuils, aes(xintercept = z_mat, color = genre), linetype = "dashed", linewidth = 0.8) +
  scale_color_manual(values = couleurs_genres) +
  theme_minimal() +
  labs(
    title = "Figure 6 - Number of recruits produced and maturity thresholds",
    subtitle = "Dashed lines: Sexual maturity diameter (cm) | Recruits = Larvae * prop_fixation",
    x = "Size (z)",
    y = "Number of recruits produced",
    color = "Genus"
  ) +
  theme(legend.position = "bottom")

print(fig6_recrues_produites)


# ============================================================================
# FIGURE 7 : Zoom (z de 0 à 3) sur le nombre de recrues produites
# ============================================================================

df_recrues_produites_zoom <- df_recrues_produites %>% filter(z >= 0 & z <= 3)

fig7_recrues_zoom <- ggplot(df_recrues_produites_zoom, aes(x = z, y = recrues_produites, color = genre)) +
  geom_line(linewidth = 1.2) +
  geom_vline(data = df_seuils, aes(xintercept = z_mat, color = genre), linetype = "dashed", linewidth = 0.8) +
  scale_color_manual(values = couleurs_genres) +
  coord_cartesian(
    xlim = c(0, 3), 
    ylim = c(0, max(df_recrues_produites_zoom$recrues_produites, na.rm = TRUE) * 1.05)
  ) + 
  theme_minimal() +
  labs(
    title = "Figure 7 - Zoom (z in [0; 3]) on recruits produced",
    subtitle = "Dashed lines: Sexual maturity diameter (cm) | Recruits = Larvae * prop_fixation",
    x = "Size (z)",
    y = "Number of recruits produced",
    color = "Genus"
  ) +
  theme(legend.position = "bottom")

print(fig7_recrues_zoom)