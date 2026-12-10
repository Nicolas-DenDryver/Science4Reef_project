print(paste("=================================================="))
print(paste("Analyse et visualisation des scénarios", network))
print(paste("=================================================="))

# ============================================================================
# ANALYSE STATISTIQUE ET VISUALISATION
# Figures 1 à 5 + Analyse des tendances + Distribution des surfaces finales
# ============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(stringr)
library(lmerTest)
library(emmeans)
library(performance)
library(viridis)
library(RColorBrewer)

setwd("C:/Users/nicol/Desktop/Césure/Polynésie/Simulations")

# ============================================================================
# 1. CHARGEMENT ET PRÉPARATION DES DONNÉES
# ============================================================================

print("Chargement du grand tableau global...")
network <- "linear"
df_global <- read.csv(
  paste0("Resultats_Globaux/Tableau_Global_Tous_Scenarios_", network, ".csv")
)

toutes_frequences <- c(
  "Once a year",
  "Once every 2 years",
  "Once every 3 years",
  "Once every 5 years"
)

df_global <- df_global %>%
  mutate(
    Frequence = factor(Frequence, levels = toutes_frequences),
    Groupe_Num = factor(
      str_extract(Scenario, "[0-9]+"),
      levels = as.character(1:5)
    ),
    Sous_Type = factor(
      str_extract(Scenario, "(?<=[0-9])[a-d]"),
      levels = c("a", "b", "c", "d")
    ),
    Connectivite = str_extract(Scenario, "c[0-9]+"),
    Annee_scaled = Annee / max(Annee),
    Sim_Unique = paste0(Scenario, "_", Simulation)
  ) %>%
  filter(Frequence %in% toutes_frequences)

# ============================================================================
# 2. THÈME GRAPHIQUE
# ============================================================================

my_theme <- theme_bw() +
  theme(
    strip.background = element_rect(
      fill = "grey95",
      color = "grey50"
    ),
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    plot.title = element_text(
      face = "bold",
      size = 13
    ),
    plot.subtitle = element_text(
      color = "grey40",
      size = 10
    ),
    legend.position = "bottom"
  )

print("Données prêtes. Lancement de l'analyse...")

# ============================================================================
# 3. BOUCLE PRINCIPALE SUR LES FRÉQUENCES
# ============================================================================

for (freq in toutes_frequences) {
  
  print("==================================================")
  print(paste("Traitement de la fréquence :", freq))
  print("==================================================")
  
  dossier_freq <- file.path(
    paste0("Resultats_Frequence_", network),
    gsub(" ", "_", freq)
  )
  
  dir.create(
    dossier_freq,
    showWarnings = FALSE,
    recursive = TRUE
  )
  
  df_freq <- df_global %>%
    filter(Frequence == freq)
  
  connectivites_uniques <- unique(df_freq$Connectivite)
  
  # ==========================================================================
  # PARTIE A : FIGURES 1 À 5 PAR NIVEAU DE CONNECTIVITÉ
  # ==========================================================================
  
  print("Réalisation des figures 1 à 5...")
  
  for (conn in connectivites_uniques) {
    
    if (is.na(conn)) next
    
    df_conn_sub <- df_freq %>%
      filter(Connectivite == conn)
    
    # ------------------------------------------------------------------------
    # RÉSUMÉ POUR LES FIGURES 1A ET 1B
    # ------------------------------------------------------------------------
    
    df_summary_grid <- df_conn_sub %>%
      group_by(
        Scenario,
        Groupe_Num,
        Sous_Type,
        Annee
      ) %>%
      summarise(
        Abondance_median = median(
          Abondance_Meta,
          na.rm = TRUE
        ),
        Abondance_q05 = quantile(
          Abondance_Meta,
          0.05,
          na.rm = TRUE
        ),
        Abondance_q95 = quantile(
          Abondance_Meta,
          0.95,
          na.rm = TRUE
        ),
        Surface_median = median(
          Surface_Meta_pct,
          na.rm = TRUE
        ),
        Surface_q05 = quantile(
          Surface_Meta_pct,
          0.05,
          na.rm = TRUE
        ),
        Surface_q95 = quantile(
          Surface_Meta_pct,
          0.95,
          na.rm = TRUE
        ),
        .groups = "drop"
      )
    
    # ========================================================================
    # FIGURE 1A : ABONDANCE
    # ========================================================================
    
    fig1A <- ggplot(
      df_summary_grid,
      aes(x = Annee)
    ) +
      
      geom_ribbon(
        aes(
          ymin = Abondance_q05,
          ymax = Abondance_q95,
          fill = "5–95% interval"
        ),
        alpha = 0.3
      ) +
      
      geom_line(
        aes(
          y = Abondance_median,
          color = "Median"
        ),
        linewidth = 1
      ) +
      
      facet_grid(Groupe_Num ~ Sous_Type) +
      
      scale_fill_manual(
        name = NULL,
        values = c("5–95% interval" = "steelblue")
      ) +
      
      scale_color_manual(
        name = NULL,
        values = c("Median" = "dodgerblue4")
      ) +
      
      labs(
        title = paste(
          "Figure 1A: Abundance Dynamics - Connectivity",
          toupper(conn)
        ),
        subtitle = paste(
          "Disturbance regime:",
          freq,
          "| Rows: Scenarios 1-5 | Cols: Variants a-d"
        ),
        x = "Simulation years",
        y = "Number of individuals"
      ) +
      
      guides(
        fill = guide_legend(order = 1),
        color = guide_legend(order = 2)
      ) +
      
      my_theme
    
    ggsave(
      filename = file.path(
        dossier_freq,
        paste0("Figure_1A_Abondance_Connectivity_", conn, ".png")
      ),
      plot = fig1A,
      width = 14,
      height = 12,
      dpi = 300,
      bg = "white"
    )
    
    # ========================================================================
    # FIGURE 1B : SURFACE
    # ========================================================================
    
    fig1B <- ggplot(
      df_summary_grid,
      aes(x = Annee)
    ) +
      
      geom_ribbon(
        aes(
          ymin = Surface_q05,
          ymax = Surface_q95,
          fill = "5–95% interval"
        ),
        alpha = 0.3
      ) +
      
      geom_line(
        aes(
          y = Surface_median,
          color = "Median"
        ),
        linewidth = 1
      ) +
      
      facet_grid(Groupe_Num ~ Sous_Type) +
      
      scale_fill_manual(
        name = NULL,
        values = c("5–95% interval" = "coral")
      ) +
      
      scale_color_manual(
        name = NULL,
        values = c("Median" = "firebrick")
      ) +
      
      scale_y_continuous(
        limits = c(0, 100),
        labels = function(x) paste0(x, "%")
      ) +
      
      labs(
        title = paste(
          "Figure 1B: Covered Surface Dynamics - Connectivity",
          toupper(conn)
        ),
        subtitle = paste(
          "Disturbance regime:",
          freq,
          "| Rows: Scenarios 1-5 | Cols: Variants a-d"
        ),
        x = "Simulation years",
        y = "Covered surface (%)"
      ) +
      
      guides(
        fill = guide_legend(order = 1),
        color = guide_legend(order = 2)
      ) +
      
      my_theme
    
    ggsave(
      filename = file.path(
        dossier_freq,
        paste0("Figure_1B_Surface_Connectivity_", conn, ".png")
      ),
      plot = fig1B,
      width = 14,
      height = 12,
      dpi = 300,
      bg = "white"
    )
    
    # ========================================================================
    # FIGURE 2 : DYNAMIQUE DES GENRES CORALLIENS
    # ========================================================================
    
    df_summary_genre_grid <- df_conn_sub %>%
      pivot_longer(
        cols = c(acropora, porites, pocillopora),
        names_to = "Genre",
        values_to = "Surface_pct"
      ) %>%
      group_by(
        Scenario,
        Groupe_Num,
        Sous_Type,
        Annee,
        Genre
      ) %>%
      summarise(
        Surface_median = median(
          Surface_pct,
          na.rm = TRUE
        ),
        Surface_q05 = quantile(
          Surface_pct,
          0.05,
          na.rm = TRUE
        ),
        Surface_q95 = quantile(
          Surface_pct,
          0.95,
          na.rm = TRUE
        ),
        .groups = "drop"
      ) %>%
      mutate(
        Genre = str_to_title(Genre)
      )
    
    fig2 <- ggplot(
      df_summary_genre_grid,
      aes(x = Annee)
    ) +
      
      geom_ribbon(
        aes(
          ymin = Surface_q05,
          ymax = Surface_q95,
          fill = Genre
        ),
        alpha = 0.3
      ) +
      
      geom_line(
        aes(
          y = Surface_median,
          color = Genre
        ),
        linewidth = 1
      ) +
      
      facet_grid(Genre ~ Groupe_Num + Sous_Type) +
      
      scale_fill_viridis_d(
        option = "viridis",
        name = "Coral genus"
      ) +
      
      scale_color_viridis_d(
        option = "viridis",
        name = "Coral genus"
      ) +
      
      scale_y_continuous(
        limits = c(0, 100),
        labels = function(x) paste0(x, "%")
      ) +
      
      labs(
        title = paste(
          "Figure 2: Coral Genus Dynamics - Connectivity",
          toupper(conn)
        ),
        subtitle = paste(
          "Disturbance regime:",
          freq,
          "| Genus x Scenarios"
        ),
        x = "Simulation years",
        y = "Surface (%)"
      ) +
      
      guides(
        fill = "none"
      ) +
      
      my_theme +
      
      theme(
        strip.text = element_text(size = 8)
      )
    
    ggsave(
      filename = file.path(
        dossier_freq,
        paste0("Figure_2_Genres_Connectivity_", conn, ".png")
      ),
      plot = fig2,
      width = 18,
      height = 10,
      dpi = 300,
      bg = "white"
    )
    
    # ------------------------------------------------------------------------
    # RÉSUMÉ POUR LES FIGURES 3, 4 ET 5
    # ------------------------------------------------------------------------
    
    df_summary_conn <- df_conn_sub %>%
      group_by(
        Scenario,
        Groupe_Num,
        Sous_Type,
        Annee
      ) %>%
      summarise(
        Abondance_mean = mean(
          Abondance_Meta,
          na.rm = TRUE
        ),
        Abondance_median = median(
          Abondance_Meta,
          na.rm = TRUE
        ),
        Abondance_sd = sd(
          Abondance_Meta,
          na.rm = TRUE
        ),
        Surface_mean = mean(
          Surface_Meta_pct,
          na.rm = TRUE
        ),
        Surface_median = median(
          Surface_Meta_pct,
          na.rm = TRUE
        ),
        Surface_sd = sd(
          Surface_Meta_pct,
          na.rm = TRUE
        ),
        SD_Surface = ifelse(
          !is.na(Surface_sd),
          Surface_sd,
          0
        ),
        .groups = "drop"
      )
    
    # ========================================================================
    # FIGURE 3 : DISPERSION DE LA SURFACE
    # ========================================================================
    
    fig3_conn <- ggplot(
      df_summary_conn,
      aes(
        x = Annee,
        y = SD_Surface,
        color = Groupe_Num,
        linetype = Sous_Type
      )
    ) +
      
      geom_line(linewidth = 1.1) +
      
      scale_color_brewer(
        palette = "Dark2",
        name = "Groupe de santé"
      ) +
      
      scale_linetype_manual(
        values = c(
          "solid",
          "dashed",
          "dotted",
          "longdash"
        ),
        name = "Sous-type d'auto-recrutement"
      ) +
      
      labs(
        title = paste(
          "Figure 3: Surface Dispersion - Connectivity",
          toupper(conn)
        ),
        subtitle = freq,
        x = "Years",
        y = "Standard Deviation of Surface (%)"
      ) +
      
      my_theme
    
    ggsave(
      filename = file.path(
        dossier_freq,
        paste0("Figure_3_SD_Surface_Connectivity_", conn, ".png")
      ),
      plot = fig3_conn,
      width = 10,
      height = 6,
      dpi = 300,
      bg = "white"
    )
    
    # ========================================================================
    # FIGURE 4 : ABONDANCE ET SURFACE MOYENNES
    # ========================================================================
    
    fig4A_conn <- ggplot(
      df_summary_conn,
      aes(
        x = Annee,
        y = Abondance_mean,
        color = Groupe_Num,
        linetype = Sous_Type
      )
    ) +
      
      geom_line(linewidth = 1.1) +
      
      scale_color_brewer(
        palette = "Dark2",
        name = "Groupe de santé"
      ) +
      
      scale_linetype_manual(
        values = c(
          "solid",
          "dashed",
          "dotted",
          "longdash"
        ),
        name = "Sous-type d'auto-recrutement"
      ) +
      
      labs(
        title = paste(
          "Figure 4A: Mean Abundance - Connectivity",
          toupper(conn)
        ),
        subtitle = freq,
        x = "Years",
        y = "Individuals"
      ) +
      
      my_theme
    
    fig4B_conn <- ggplot(
      df_summary_conn,
      aes(
        x = Annee,
        y = Surface_mean,
        color = Groupe_Num,
        linetype = Sous_Type
      )
    ) +
      
      geom_line(linewidth = 1.1) +
      
      scale_color_brewer(
        palette = "Dark2",
        name = "Groupe de santé"
      ) +
      
      scale_linetype_manual(
        values = c(
          "solid",
          "dashed",
          "dotted",
          "longdash"
        ),
        name = "Sous-type d'auto-recrutement"
      ) +
      
      scale_y_continuous(
        limits = c(0, 100),
        labels = function(x) paste0(x, "%")
      ) +
      
      labs(
        title = paste(
          "Figure 4B: Mean Surface Area - Connectivity",
          toupper(conn)
        ),
        subtitle = freq,
        x = "Years",
        y = "Surface (%)"
      ) +
      
      my_theme
    
    ggsave(
      filename = file.path(
        dossier_freq,
        paste0("Figure_4_Mean_Connectivity_", conn, ".png")
      ),
      plot = fig4A_conn / fig4B_conn,
      width = 10,
      height = 12,
      dpi = 300,
      bg = "white"
    )
    
    # ========================================================================
    # FIGURE 5 : ABONDANCE ET SURFACE MÉDIANES
    # ========================================================================
    
    fig5A_conn <- ggplot(
      df_summary_conn,
      aes(
        x = Annee,
        y = Abondance_median,
        color = Groupe_Num,
        linetype = Sous_Type
      )
    ) +
      
      geom_line(linewidth = 1.1) +
      
      scale_color_brewer(
        palette = "Dark2",
        name = "Groupe de santé"
      ) +
      
      scale_linetype_manual(
        values = c(
          "solid",
          "dashed",
          "dotted",
          "longdash"
        ),
        name = "Sous-type d'auto-recrutement"
      ) +
      
      labs(
        title = paste(
          "Figure 5A: Median Abundance - Connectivity",
          toupper(conn)
        ),
        subtitle = freq,
        x = "Years",
        y = "Individuals"
      ) +
      
      my_theme
    
    fig5B_conn <- ggplot(
      df_summary_conn,
      aes(
        x = Annee,
        y = Surface_median,
        color = Groupe_Num,
        linetype = Sous_Type
      )
    ) +
      
      geom_line(linewidth = 1.1) +
      
      scale_color_brewer(
        palette = "Dark2",
        name = "Groupe de santé"
      ) +
      
      scale_linetype_manual(
        values = c(
          "solid",
          "dashed",
          "dotted",
          "longdash"
        ),
        name = "Sous-type d'auto-recrutement"
      ) +
      
      scale_y_continuous(
        limits = c(0, 100),
        labels = function(x) paste0(x, "%")
      ) +
      
      labs(
        title = paste(
          "Figure 5B: Median Surface Area - Connectivity",
          toupper(conn)
        ),
        subtitle = freq,
        x = "Years",
        y = "Surface (%)"
      ) +
      
      my_theme
    
    ggsave(
      filename = file.path(
        dossier_freq,
        paste0("Figure_5_Median_Connectivity_", conn, ".png")
      ),
      plot = fig5A_conn / fig5B_conn,
      width = 10,
      height = 12,
      dpi = 300,
      bg = "white"
    )
    
  } # Fin de la boucle sur les connectivités
  
  
  # ==========================================================================
  # PARTIE B : MODÈLE MIXTE ET GRAPHIQUE DES TENDANCES
  # ==========================================================================
  
  print("Réalisation de l'analyse des tendances...")
  
  # On retire les 10 premières années pour l'analyse des tendances
  df_final_freq <- df_freq %>%
    filter(Annee > 10)
  
  if (nrow(df_final_freq) > 0) {
    
    print(paste("Ajustement du modèle mixte pour :", freq))
    
    # ------------------------------------------------------------------------
    # MODÈLE LINÉAIRE MIXTE
    # ------------------------------------------------------------------------
    
    modele_mixte2 <- lmer(
      Surface_Meta_pct ~ Scenario * Annee_scaled +
        (Annee_scaled | Sim_Unique),
      data = df_final_freq
    )
    
    print("--- ANOVA GLOBALE ---")
    print(anova(modele_mixte2))
    
    # ------------------------------------------------------------------------
    # CALCUL DES TENDANCES PAR SCÉNARIO
    # ------------------------------------------------------------------------
    
    print("Calcul des tendances temporelles (emtrends)...")
    
    tendances_scenarios <- emtrends(
      modele_mixte2,
      ~ Scenario,
      var = "Annee_scaled"
    )
    
    df_pentes_clean <- as.data.frame(
      test(tendances_scenarios, null = 0)
    )
    
    # ------------------------------------------------------------------------
    # ESTIMATION DE LA SURFACE FINALE À L'ANNÉE 50
    # ------------------------------------------------------------------------
    
    em_final_annee <- emmeans(
      modele_mixte2,
      ~ Scenario,
      at = list(Annee_scaled = 1)
    )
    
    df_final_state <- as.data.frame(
      summary(em_final_annee)
    ) %>%
      rename(
        Surface_Finale_Estimee = emmean,
        SE_Final = SE
      )
    
    # ------------------------------------------------------------------------
    # TABLEAU DE SYNTHÈSE
    # ------------------------------------------------------------------------
    
    df_synthese_globale <- df_pentes_clean %>%
      left_join(
        df_final_state %>%
          select(
            Scenario,
            Surface_Finale_Estimee,
            SE_Final
          ),
        by = "Scenario"
      ) %>%
      mutate(
        Groupe_Num = as.factor(
          str_extract(Scenario, "[0-9]+")
        ),
        Sous_Type = as.factor(
          str_extract(Scenario, "(?<=[0-9])[a-d]")
        ),
        Connectivite = as.factor(
          str_extract(Scenario, "c[0-9]+")
        )
      )
    
    # ========================================================================
    # GRAPHIQUE A : TENDANCES ISSUES DU MODÈLE LINÉAIRE MIXTE
    # ========================================================================
    
    min_y <- floor(
      min(
        df_synthese_globale$Annee_scaled.trend - 1,
        na.rm = TRUE
      )
    )
    
    max_y <- ceiling(
      max(
        df_synthese_globale$Annee_scaled.trend + 1,
        na.rm = TRUE
      )
    )
    
    p_trend <- ggplot(
      df_synthese_globale,
      aes(
        x = Connectivite,
        y = Annee_scaled.trend,
        color = Groupe_Num,
        shape = Sous_Type
      )
    ) +
      
      geom_point(
        size = 3.5,
        position = position_dodge(width = 0.5)
      ) +
      
      geom_errorbar(
        aes(
          ymin = Annee_scaled.trend - 1.96 * SE,
          ymax = Annee_scaled.trend + 1.96 * SE
        ),
        width = 0.2,
        position = position_dodge(width = 0.5)
      ) +
      
      scale_shape_manual(
        values = c(
          "a" = 16,
          "b" = 17,
          "c" = 18,
          "d" = 8
        ),
        name = "Sous-Type"
      ) +
      
      scale_color_brewer(
        palette = "Dark2",
        name = "Groupe"
      ) +
      
      scale_y_continuous(
        breaks = seq(min_y, max_y, by = 1),
        minor_breaks = seq(min_y, max_y, by = 0.5)
      ) +
      
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        color = "red",
        linewidth = 0.8
      ) +
      
      theme_minimal(base_size = 11) +
      
      labs(
        title = "A. Temporal trends",
        subtitle = paste(
          "Disturbance frequency:",
          freq
        ),
        x = "Connectivity level",
        y = "Trend slope (Annee_scaled.trend)",
        color = "Health group",
        shape = "Self-recruitment subtype"
      ) +
      
      theme(
        legend.position = "bottom",
        panel.grid.minor = element_line(
          color = "grey92",
          linetype = "dotted"
        )
      )
    
    # Sauvegarde du graphique A seul
    ggsave(
      filename = file.path(
        dossier_freq,
        "Graphique_A_Tendances_Modele_Mixte.png"
      ),
      plot = p_trend,
      width = 11,
      height = 8,
      dpi = 300,
      bg = "white"
    )
    
    
    # ========================================================================
    # GRAPHIQUE B : DISTRIBUTION DES SURFACES FINALES SUR 100 SIMULATIONS
    # ========================================================================
    
    print("Calcul des surfaces finales individuelles...")
    
    # ------------------------------------------------------------------------
    # EXTRACTION DE LA SURFACE FINALE DE CHAQUE SIMULATION
    # ------------------------------------------------------------------------
    
    # Chaque ligne correspond à une simulation indépendante.
    # On conserve la valeur de surface de sa dernière année simulée.
    
    df_simulations <- df_final_freq %>%
      group_by(
        Scenario,
        Groupe_Num,
        Sous_Type,
        Connectivite,
        Sim_Unique
      ) %>%
      summarise(
        Surface_Finale = Surface_Meta_pct[
          which.max(Annee)
        ],
        Annee_Finale = max(Annee, na.rm = TRUE),
        .groups = "drop"
      )
    
    print(
      paste(
        "Nombre de simulations individuelles :",
        nrow(df_simulations)
      )
    )
    
    # ------------------------------------------------------------------------
    # GRAPHIQUE EN VIOLON
    # ------------------------------------------------------------------------
    
    p_surface_finale <- ggplot(
      df_simulations,
      aes(
        x = Connectivite,
        y = Surface_Finale,
        color = Groupe_Num,
        fill = Groupe_Num,
        group = interaction(
          Connectivite,
          Groupe_Num,
          Sous_Type
        )
      )
    ) +
      
      # Distribution des 100 simulations
      geom_violin(
        trim = FALSE,
        scale = "width",
        alpha = 0.25,
        position = position_dodge(width = 0.6)
      ) +
      
      # Boîte à moustaches à l'intérieur des violons
      geom_boxplot(
        width = 0.12,
        outlier.shape = NA,
        alpha = 0.4,
        position = position_dodge(width = 0.6)
      ) +
      
      # Médiane de chaque distribution
      # La forme correspond au sous-type, comme dans le graphique A.
      stat_summary(
        aes(
          shape = Sous_Type,
          group = interaction(
            Connectivite,
            Groupe_Num,
            Sous_Type
          )
        ),
        fun = median,
        geom = "point",
        size = 2.8,
        position = position_dodge(width = 0.6)
      ) +
      
      scale_color_brewer(
        palette = "Dark2",
        name = "Groupe"
      ) +
      
      scale_fill_brewer(
        palette = "Dark2",
        name = "Groupe"
      ) +
      
      scale_shape_manual(
        values = c(
          "a" = 16,
          "b" = 17,
          "c" = 18,
          "d" = 8
        ),
        name = "Sous-Type"
      ) +
      
      scale_y_continuous(
        limits = c(0, 100),
        breaks = seq(0, 100, by = 20),
        labels = function(x) paste0(x, "%")
      ) +
      
      labs(
        title = "B. Distribution of final surface cover",
        subtitle = paste(
          "Final surface cover across individual simulations |",
          freq
        ),
        x = "Connectivity level",
        y = "Final surface cover (%)"
      ) +
      
      guides(
        fill = "none"
      ) +
      
      theme_minimal(base_size = 11) +
      
      theme(
        legend.position = "bottom",
        panel.grid.minor = element_line(
          color = "grey92",
          linetype = "dotted"
        )
      )
    
    # Sauvegarde du graphique B seul
    ggsave(
      filename = file.path(
        dossier_freq,
        "Graphique_B_Distribution_Surface_Finale.png"
      ),
      plot = p_surface_finale,
      width = 11,
      height = 8,
      dpi = 300,
      bg = "white"
    )
    
    
    
    # ========================================================================
    # RÉSULTATS DU MODÈLE MIXTE
    # ========================================================================
    
    print("--- RÉSULTATS DU MODÈLE MIXTE ---")
    
    r2_resultats <- r2(modele_mixte2)
    
    print(r2_resultats)
    
    print(
      paste(
        "Le design des scénarios explique",
        round(
          as.numeric(r2_resultats$R2_conditional) * 100,
          2
        ),
        "% de la variance totale pour la fréquence :",
        freq
      )
    )
    
  } # Fin de la condition sur les données disponibles
  
} # Fin de la boucle sur les fréquences


print("==================================================")
print("Traitement et sauvegarde des fréquences terminés !")
print("==================================================")