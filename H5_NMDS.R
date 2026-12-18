library(readxl)
library(tidyverse)
library(vegan)
library(F2Adonis2)
library(Hmisc)
library(dplyr)
library(agricolae)
library(FSA)
library(ggplot2)
library(ggiraph)
library(ggiraphExtra)
library(ggpubr)
library(rstatix)
library(MASS)
library(lmtest)
library(car)
library(corrplot)
library(ggrepel)
library(ggforce)
library(RVAideMemoire)
# install.packages("ggnewscale")
library(ggnewscale)

setwd("~/Unil/MASTER/TM/Analyses pédologiques/Résultats")

df <- read_excel("Amibes_Général.xlsx")

# ===========================================================================
# Préparation des données ----------------------------------------------------
df[is.na(df)] <- 0
df_clean <- df[, colSums(df != 0, na.rm = TRUE) > 0]             # enlève les colonnes qui ont que des 0
df_clean <- df_clean[-69,]                                       # - P1F4
df_clean <- df_clean[-69,]                                       # - P2F4
df_clean <- df_clean[-74,]                                       # - P2F6 (40 cm)
# df_clean <- df_clean[-68,]
df_clean[,7:71] <- decostand(df_clean[,7:71], method="hellinger")           

old_names <- colnames(df_clean)[7:71]
short_names <- sapply(old_names, function(x){
  mots <- strsplit(x, " ")[[1]]
  if(length(mots)>=2){
    paste0(substr(mots[1],1,3), "_", substr(mots[2],1,3))
  } else {
    substr(x,1,6)
  }
})
short_names <- make.unique(short_names)
colnames(df_clean)[7:71] <- short_names

# NMDS GENERALE (calcul des scores) --------------------------------------------
mat_nmds <- df_clean %>% 
  dplyr::select(-x,-y,-Couvert_reel, -Profondeur, -Placettes, -TOTAL) %>%           
  column_to_rownames(var = "Nom_échantillon")
mat_env_nmds <- df_clean %>% 
  dplyr::select(Nom_échantillon, x, y, Couvert_reel, Profondeur, Placettes)

set.seed(123)
nmds <- metaMDS(mat_nmds, k=2, distance="bray")

nmds_stress <- nmds$stress
#nmds_stress

sites_scores_df <- vegan::scores(nmds, display = "sites") %>%
  as.data.frame() %>%
  mutate(veget = mat_env_nmds$Couvert_reel,                                       # simplificaiton des variables env. 
         sample = mat_env_nmds$Nom_échantillon,
         prof = mat_env_nmds$Profondeur, 
         placettes = mat_env_nmds$Placettes)      

hulls_nmds <- sites_scores_df %>%
  group_by(veget) %>%
  slice(chull(NMDS1, NMDS2)) %>%
  ungroup()
hulls_nmds <- bind_rows(hulls_nmds, hulls_nmds %>% group_by(veget) %>% slice(1))
centroids <- sites_scores_df %>%
  group_by(veget) %>%
  dplyr::summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

species_scores_df <- vegan::scores(nmds, display = "species") %>% 
  as.data.frame() %>%
  mutate(species = rownames(.))

# Préparation manuelle d'une palette de couleur -------------------------------
sites_scores_df$veget_prof <- paste(sites_scores_df$veget, sites_scores_df$prof, sep = "_")
couleurs_combinées <- c(
  "Carex limosa_30 cm" = "grey60",  
  "Carex limosa_surface" = "grey10", 
  "Pinus uncinata_30 cm" = "grey60",  
  "Pinus uncinata_surface"    = "grey10", 
  "Sarracenia purpurea_30 cm" = "grey60",  
  "Sarracenia purpurea_surface" = "grey10",
  "Sphagnum sp._30 cm" = "grey60",  
  "Sphagnum sp._surface"    = "grey10",  
  "Vaccinium sp._surface"    = "grey10", 
  "Caricetum FE_surface" = "grey10", 
  "Caricetum FE_30 cm" = "grey60",
  "Sphagnetum FE_surface" = "grey10", 
  "Sphagnetum FE_30 cm" = "grey60",
  "Sphagnetum FE_60 cm" = "#1965B0",
  "Pinetum FE_surface" = "grey10",
  "Pinetum FE_30 cm" = "grey60", 
  "Pinetum FE_60 cm" = "#1965B0",
  "Pinetum - Picetum FE_surface" = "grey10",
  "Picetum FE_surface" = "grey10", 
  "Picetum FE_30 cm" = "grey60", 
  "Picetum FE_60 cm" = "#1965B0",
  "Ecotone FE_surface" = "grey10", 
  "Ecotone FE_30 cm" = "grey60", 
  "Ecotone FE_60 cm" = "#1965B0"
)

# PLOT NMDS GENERALE ----------------------------------------------------------

couleurs_prof <- c("30 cm" = "grey80", "surface" = "grey10", "60 cm" = "#1965B0")

ggplot(sites_scores_df, aes(x = NMDS1, y = NMDS2)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  stat_ellipse(aes(group = prof, color = prof),
               type = "t", level = 0.7,
               linetype = "solid", linewidth = 0.6) +
  scale_color_manual(values = couleurs_prof, guide = "none") +
  new_scale_color() +
  scale_fill_manual(name = "Profondeur d'échantillonnage", values = couleurs_prof,
                    breaks = c("surface","30 cm", "60 cm")) +                                           # fake légende pour chaque profondeur
  geom_point(data = data.frame(NMDS1 = NA_real_, NMDS2 = NA_real_, 
                               prof = c("30 cm", "60 cm", "surface")),
             aes(x = NMDS1, y = NMDS2, fill = prof),
             shape = 21, size = 3) +
  # geom_line(aes(group = placettes),                                                                    # pour ajout des trajectoires                                                                # ajout des trajectoires 
  #           linetype = "dotted",
  #           color = "grey30",
  #           linewidth = 0.4) +
  geom_point(aes(color = veget_prof, shape = veget), size = 2.8, stroke = 1) +                           # modifier shape = x si besoin & stroke met en gras 
  scale_color_manual(values = couleurs_combinées, guide = "none") +
  scale_shape_manual(name = "Couvert végétal", values = c(0, 1, 2, 5, 6, 15, 9, 17, 18, 19, 7)) +
  # geom_point(data = species_scores_df, aes(x = NMDS1, y = NMDS2)) +                                    # ajout des noms des espèces
  # geom_text_repel(data = species_scores_df, aes(x = NMDS1, y = NMDS2, label = species),size=3) +
  labs(x = "NMDS1", y = "NMDS2") +
  theme_minimal()

# =============================================================================
# CREATION DES SOUS-NMDS ------------------------------------------------------
# NMDS 1 : Pinus T / NMDS 2 : Vaccinium T / NMDS 3 : Sarracenia T / NMDS 4 : FE

# NMDS 1 ----------------------------------------------------------------------
# Sélection que de Pinus T 
Pinus <- sites_scores_df %>%
  filter(veget=="Pinus uncinata")%>%
  pull(placettes) %>%
  unique()

df_pinus <- sites_scores_df %>%
  filter(placettes %in% Pinus)

# Pinus PLOT (avec trajectoires)
ggplot(sites_scores_df, aes(x = NMDS1, y = NMDS2)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  scale_color_manual(values = couleurs_combinées, guide = "none", drop = FALSE) +
  scale_shape_manual(name = "Couvert végétal", values = c(0, 1, 2, 5, 6, 15, 9, 17, 18, 19, 7), drop = FALSE) +
  scale_fill_manual(name = "Profondeur d'échantillonnage",
                    values = c("30 cm" = "grey80", "surface" = "grey10"), breaks = c("surface","30 cm")) +
  geom_point(data = data.frame(NMDS1 = NA_real_, NMDS2 = NA_real_,
                               prof = c("30 cm", "60 cm", "surface")),
             aes(x = NMDS1, y = NMDS2, fill = prof),
             shape = 21, size = 3) +
  geom_point(aes(shape = veget), color = "grey85", size = 2, stroke = 0.6) +
  geom_line(data = df_pinus, aes(group = placettes),
            linetype = "dotted", color = "grey30", linewidth = 0.5) +
  geom_point(data = df_pinus, aes(color = veget_prof, shape = veget),
             size = 2.8, stroke = 1) +
  coord_cartesian(xlim = range(sites_scores_df$NMDS1),
                  ylim = range(sites_scores_df$NMDS2)) +
  labs(x = "NMDS1", y = "NMDS2") +
  theme_minimal()


# NMDS 2 ----------------------------------------------------------------------
# Sélection que de Sarracenia T 
Sarra <- sites_scores_df %>%
  filter(veget=="Sarracenia purpurea", prof == "surface")%>%
  pull(placettes) %>%
  unique()

df_sarra <- sites_scores_df %>%
  filter(placettes %in% Sarra)

df_sarra <- df_sarra[-1,]

# Sarracenia purpurea PLOT (avec trajectoires)
ggplot(sites_scores_df, aes(x = NMDS1, y = NMDS2)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  scale_color_manual(values = couleurs_combinées, guide = "none", drop = FALSE) +
  scale_shape_manual(name = "Couvert végétal", values = c(0, 1, 2, 5, 6, 15, 9, 17, 18, 19, 7), drop = FALSE) +
  scale_fill_manual(name = "Profondeur d'échantillonnage",
                    values = c("30 cm" = "grey80", "surface" = "grey10"), breaks = c("surface","30 cm")) +
  geom_point(data = data.frame(NMDS1 = NA_real_, NMDS2 = NA_real_,
                               prof = c("30 cm", "60 cm", "surface")),
             aes(x = NMDS1, y = NMDS2, fill = prof),
             shape = 21, size = 3) +
  geom_point(aes(shape = veget), color = "grey85", size = 2, stroke = 0.6) +
  geom_line(data = df_sarra, aes(group = placettes),
            linetype = "dotted", color = "grey30", linewidth = 0.5) +
  geom_point(data = df_sarra, aes(color = veget_prof, shape = veget),
             size = 2.8, stroke = 1) +
  coord_cartesian(xlim = range(sites_scores_df$NMDS1),
                  ylim = range(sites_scores_df$NMDS2)) +
  labs(x = "NMDS1", y = "NMDS2") +
  theme_minimal()

# NMDS 3 ----------------------------------------------------------------------
# Sélection que de Vaccinium T 
Vacc <- sites_scores_df %>%
  filter(veget=="Vaccinium sp.")%>%
  pull(placettes) %>%
  unique()

df_vacc <- sites_scores_df %>%
  filter(placettes %in% Vacc)

# Vaccinium sp. PLOT (avec trajectoires)
ggplot(sites_scores_df, aes(x = NMDS1, y = NMDS2)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  scale_color_manual(values = couleurs_combinées, guide = "none", drop = FALSE) +
  scale_shape_manual(name = "Couvert végétal", values = c(0, 1, 2, 5, 6, 15, 9, 17, 18, 19, 7), drop = FALSE) +
  scale_fill_manual(name = "Profondeur d'échantillonnage",
                    values = c("30 cm" = "grey80", "surface" = "grey10"), breaks = c("surface","30 cm")) +
  geom_point(data = data.frame(NMDS1 = NA_real_, NMDS2 = NA_real_,
                               prof = c("30 cm", "60 cm", "surface")),
             aes(x = NMDS1, y = NMDS2, fill = prof),
             shape = 21, size = 3) +
  geom_point(aes(shape = veget), color = "grey85", size = 2, stroke = 0.6) +
  geom_line(data = df_vacc, aes(group = placettes),
            linetype = "dotted", color = "grey30", linewidth = 0.5) +
  geom_point(data = df_vacc, aes(color = veget_prof, shape = veget),
             size = 2.8, stroke = 1) +
  coord_cartesian(xlim = range(sites_scores_df$NMDS1),
                  ylim = range(sites_scores_df$NMDS2)) +
  labs(x = "NMDS1", y = "NMDS2") +
  theme_minimal()


# NMDS 4 -----------------------------------------------------------------------
# Sélection que des placettes FE
FE <- c("Pinetum FE", "Picetum FE", "Pinetum - Picetum FE", "Ecotone FE", "Sphagnetum FE", "Caricetum FE")    # ORDRE ECOTONE FAUX 
FEe <- sites_scores_df %>%
  filter(veget%in% FE)%>%
  pull(placettes) %>%
  unique()

df_FE <- sites_scores_df %>%
  filter(placettes %in% FEe)

# Ordre pour les trajectoires (surface > 30 cm > 60 cm)
df_FE <- df_FE %>%
  mutate(prof = factor(prof, levels = c("surface", "30 cm", "60 cm"))) %>%
  arrange(placettes, prof)

# FE PLOT 
ggplot(sites_scores_df, aes(x = NMDS1, y = NMDS2)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  scale_color_manual(values = couleurs_combinées, guide = "none", drop = FALSE) +
  scale_shape_manual(name = "Couvert végétal", values = c(0, 1, 2, 5, 6, 15, 9, 17, 18, 19, 7), drop = FALSE) +
  scale_fill_manual(name = "Profondeur d'échantillonnage",                                                         # création manuelle d'une légende              
                    values = c("30 cm" = "grey80", "surface" = "grey10", "60 cm" = "#1965B0"),
                    breaks = c("surface", "30 cm", "60 cm")) +                               
  geom_point(data = data.frame(NMDS1 = NA_real_, NMDS2 = NA_real_,
                               prof = c("30 cm", "60 cm", "surface")),
             aes(x = NMDS1, y = NMDS2, fill = prof),
             shape = 21, size = 3) +
  geom_point(aes(shape = veget), color = "grey85", size = 2, stroke = 0.6) +
  geom_path(data = df_FE, aes(group = placettes),
            linetype = "dotted", color = "grey30", linewidth = 0.5) +
  geom_point(data = df_FE, aes(color = veget_prof, shape = veget),
             size = 2.8, stroke = 1) +
  coord_cartesian(xlim = range(sites_scores_df$NMDS1),
                  ylim = range(sites_scores_df$NMDS2)) +
  labs(x = "NMDS1", y = "NMDS2") +
  theme_minimal()

# ===========================================================================
# PERMANOVA GENERALE --------------------------------------------------------
df_clean <- df_clean[-1,]
matrice_spe_tot <- df_clean[,7:(ncol(df_clean)-1)]
dist_bray_tot <- vegdist(matrice_spe_tot, method="bray")

# Données abiotiques 
df0 <- read_excel("Données_Env_Général.xlsx") 
compl_placettes <- read_excel("Compléments_placettes.xlsx")
df <- merge(df0, compl_placettes)
df <- df[-1,]

df$HR <- as.numeric(df$HR)
df$PAF <- as.numeric(df$PAF)
df$N_pourc <- as.numeric(df$N_pourc)
df$C_pourc <- as.numeric(df$C_pourc)
df$C_N <- as.numeric(df$C_N)
df$Couvert_reel <- as.factor(df$Couvert_reel)
df$Profondeur <- as.factor(df$Profondeur)

df <- df[-68,]
df <- df[-73,]
df <- df[-74,]                              # total : 73 lignes, comme la matrice espèce, et dans le même ordre !!

# Test de la colinéarité et corrélation des variables -------------
# (1) Corrélation (liens entre les paires de variables)
vars <- df[, c("pH","C_pourc","N_pourc","HR","PAF","C_N")]

cor_matrix <- cor(vars, use = "complete.obs", method = "pearson")                 # Que ce soit avec Peason ou Spearman, C_pourc, N_pourc et C_N sont très corrélés (surtout N_pourc et C_N)
cor_matrix <- cor(vars, use = "complete.obs", method = "spearman")
print(round(cor_matrix, 2))

# (2) colinéarité 
# (capacité d'une combinaison des variables dans la prédiction d'une autre)
set.seed(1)
df$y_bid <- rnorm(nrow(df))                                                       # on tire des nombres au hasard qu'on place ensuite dans une nouvelle colonne
                                                                                  # le VIF ne s'occupe que des variables que l'on teste (fait une régression de chaque variable sur toutes les autres)
                                                                                  # c'est juste que le modèle ne peut pas être run sans variable réponse, alors on en crée une de toute pièce. 

# mod_test <- lm(pH ~ C_pourc + N_pourc + HR + PAF + C_N, data = df)                # ici pH sert de "y" au pif 
# vif(mod_test)                                                                     # Idem, N_pourc et C_N problématiques 

# Toutes les variables 
vif(lm(y_bid ~ pH + C_pourc + N_pourc + C_N + HR + PAF, data = df))

#  sans C% et N%
vif(lm(y_bid ~ pH + C_N + HR + PAF, data = df))

# sans C:N
vif(lm(y_bid ~ pH + C_pourc + N_pourc + HR + PAF, data = df))

# sans N%
vif(lm(y_bid ~ pH + C_pourc + C_N + HR + PAF, data = df))                            # pas mal, et permet de garder 5/6 variables


# Autre précision pour la PERMANOVA ----- 
# by "terms" stipule qu'on assume que les premières variables ont plus d'importance que celles qui suivent 
# dans l'explication de la composition et la réparition des communautés (décomposition séquentielle de la variance)
# by "margin" test l'effet propre de chaque variable si on retire l'effet de toutes les autres 
# Comme je ne connais pas l'ordre d'importance, je pense qu'il est mieux d'utiliser by = "margin". 

# Permanova générale => on ne peut pas réellement mettre les couverts végétaux comme variable à tester dans le modèle
# car dans le transect en direction de l'ancienne fosse d'exploitation, on a par exemple la Pinède-Pessière qui n'est
# représenté qu'une fois... l'homogénéité des dispersions ne sera ainis dans tous els cas pas respectée... et sans aucun
# réplicas, ces différences seront difficiles à analyser... 

p <- adonis2(dist_bray_tot ~ pH + HR + PAF + C_pourc + C_N, data=df,method = "bray", permutations = 999, by="margin")                           # modèle sig. 
print(p)
# p2 <- adonis2(dist_bray_tot ~ Profondeur + pH + HR + PAF + C_pourc + C_N, data=df,method = "bray", permutations = 999, by="margin")                           # modèle sig. 
# print(p2)


# --------------- Dernier détail : 
# Comme Profondeur ressort largement, c'est important de vérifier quelques postulats (homogénéité de la dispersion multivariée)
# disp <- betadisper(dist_bray_tot, df$Profondeur)
# anova(disp)
# permutest(disp)                                                                   # ok. 
# boxplot(disp) 


# test du couvert végétal en séparé : F2Adonis2 car unbalanced design et dispersion hétérogène 
# set.seed(123)
# meta_tot    <- data.frame(Couvert = droplevels(factor(df$Couvert_reel)))
# F2_adonis2(dist_bray_tot ~ Couvert, data = meta_tot,                              # Ne peut pas être testé car Pinède_pessière < 2 observations (que P1F4)...
#            permutations = 999,
#            bootstrap = TRUE, bias.adjust = TRUE,
#            plot.dist = FALSE)


# # Diff. sig. entre profondeur et surface sur l'ensemble de la tourbière ?
# dfSurface <- df[df$Profondeur=="surface",]
# dfProfondeur <- df[df$Profondeur=="30 cm",]
# dfSurface <- dfSurface[-33,]
# 
# wilcox.test(dfSurface$pH, dfProfondeur$pH, paire=TRUE)                              # uniquement pH et HR qui sont sig. différents entre la surface et 30 cm.    
# wilcox.test(dfSurface$HR, dfProfondeur$HR, paire=TRUE)
# wilcox.test(dfSurface$PAF, dfProfondeur$PAF, paire=TRUE)
# wilcox.test(dfSurface$C_pourc, dfProfondeur$C_pourc, paire=TRUE)
# wilcox.test(dfSurface$N_pourc, dfProfondeur$N_pourc, paire=TRUE)
# wilcox.test(dfSurface$C_N, dfProfondeur$C_N, paire=TRUE)
