library(readxl)
library(tidyverse)
library(vegan)
library(Hmisc)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggiraph)
library(ggpubr)
library(rstatix)
library(MASS)
library(lmtest)
library(car)
library(corrplot)
library(ggrepel)
library(ggforce)
library(FD)
library(ggnewscale)

setwd("~/Unil/MASTER/TM/Analyses pédologiques/Résultats")

# ===========================================================================
# Import des données de base ------------------------------------------------
df <- read_excel("NMDS_TOUTOUT_T.xlsx")
df[is.na(df)] <- 0
df_clean <- df[, colSums(df != 0, na.rm = TRUE) > 0]  

# NMDS TRANSITIONS ==========================================================
df_clean_hell <- decostand(df_clean[,6:68], method="hellinger")  

old_names <- colnames(df_clean_hell)
short_names <- sapply(old_names, function(x){
  mots <- strsplit(x, " ")[[1]]
  if(length(mots)>=2){
    paste0(substr(mots[1],1,3), "_", substr(mots[2],1,3))
  } else {
    substr(x,1,6)
  }
})
short_names <- make.unique(short_names)
colnames(df_clean_hell) <- short_names

rownames(df_clean_hell) <- df_clean[[1]]

mat_env_nmds <- df_clean %>% 
  dplyr::select(Nom_échantillon, Couvert_actuel,Transitions, Profondeur, Placettes)
set.seed(123)
nmds <- metaMDS(df_clean_hell, k=2, distance="bray")

nmds_stress <- nmds$stress
#nmds_stress

sites_scores_df <- vegan::scores(nmds, display = "sites") %>%
  as.data.frame() %>%
  mutate(veget = mat_env_nmds$Couvert_actuel,                                    # simplificaiton des variables hors espèces 
         sample = mat_env_nmds$Nom_échantillon,
         transi = mat_env_nmds$Transitions,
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

sites_scores_df$veget_prof <- paste(sites_scores_df$veget, sites_scores_df$prof, sep = "_")

couleurs_combinées <- c(
  "Carex limosa_profondeur" = "grey50",  
  "Carex limosa_surface"    = "grey10", 
  "Pinus uncinata_profondeur" = "grey50",  
  "Pinus uncinata_surface"    = "grey10", 
  "Sarracenia purpurea_profondeur" = "grey50",  
  "Sarracenia purpurea_surface"    = "grey10",
  "Sphagnum sp._profondeur" = "grey50",  
  "Sphagnum sp._surface"    = "grey10",  
  "Vaccinium sp._surface"    = "grey10"   
)

ggplot(sites_scores_df, aes(x = NMDS1, y = NMDS2)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +                                     # ajout des axes de la NMDS
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey10", linewidth = 0.5) +
  scale_color_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265","#DC050C"), name="Couvert végétal") +
  scale_fill_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265","#DC050C"), name="Couvert végétal") +
  geom_bspline_closed(data = hulls_nmds,                                                                                   # pour ellipses remplies
                      aes(x = NMDS1, y = NMDS2, fill = veget, group = veget),                                              # geom_polygon ou geom_bspline_closed pour autre représentation
                      alpha = 0.3, color = NA) +
  new_scale_color()+
  new_scale_fill()+
  scale_color_manual(values = couleurs_combinées, guide = "none") +
  scale_shape_manual(values = c(0, 1, 2, 5, 6, 15, 9, 17, 18, 19, 10),
                     name = "Transitions 1995-2025",
                     labels = c(
                       "carex_carex" = "Carex limosa → Carex limosa",
                       "carex_sarra" = "Carex limosa → Sarracenia purpurea",
                       "carex_sph"   = "Carex limosa → Sphagnum sp.",
                       "pinus_pinus" = "Pinus uncinata → Pinus uncinata",
                       "sarra_pinus" = "Sarracenia purpurea → Pinus uncinata",
                       "sarra_sarra" = "Sarracenia purpurea → Sarracenia purpurea",
                       "sarra_sph"   = "Sarracenia purpurea → Sphagnum sp.",
                       "sph_pinus"   = "Sphagnum sp. → Pinus uncinata",
                       "sph_sarra"   = "Sphagnum sp. → Sarracenia purpurea",
                       "sph_sph"     = "Sphagnum sp. → Sphagnum sp.",
                       "sph_vacc"    = "Sphagnum sp. → Vaccinium sp.")) +
  scale_fill_manual(name = "Profondeur d'échantillonnage",                                                             # fake légende profondeur - surface noir et gris
                    values = c("30 cm" = "grey80", "surface" = "grey20"),
                    breaks = c("surface", "30 cm")) +
  geom_point(data = data.frame(NMDS1 = NA_real_, NMDS2 = NA_real_,
                               prof = c("30 cm", "surface")),
             aes(x = NMDS1, y = NMDS2, fill = prof),
             shape = 21, size = 3) +
  geom_line(aes(group = placettes),                                                                                    # ajout des trajectoires 
            linetype = "dotted",
            color = "grey30",
            linewidth = 0.4) +
  geom_point(aes(color = veget_prof, shape= transi), size = 2.8, stroke = 1) +                                         # modifier shape = x selon besoins => STROKE met en gras, changer si besoin 
  labs(x = paste0("NMDS1"),
       y = paste0("NMDS2")) +
  # geom_point(data = species_scores_df, aes(x = NMDS1, y = NMDS2)) +                                                  # ajout des noms des espèces
  # geom_text_repel(data = species_scores_df, aes(x = NMDS1, y = NMDS2, label = species),size=3) +
  theme_bw() +
  guides(                                          # ordre des légendes
    fill_ggnewscale_1 = guide_legend(order = 1),   # Couvert végétal
    fill     = guide_legend(order = 2),            # Profondeur
    shape    = guide_legend(order = 3)             # Transitions
  )

# L'échantillon (em_6710) de sarra-sarra éloigné des autres pourrait s'expliquer par le fait qu'il ne représente peut-être pas la communauté actuellement en place. 
# Le nombre d'individus vivants = 4 (seulement 2/60 des Hya.elegans et 2/14 des Hya.papilio)

# ===========================================================================
# H2 a) --------------------------------------------------------------------
traits <- read_excel("TRAITS.xlsx")
rownames(traits) <- traits[[1]]

# 1. Surface ---------------------------------------------------------------
dfSurface <- df_clean[df_clean$Profondeur=="surface",]
matrice_espèces <- dfSurface[,6:68]

# ------ 1ère étape : faire en sorte que le nom des lignes de traits = ceux des colonnes de dfAMIBES et qu'ils soient dans le même ordre. 
spe_traits <- rownames(traits)
spe_matrice <- colnames(matrice_espèces)

spe_communes <- intersect(spe_traits, spe_matrice)                # calque des espèces communes

traits_adj <- traits[spe_communes, , drop = FALSE]
espèces_adj <- matrice_espèces[, spe_communes, drop = FALSE]

# Vérification que tout foncionne 
rownames(traits_adj) <- traits_adj[[1]]
all(colnames(espèces_adj) == rownames(traits_adj))               # TRUE ! tout bon. 

# ------- 2eme étape : Préparation de la matrice espèces de surface 
espèces_adj <- decostand(espèces_adj, method = "total")
rownames(espèces_adj) <- dfSurface[[1]]
abund <- as.matrix(espèces_adj)

# ------- 3e étape : Préparation de la matrice traits de surface 
traits_adj$`Aperture size` <- as.numeric(traits_adj$`Aperture size`)
traits_adj$`Aperture position` <- as.numeric(traits_adj$`Aperture position`)
traits_adj$`Test compression` <- as.numeric(traits_adj$`Test compression`)
traits_adj$Biovolume <- as.numeric(traits_adj$Biovolume)
traits_adj <- as.data.frame(traits_adj)
rownames(traits_adj) <- traits_adj[[1]]
traits_adj <- traits_adj[-1]

# ------- 4e étape : Calcul de la CWM des données de surface
CWM <- functcomp(traits_adj, abund, bin.num = "Mixotrophy")

# ------- 5e étape : # Préparation PLOT pour CWM de surface
result_df <- as.data.frame(CWM)
result_df$Noms_échantillons <- rownames(result_df)                               # Récupération du noms des échantillons (qui agissent comme sites)
result_df$Profondeur <- "Surface"                                                # Afin de séparer sur le graphique final par profondeur
result_df <- result_df %>%
  mutate(across(-c(Noms_échantillons, Profondeur), as.numeric))

# 2. Profondeur --------------------------------------------------------------
dfProfondeur <- df_clean[df_clean$Profondeur=="profondeur",]
matrice_espèces2 <- dfProfondeur[,6:68]

# -------- Etapes 1-3 : Uniquement besoin d'ajuster la matrice espèce profondeur, celle des traits est déjà faite
espèces_adj2 <- matrice_espèces2[, spe_communes, drop = FALSE]
all(colnames(espèces_adj2) == rownames(traits_adj))                              # Vérification quand même --> TRUE
espèces_adj2 <- decostand(espèces_adj2, method = "total")
rownames(espèces_adj2) <- dfProfondeur[[1]]
abund2 <- as.matrix(espèces_adj2)

# -------- 4e étape : Calcul de la CWM des données de profondeur 
CWM2 <- functcomp(traits_adj, abund2, bin.num = "Mixotrophy")

# -------- 5e étape : Prépatation PLOT CWM de profondeur 
result_df2 <- as.data.frame(CWM2)
result_df2$Noms_échantillons <- rownames(result_df2)                              # Récupération du noms des échantillons (qui agissent comme sites)
result_df2$Profondeur <- "Profondeur"                                             # Afin de séparer sur le graphique final par profondeur
result_df2 <- result_df2 %>%
  mutate(across(-c(Noms_échantillons, Profondeur), as.numeric))

# --------- PLOT SURFACE - PROFONDEUR TRAITS MORPHOLOGIQUES ------------------------
result_ensemble <- bind_rows(result_df, result_df2)

df_long_final <- result_ensemble %>%                                              # Standardisation afin d'avoir tous les traits à la même échelle 
  pivot_longer(cols = -c(Noms_échantillons, Profondeur), names_to = "trait", values_to = "CWM") %>%
  group_by(trait) %>%
  mutate(CWM_z = as.numeric(scale(CWM))) %>%
  ungroup()

ordre_traits <- c("Mixotrophy", "Aperture.size","Aperture.position", "Biovolume", "Test.compression")     # Ordre pour graphique 

# ggplot(df_long_final, aes(x = trait, y = CWM_z, fill = Profondeur)) +
#   geom_boxplot(position = position_dodge(width = 0.75)) +
#   geom_hline(yintercept = 0, linetype = "dashed") +
#   coord_flip() +
#   theme_bw() +
#   labs(x = NULL, y = "CWM", fill = "Profondeur") +
#   scale_x_discrete(limits = rev(ordre_traits)) +
#   scale_fill_manual(values = c("Surface" = "burlywood2", "Profondeur" = "royalblue2"))

# --------- TEST DE WILCOXSON POUR DIFF. SURFACE - PROFONDEUR 
CWM <- CWM[-1,]
wilcox.test(CWM2$Mixotrophy,CWM$Mixotrophy)                          # * 0.03
wilcox.test(CWM2$Aperture.size,CWM$Aperture.size)                    # pas sig. 
wilcox.test(CWM2$Aperture.position,CWM$Aperture.position)            # * 0.02
wilcox.test(CWM2$Biovolume,CWM$Biovolume)                            # pas sig. 
wilcox.test(CWM2$Test.compression,CWM$Test.compression)              # * 0.006

# Ajout sur le graphique 
ggplot(df_long_final, aes(x = trait, y = CWM_z, fill = Profondeur)) +
  geom_boxplot(position = position_dodge(width = 0.75)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  annotate("text", x = c("Mixotrophy", "Aperture.position", "Test.compression"), y = -5, label = "*", size = 12) +
  coord_flip(ylim=c(-5,3)) + 
  theme_bw() +
  labs(x = NULL, y = "CWM", fill = "Profondeur") +
  scale_x_discrete(limits = rev(ordre_traits)) +
  scale_fill_manual(name = "Profondeur \nd'échantillonnage",
                    values = c("Surface" = "#F9D576", "Profondeur" = "#C6DBED"),
                    breaks = c("Surface", "Profondeur"))

# =============================================================================
# H2 b) ----------------------------------------------------------------------
result_ensemble <- result_ensemble[order(rownames(result_ensemble)), ]           # mettre dans l'ordre des échantillons pour pouvoir y ajouter les couverts correspondants
result_ensemble$Couvert_végétal <- df_clean$Couvert_actuel

# ------------- TEST DE WILCOXSON PAR COUVERT 
# A la main : 
# dfSarra <- result_ensemble[result_ensemble$Couvert_végétal=="Sarracenia purpurea",]
# dfCarex <- result_ensemble[result_ensemble$Couvert_végétal=="Carex limosa",]
# dfPinus <- result_ensemble[result_ensemble$Couvert_végétal=="Pinus uncinata",]
# dfSpha <- result_ensemble[result_ensemble$Couvert_végétal=="Sphagnum sp.",]
# 
# wilcox.test(Mixotrophy ~ Profondeur, data=dfSarra)   
# wilcox.test(Mixotrophy ~ Profondeur, data=dfCarex) 
# wilcox.test(Mixotrophy ~ Profondeur, data=dfPinus)  
# wilcox.test(Mixotrophy ~ Profondeur, data=dfSpha)   

# boucle : 
resultats_wilcox <- result_ensemble %>%
  group_by(Couvert_végétal) %>%
  summarise(
    p_value = tryCatch(
      wilcox.test(Mixotrophy ~ Profondeur)$p.value,
      error = function(e) NA
    )
  )

resultats_wilcox                        # Pinus et Sarracenia sont sig. différents

# -------------- GRAPHIQUE 
ordre_couverts <- c("Carex limosa", "Pinus uncinata", "Sarracenia purpurea","Sphagnum sp.", "Vaccinium sp.")   
# result_ensemble$Couvert_végétal <- factor(result_ensemble$Couvert_végétal,levels = ordre_couverts)

ggplot(result_ensemble, aes(x = Mixotrophy, y = Couvert_végétal, fill = Profondeur)) +
  geom_boxplot() +
  theme_minimal() +
  labs(x = "CWM Mixotrophie", y = NULL, fill = "Profondeur") +
  scale_fill_manual(name = "Profondeur \nd'échantillonnage",
                    values = c("Surface" = "#F9D576", "Profondeur" = "#C6DBED"),
                    breaks = c("Surface", "Profondeur")) +
  scale_y_discrete(limits = rev(ordre_couverts)) +
  annotate("text", x = -0.2, y = c("Sarracenia purpurea", "Pinus uncinata"), label = "*", size = 12, col ="black") +
  xlim(-0.25,1) +
  theme_bw()


 