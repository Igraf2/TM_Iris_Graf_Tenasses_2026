library(readxl)
library(tidyverse)
library(vegan)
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
# install.packages("gt")
library(gt)
library(betapart)
# install.packages("ggtext")
library(ggtext)

setwd("~/Unil/MASTER/TM/Analyses pédologiques/Résultats")

df <- read_excel("Vivantes_Ecoffey.xlsx")
df[is.na(df)] <- 0
df_clean <- df[, colSums(df != 0, na.rm = TRUE) > 0]  

# Nouveaux noms ------------------------------------------------------------
old_names <- colnames(df_clean)[4:55]

short_names <- sapply(old_names, function(x){
  mots <- strsplit(x, " ")[[1]]
  if(length(mots)>=2){
    paste0(substr(mots[1],1,3), "_", substr(mots[2],1,3))
  } else {
    substr(x,1,6)
  }
})

short_names <- make.unique(short_names)
colnames(df_clean)[4:55] <- short_names

# Nombre d'amibes mortes ----------------------------------------------------
mortes <- df_clean %>%
  arrange(Nom_échantillon, Etat) %>%
  group_by(Nom_échantillon) %>%
  summarise(Couvert_actuel = first(Couvert_actuel),
            across(where(is.numeric), ~ .[Etat == "tout"] - .[Etat == "vivantes"]),
            .groups = "drop") %>%
  mutate(Etat = "mortes")

df_complet <- bind_rows(df_clean, mortes)

# Séparation par type de couverts végétaux ------------------------------------
for (couvert in unique(df_complet$Couvert_actuel)) {
  nom_df <- paste0("df_", gsub("[^a-zA-Z0-9_]", "_", couvert))
  assign(nom_df, df_complet %>% filter(Couvert_actuel == couvert))
}

# -----------------------------------------------------------------------------
### 1. Carex limosa -----------------------------------------------------------

df_Carex_limosa <- df_Carex_limosa %>%                                             # enlever les colonnes totales (tout) => on veut uniquement garder vivantes et mortes.
  filter(Etat != "tout") %>%
  group_by(Couvert_actuel, Etat) %>%
  summarise(across(where(is.numeric), ~ sum(., na.rm = TRUE)), .groups = "drop")

total_global <- sum(df_Carex_limosa$TOTAL)                                         # calcul du total pour abondance relative ensuite

Carex_ab_rel <- df_Carex_limosa %>%
  mutate(across(where(is.numeric), ~ . / total_global))

# plot
dat_plot_Carex <- Carex_ab_rel %>%
  pivot_longer(
    cols = -c(Couvert_actuel, Etat, TOTAL),
    names_to = "species",
    values_to = "rel_abundance"
  ) %>%
  group_by(species) %>%
  filter(any(rel_abundance > 0.01)) %>%                                            # garde que les espèces qui ont une abondance relative > 1%
  ungroup() %>%
  mutate(
    rel_plot = ifelse(Etat == "mortes", -rel_abundance, rel_abundance)             # mortes en négatif => on a les vivantes d'un côté en "positif" et les mortes de l'autre
  ) %>%
  group_by(species) %>%
  mutate(total_abs = sum(abs(rel_plot), na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(species = reorder(species, total_abs))                                    # ordre : selon somme des valeurs absolues 

p1 <- ggplot(dat_plot_Carex, aes(x = rel_plot, y = species, fill = Etat)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0) +
  geom_text(aes(label = sprintf("%.1f", abs(rel_plot) * 100),                      # affichage qu'à 1 décimale
                hjust = ifelse(rel_plot < 0, 1.1, -0.1)),
            size = 3) +
  # scale_x_continuous(labels = abs, limits = c(-0.3, 0.02)) +
  scale_x_continuous(labels = function(x) abs(x) * 100,
                     limits = c(-0.3, 0.02)) +
  scale_fill_manual(values = c(vivantes = "#4EB265", mortes = "grey60")) +
  labs(x = "Abondance relative (%) <br>**Carex limosa**", y = "Espèces", fill = "Etat") +
  theme_bw()+
  theme(axis.title.x = element_markdown())
p1

# ----------------------------------------------------------------------------
### 2. Pinus uncinata --------------------------------------------------------
df_Pinus_uncinata <- df_Pinus_uncinata %>%
  filter(Etat != "tout") %>%
  group_by(Couvert_actuel, Etat) %>%
  summarise(across(where(is.numeric), ~ sum(., na.rm = TRUE)), .groups = "drop")

total_global <- sum(df_Pinus_uncinata$TOTAL)

Pinus_ab_rel <- df_Pinus_uncinata %>%
  mutate(across(where(is.numeric), ~ . / total_global))

# plot
dat_plot_Pinus <- Pinus_ab_rel %>%
  pivot_longer(
    cols = -c(Couvert_actuel, Etat, TOTAL),
    names_to = "species",
    values_to = "rel_abundance"
  ) %>%
  group_by(species) %>%
  filter(any(rel_abundance > 0.01)) %>%
  ungroup() %>%
  mutate(
    rel_plot = ifelse(Etat == "mortes", -rel_abundance, rel_abundance)
  ) %>%
  group_by(species) %>%
  mutate(total_abs = sum(abs(rel_plot), na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(species = reorder(species, total_abs))

p2 <- ggplot(dat_plot_Pinus, aes(x = rel_plot, y = species, fill = Etat)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0) +
  geom_text(aes(label = sprintf("%.1f", abs(rel_plot) * 100),
                hjust = ifelse(rel_plot < 0, 1.1, -0.1)),
            size = 3) +
  scale_x_continuous(labels = function(x) abs(x) * 100, limits = c(-0.15,0.1)) +
  scale_fill_manual(values = c(vivantes = "#4EB265", mortes = "grey60")) +
  labs(x = "Abondance relative (%) <br>**Pinus uncinata**", y = "Espèces", fill = "Etat") +
  theme_bw()+
  theme(axis.title.x = element_markdown())
p2

# -----------------------------------------------------------------------------
### 3. Sarracenia purpurea -----------------------------------------------------
df_Sarracenia_purpurea <- df_Sarracenia_purpurea %>%
  filter(Etat != "tout") %>%
  group_by(Couvert_actuel, Etat) %>%
  summarise(across(where(is.numeric), ~ sum(., na.rm = TRUE)), .groups = "drop")

total_global <- sum(df_Sarracenia_purpurea$TOTAL)

Sarra_ab_rel <- df_Sarracenia_purpurea %>%
  mutate(across(where(is.numeric), ~ . / total_global))

# plot
dat_plot_Sarra <- Sarra_ab_rel %>%
  pivot_longer(
    cols = -c(Couvert_actuel, Etat, TOTAL),
    names_to = "species",
    values_to = "rel_abundance"
  ) %>%
  group_by(species) %>%
  filter(any(rel_abundance > 0.01)) %>%
  ungroup() %>%
  mutate(
    rel_plot = ifelse(Etat == "mortes", -rel_abundance, rel_abundance)
  ) %>%
  group_by(species) %>%
  mutate(total_abs = sum(abs(rel_plot), na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(species = reorder(species, total_abs))

p3 <- ggplot(dat_plot_Sarra, aes(x = rel_plot, y = species, fill = Etat)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0) +
  geom_text(aes(label = sprintf("%.1f", abs(rel_plot) * 100),
                hjust = ifelse(rel_plot < 0, 1.1, -0.1)),
            size = 3) +
  scale_x_continuous(labels = function(x) abs(x) * 100, limits = c(-0.12,0.04)) +
  scale_fill_manual(values = c(vivantes = "#4EB265", mortes = "grey60")) +
  labs(x = "Abondance relative (%) <br>**Sarracenia Purpurea**", y = "Espèces", fill = "Etat") +
  theme_bw()+
  theme(axis.title.x = element_markdown())
p3

# ----------------------------------------------------------------------------
### 4. Sphagnum sp. ----------------------------------------------------------
df_Sphagnum_sp_ <- df_Sphagnum_sp_ %>%
  filter(Etat != "tout") %>%
  group_by(Couvert_actuel, Etat) %>%
  summarise(across(where(is.numeric), ~ sum(., na.rm = TRUE)), .groups = "drop")

total_global <- sum(df_Sphagnum_sp_$TOTAL)

Spha_ab_rel <- df_Sphagnum_sp_ %>%
  mutate(across(where(is.numeric), ~ . / total_global))

# plot
dat_plot_Spha <- Spha_ab_rel %>%
  pivot_longer(
    cols = -c(Couvert_actuel, Etat, TOTAL),
    names_to = "species",
    values_to = "rel_abundance"
  ) %>%
  group_by(species) %>%
  filter(any(rel_abundance > 0.01)) %>%
  ungroup() %>%
  mutate(
    rel_plot = ifelse(Etat == "mortes", -rel_abundance, rel_abundance)
  ) %>%
  group_by(species) %>%
  mutate(total_abs = sum(abs(rel_plot), na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(species = reorder(species, total_abs))

p4 <- ggplot(dat_plot_Spha, aes(x = rel_plot, y = species, fill = Etat)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0) +
  geom_text(aes(label = sprintf("%.1f", abs(rel_plot) * 100),
                hjust = ifelse(rel_plot < 0, 1.1, -0.1)),
            size = 3) +
  scale_x_continuous(labels = function(x) abs(x) * 100, limits = c(-0.15,0.35)) +
  scale_fill_manual(values = c(vivantes = "#4EB265", mortes = "grey60")) +
  labs(x = "Abondance relative (%) <br>**Sphagnum sp.**", y = "Espèces", fill = "Etat") +
  theme_bw()+
  theme(axis.title.x = element_markdown())
p4

# -----------------------------------------------------------------------------
### 5. Vaccinium sp. ----------------------------------------------------------
df_Vaccinium_sp_ <- df_Vaccinium_sp_ %>%
  filter(Etat != "tout") %>%
  group_by(Couvert_actuel, Etat) %>%
  summarise(across(where(is.numeric), ~ sum(., na.rm = TRUE)), .groups = "drop")

total_global <- sum(df_Vaccinium_sp_$TOTAL)

Vacc_ab_rel <- df_Vaccinium_sp_ %>%
  mutate(across(where(is.numeric), ~ . / total_global))

# plot
dat_plot_Vacc <- Vacc_ab_rel %>%
  pivot_longer(
    cols = -c(Couvert_actuel, Etat, TOTAL),
    names_to = "species",
    values_to = "rel_abundance"
  ) %>%
  group_by(species) %>%
  filter(any(rel_abundance > 0.01)) %>%
  ungroup() %>%
  mutate(
    rel_plot = ifelse(Etat == "mortes", -rel_abundance, rel_abundance)
  ) %>%
  group_by(species) %>%
  mutate(total_abs = sum(abs(rel_plot), na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(species = reorder(species, total_abs))

p5 <- ggplot(dat_plot_Vacc, aes(x = rel_plot, y = species, fill = Etat)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0) +
  geom_text(aes(label = sprintf("%.1f", abs(rel_plot) * 100),
                hjust = ifelse(rel_plot < 0, 1.1, -0.1)),
            size = 3) +
  scale_x_continuous(labels = function(x) abs(x) * 100, limits = c(-0.12,0.22)) +
  scale_fill_manual(values = c(vivantes = "#4EB265", mortes = "grey60")) +
  labs(x = "Abondance relative (%) <br>**Vaccinium sp.**", y = "Espèces", fill = "Etat") +
  theme_bw()+
  theme(axis.title.x = element_markdown())
p5

# =============================================================================
####  PLot simple nombre de vivantes (% relatif)
df_viv <- read_excel("VIV_T.xlsx")

# df_viv %>%
#   group_by(Couvert_actuel) %>%
#   summarise(moyenne = mean(Pourcentage_relatif_amibes_vivantes))

ggplot(data=df_viv, aes(x=Couvert_actuel, y=Pourcentage_relatif_amibes_vivantes))+geom_boxplot()+
  labs(x="Couvert végétal actuel", y="% relatif d'amibes à thèque vivantes")

df_viv$Couvert_actuel <- factor(                                                        # permet de changer l'ordre, afin d'avoir selon le nombre décroissant d'amibes vivantes 
  df_viv$Couvert_actuel,
  levels = c("Sphagnum sp.", "Vaccinium sp.", "Pinus uncinata","Sarracenia purpurea","Carex limosa"))

couleurs_axe <- ifelse(levels(df_viv$Couvert_actuel) == "Sarracenia purpurea", "red", "black")

p6 <- ggplot(data=df_viv, aes(x=Couvert_actuel, y=Pourcentage_relatif_amibes_vivantes))+
  geom_point(aes(color = Couvert_actuel == "Sarracenia purpurea"), alpha = 0.4) +
  stat_summary(fun = mean, geom = "line", aes(group = 1), color = "black") +
  stat_summary(fun = mean, geom = "point", aes(color = Couvert_actuel == "Sarracenia purpurea"), size = 2) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red"), guide = "none") +
  labs(x="Couvert végétal actuel", y="% relatif d'amibes à thèque vivantes") +
  theme_minimal() + # Optionnel : style plus épuré
  theme(axis.text.x = element_text(color = couleurs_axe)) +
  scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 10))

p6  

# ============================================================================
# mise ensemble de tous les graphes ------------------------------------------
# install.packages("patchwork")
library(patchwork)

p1 + p2 + p3 + p4 + p5 +                         # format export : portrait A4, 11x11.69
  plot_layout(ncol = 2, guides = "collect")


# ============================================================================
# BETAPARTITION : TURNOVER + NESTEDNESS
df_vm <- df_complet %>%
  filter(Etat %in% c("vivantes", "mortes")) %>%
  mutate(ID = paste(Nom_échantillon, Etat, sep = "_"))

couverts <- sort(unique(df_vm$Couvert_actuel))                                    # sort simplement les couverts pour faciliter la suite


# VIVANTES vs MORTES, ÉCHANTILLON PAR ÉCHANTILLON
# -----------------------------------------------------------------------------
# calcul DE la dissimilarité de Bray-Curtis pour chaque couvert (et ses deux
# composantes = turnover + nest) entre l'assemblage vivant et l'assemblage mort

resultats_beta <- list()                                                          # création d'une liste vide pour stocker les résultats par couvert

for (cv in couverts) {                                                            # boucle par couvert
  
  sub <- df_vm %>% filter(Couvert_actuel == cv)                                   # par run de la boucle, préservation d'uniquement les données relatives au couvert "actif"
  mat <- as.data.frame(sub[, short_names])                                        # matrice abondance (que espèces), ligne rownames = ID, colonne = espèces
  rownames(mat) <- sub$ID
  bp <- beta.pair.abund(mat, index.family = "bray")                               # comparaison de toutes les lignes deux à deux, mêmes de deux échantillons différents 
  m_bal <- as.matrix(bp$beta.bray.bal)                                            # composante turnover (balanced variation)
  m_gra <- as.matrix(bp$beta.bray.gra)                                            # composante nestedness (gradient d'abondance, composition semblable)
  m_tot <- as.matrix(bp$beta.bray)                                                # dissimilarité totale = turnover + nestedness (Baslega, 2013 ; tidyecology.com)
  ech <- unique(sub$Nom_échantillon)                                              # ce que je veux vraiment = comparaison uniquement par échantillon, mortes vs vivantes
  res <- data.frame(                                                              # création d'un tableau avec colonnes vides (NAs), à remplir par les résultats
    Couvert           = cv,
    Echantillon       = ech,
    BC_total          = NA_real_,
    BC_bal_turnover   = NA_real_,
    BC_gra_nestedness = NA_real_
  )
  for (i in seq_along(ech)) {                                                     # calcul que par paire d'échantillon
    v <- paste0(ech[i], "_vivantes")
    m <- paste0(ech[i], "_mortes")
    res$BC_total[i]          <- m_tot[v, m]
    res$BC_bal_turnover[i]   <- m_bal[v, m]
    res$BC_gra_nestedness[i] <- m_gra[v, m]
  }
  resultats_beta[[cv]] <- res                                                     # résutlat du couvert "actif" est rangé dans la grande liste de base
}

resultats_beta <- bind_rows(resultats_beta) %>%                                   # permet de mettre tous les résultats issus des 5 runs ensemble
  mutate(prop_turnover   = BC_bal_turnover   / BC_total,                          # colonne qui renseigne sur le turnover => si 0.2, alors 20% de la diff. observée entre les vivantes et mortes vient du turnover de la communauté
         prop_nestedness = BC_gra_nestedness / BC_total)                          # idem pour nest


# stopifnot(all(abs(resultats_beta$BC_bal_turnover + resultats_beta$BC_gra_nestedness -   # vérification que diss. total = turnover + nest
                    # resultats_beta$BC_total) < 1e-8, na.rm = TRUE))
# print(resultats_beta)

resume <- resultats_beta %>%                                                      # résumé par couvert (moyennes)
  group_by(Couvert) %>%
  summarise(n = n(),
            across(c(BC_total, BC_bal_turnover, BC_gra_nestedness),
                   list(moy = ~ mean(.x, na.rm = TRUE),                            
                        sd  = ~ sd(.x,   na.rm = TRUE))),
            .groups = "drop")
print(resume, width=Inf)                                                          # Carex : totale = 0.94 / turnover = 0.05 / nest = 0.89
                                                                                  # Sarracenia : totale = 0.76 / turnover = 0.07 / nest = 0.69
                                                                                  # Pinus : totale = 0.38 / turnover = 0.17 / nest = 0.22
                                                                                  # Sphagnum : totale = 0.44 / turnover = 0.24 / nest = 0.2
                                                                                  # Vaccinium : totale = 0.43 / turnover = 0.35 / nest = 0.08

# Diff. entre les couverts ?
# kruskal.test(BC_total          ~ Couvert, data = resultats_beta)
# kruskal.test(BC_bal_turnover   ~ Couvert, data = resultats_beta)
# kruskal.test(BC_gra_nestedness ~ Couvert, data = resultats_beta)

# Diff. entre influence de turnover ou de nest par couvert ? -------------------
# x-y : turnover - nest => V donné = nombre d'échantillons où turnover > nest
for (cv in couverts) {                                                            # Wilcox test pose une condition => en-dessous de 6 échantillons, aucune p-value ne peut être < 0.06 donc sig. 
  d <- resultats_beta %>% filter(Couvert == cv)
  if (nrow(d) >= 6) {
    cat("\n", cv, "\n")
    print(wilcox.test(d$BC_bal_turnover, d$BC_gra_nestedness, paired = TRUE))
  } else {
    cat("\n", cv, ": n =", nrow(d), "(trop faible pour un test fiable)\n")        # pas de calcul de p-value pour les groupes donc n < 6 => Carex limosa et Vaccinium sp. 
  }
}

# Pinus : p-value non sig. donc pas de différence sig. entre turnover et nest
# Sarracenia : V = 0 => donc loin de la valeur attendue si il n'y avait pas si nest et turnover étaient similaires => p-value = 0.001953 => sig. différent et comme c'est turnover - nest, alors nest toujours plus grand. 
# Sphagnum : p-value non sig. donc pas de différence sig. entre turnover et nest



# VISU --------------------------------------------------------------------
# barplot
A_long <- resultats_beta %>%
  pivot_longer(c(BC_bal_turnover, BC_gra_nestedness),
               names_to = "composante", values_to = "valeur") %>%
  mutate(composante = factor(composante,
                             levels = c("BC_gra_nestedness", "BC_bal_turnover"),
                             labels = c("Nestedness",
                                        "Turnover")))

ggplot(A_long, aes(x = Echantillon, y = valeur, fill = composante)) +
  geom_col() +
  facet_wrap(~ Couvert, scales = "free_x") +
  scale_fill_manual(values = c("#DDCC77", "#4477AA")) +
  labs(x = NULL, y = "Dissimilarité de Bray-Curtis : vivantes vs. mortes", fill = NULL,
       title = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        legend.position = "bottom")


# print(pA1)
# ggsave("A1_barres_par_echantillon.png", pA1, width = 11, height = 7, dpi = 300)

# boxplot par composante
# A_long2 <- resultats_beta %>%
#   pivot_longer(c(BC_total, BC_bal_turnover, BC_gra_nestedness),
#                names_to = "composante", values_to = "valeur") %>%
#   mutate(composante = factor(composante,
#                              levels = c("BC_total", "BC_bal_turnover", "BC_gra_nestedness"),
#                              labels = c("Total", "Turnover", "Nestedness")))
# 
# pA2 <- ggplot(A_long2, aes(x = Couvert, y = valeur, fill = Couvert)) +
#   geom_boxplot(outlier.shape = NA, alpha = 0.7) +
#   geom_jitter(width = 0.15, size = 1.5) +
#   facet_wrap(~ composante) +
#   labs(x = NULL, y = "Bray-Curtis (vivantes vs mortes)") +
#   theme_bw() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1),
#         legend.position = "none")
# print(pA2)
# ggsave("A2_boxplots_par_couvert.png", pA2, width = 11, height = 5, dpi = 300)