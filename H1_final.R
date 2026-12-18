library(readxl)
library(tidyverse)
# install.packages("F2Adonis2")
library(F2Adonis2)
library(vegan)
library(Hmisc)
library(agricolae)
library(FSA)
library(ggplot2)
library(permute)
library(ggforce) 
library(ggpubr)
library(rstatix)
library(MASS)
library(lmtest)
library(car)
library(corrplot)
library(patchwork)
library(dplyr)

setwd("~/Unil/MASTER/TM/Analyses pédologiques/Résultats")

# =======================================
df <- read_excel("Transitions.xlsx")
chisq.test(df$Etat_A, df$Etat_B)                                 # p-value : < 2.2e-16 donc les transitions sont différentes de l'aléatoire, il y a un effet de dépendance 

# ==============================================================================
# Chargement des données -------------------------------------------------------

df0 <- read_excel("NMDS_TOUTOUT_T.xlsx")
df2 <- df0[-1,]
df2[is.na(df2)] <- 0
df_clean <- df2[, colSums(df2 != 0, na.rm = TRUE) > 0]   
df_clean[,6:68] <- decostand(df_clean[,6:68], method="hellinger") 

old_names <- colnames(df_clean)[6:68]
short_names <- sapply(old_names, function(x){
  mots <- strsplit(x, " ")[[1]]
  if(length(mots)>=2){
    paste0(substr(mots[1],1,3), "_", substr(mots[2],1,3))
  } else {
    substr(x,1,6)
  }
})
short_names <- make.unique(short_names)
colnames(df_clean)[6:68] <- short_names

df <- read_excel("Données_Ecoffey_Tout.xlsx")  
df <- df[-1,]
# str(df)
df$pH <- as.numeric(df$pH)
df$HR <- as.numeric(df$HR)
df$PAF <- as.numeric(df$PAF)
df$C_pourc <- as.numeric(df$C_pourc)
df$N_pourc <- as.numeric(df$N_pourc)
df$C_N <- as.numeric(df$C_N)
df$Couvert_reel <- as.factor(df$Couvert_reel)

# ============================================================================
# Différence Profondeur - surface DONNEES ENVIRONNEMENTALES
# 1. Diff simple
g1 <- ggplot(data=df, aes(x=Profondeur, y=pH))+geom_boxplot()
g2 <- ggplot(data=df, aes(x=Profondeur, y=HR))+geom_boxplot()
g3 <- ggplot(data=df, aes(x=Profondeur, y=PAF))+geom_boxplot()
g4 <- ggplot(data=df, aes(x=Profondeur, y=C_pourc))+geom_boxplot()
g5 <- ggplot(data=df, aes(x=Profondeur, y=N_pourc))+geom_boxplot()
g6 <- ggplot(data=df, aes(x=Profondeur, y=C_N))+geom_boxplot()
g1 + g2 + g3 + g4 + g5 + g6

dfSurface_w <- df[df$Profondeur=="surface",]
dfProfondeur_w <-df[df$Profondeur=="profondeur",]

# pH 
col=c('#C6DBED','#F9D576')
ggplot(data=df,aes(x=Couvert_reel,y=pH,fill=Profondeur))+geom_boxplot()+scale_fill_manual(values =col)+labs(x="Couvert végétal",y="pH") +theme_bw() 


# 1. pH
wilcox.test(dfProfondeur_w$pH,dfSurface_w$pH,paired=TRUE)                        # 0.003272 

# 2. HR
wilcox.test(dfProfondeur_w$HR,dfSurface_w$HR,paired=TRUE)                        # 0.02741 < 0.05 => paired = TRUE indique que pour chaque échantillon de surface, il existe un échantillon de profondeur correspondant. 

# 3. PAF
wilcox.test(dfProfondeur_w$PAF,dfSurface_w$PAF,paired=TRUE)                      # 0.9311 => non sig. 

# 4. C tot %
wilcox.test(dfProfondeur_w$C_pourc,dfSurface_w$C_pourc,paired=TRUE)              # 0.6239 > 0.05  

# 5. N tot %
wilcox.test(dfProfondeur_w$N_pourc,dfSurface_w$N_pourc,paired=TRUE)              # 0.2053 > 0.05

# 6. C:N
wilcox.test(dfProfondeur_w$C_N,dfSurface_w$C_N,paired=TRUE)                      # 0.05338 > 0.05... mais pas si loin d'être sig.  

# 2. Diff de variance surface-profondeur
leveneTest(df$pH ~ df$Profondeur)                                                # non sig. 
leveneTest(df$HR ~ df$Profondeur)                                                # non sig.
leveneTest(df$PAF ~ df$Profondeur)                                               # non sig. 
leveneTest(df$C_pourc ~ df$Profondeur)                                           # sig. 
leveneTest(df$N_pourc ~ df$Profondeur)                                           # non sig. 
leveneTest(df$C_N ~ df$Profondeur)                                               # sig.  

# ==============================================================================

matrice_spe <- df_clean[,6:(ncol(df_clean)-1)]
dist_bray <- vegdist(matrice_spe, method="bray")

# Permanova ----------------------------------------

# Test de la colinéarité et corrélation des variables -------------
# (1) Corrélation (liens entre les paires de variables)
vars <- df[, c("pH","C_pourc","N_pourc","HR","PAF","C_N")]

cor_matrix <- cor(vars, use = "complete.obs", method = "pearson")                 # Que ce soit avec Peason ou Spearman, C_pourc, N_pourc et C_N sont très corrélés
cor_matrix <- cor(vars, use = "complete.obs", method = "spearman")
print(round(cor_matrix, 2))

# (2) colinéarité
# (capacité d'une combinaison des variables dans la prédiction d'une autre)
mod_test <- lm(pH ~ C_pourc + N_pourc + HR + PAF + C_N, data = df)                # ici pH sert de "y" au pif
vif(mod_test)                                                                     # Idem, C_pouc, N_pourc et C_N problématiques

# ----- Test de si j'ai meilleur temps de garder C_pourc et N_pourc ou C_N => C_N meilleur
mod_test <- lm(pH ~ C_pourc + N_pourc + HR + PAF, data = df)
vif(mod_test)
mod_test <- lm(pH ~ C_N + HR + PAF, data = df)
vif(mod_test)

# Autre précision pour la PERMANOVA -----
# by "terms" stipule qu'on assume que les premières variables ont plus d'importance que celles qui suivent
# dans l'explication de la composition et la réparition des communautés (décomposition séquentielle de la variance)
# by "margin" test l'effet propre de chaque variable si on retire l'effet de toutes les autres
# Comme je ne connais pas l'ordre d'importance, je pense qu'il est mieux d'utiliser by = "margin".


adonis2(dist_bray ~ pH + HR + PAF + C_N, data=df,method = "bray", permutations = 999, by="margin")


# --------------- Dernier détail :
# Comme Couvert_reel ressort largement, c'est important de vérifier quelques postulats (homogénéité de la dispersion multivariée)
disp <- betadisper(dist_bray, df$Couvert_reel)
anova(disp)
permutest(disp)                                  # l'homogénéité des dispersions n'est pas comparable entre les différents couverts
                                                 # F2Adonis2 requis 

set.seed(123)
meta_amb <- data.frame(Couvert = droplevels(factor(df$Couvert_reel)))

F2_adonis2(dist_bray ~ Couvert, data = meta_amb,                           
           permutations = 999,
           bootstrap = TRUE, bias.adjust = TRUE,
           plot.dist = FALSE)
# p2 semble ressortir légèrement plus sig. donc mieux de garder uniquement C_N !
# CONCLUSION PERMANOVA : Couvert végétal (***) > C/N (**) > HR (*), pH et pAF non sig.



# ==================================================================================
# Beta diversité DONNEES ESPECES ------------------------------------
# package vegan betadisper() / permutest() / adonis2() 
# betadisper() et permutest() => dispersion
# adonis2() => position

# 1. Profondeur vs surface, tout confondu ------------------------------------------
groupe <- factor(df_clean$Profondeur) 
# length(groupe) == attr(dist_bray, "Size")
disp <- betadisper(dist_bray, groupe, type = "centroid")
disp$group.distances                                              # Profondeur : 0.45 / surface : 0.48 => surface légèrement plus dispersé, plus hétérogène que la profondeur. 
permutest(disp, permutations = 999)                               # le beta-diversité de profondeur n'est pas sig. différent de celui de surface. 

adonis2(dist_bray ~ groupe, permutations = 999, by ="margin")     # la composition moyenne des espèces de surface diffère de celles de profondeur. 
                                                                  # Cependant, R2 = 0.1343 indique que la profondeur n'explique que peu de la variance de la composition...
adonis2(dist_bray ~ Profondeur + Couvert_actuel, data = df_clean, permutations = 999, by = "margin")        # Prof et couvert sig. *** => influence de la profondeur baisse à 8% de variance expliquée en présence de la végétation (25%)
adonis2(dist_bray ~ Profondeur * Couvert_actuel, data = df_clean, permutations = 999, by = "terms")         # Interaction sig. *** => le couvert ne structure pas les communautés de la même manière en fonction des profondeurs. 

adonis2(dist_bray ~ Profondeur * Couvert_actuel, data = df_clean, permutations = 999, by = "margin")        # juste l'interaction : sig. 

# Vérification postulats 
groupe2 <- df_clean$Couvert_actuel
disp2 <- betadisper(dist_bray, groupe2, type = "centroid")    
permutest(disp2, permutations = 999)                              # dispersion hétérogène => influence de la végétation à prendre avec précaution (bien que visible de manière claire sur les représentations graphiques)

# Il y a une interaction, mais dans quel sens ?
rownames(df_clean) <- df_clean$Nom_échantillon
dfSurface_spe <- df_clean[df_clean$Profondeur=="surface",]
dfProfondeur_spe <- df_clean[df_clean$Profondeur=="profondeur",]

mat_surface <- dfSurface_spe[,6:(ncol(dfSurface_spe)-1)]
mat_profondeur <- dfProfondeur_spe[,6:(ncol(dfProfondeur_spe)-1)]

couvert_surface <- factor(dfSurface_spe$Couvert_actuel)
couvert_profondeur <- factor(dfProfondeur_spe$Couvert_actuel)

dist_surface <- vegdist(mat_surface, method = "bray")
dist_profondeur <- vegdist(mat_profondeur, method = "bray")


# adonis2(dist_surface ~ couvert_surface, permutations = 999)         # R2 = 0.51
# adonis2(dist_profondeur ~ couvert_profondeur, permutations = 999)   # R2 = 0.34
                                                                      # R2 (surface) > R2 (profondeur), ce qui signifie que le couvert végétal structure davantage les communautés en surface. 
                                                                      # De manière générale, la composition des communautés diffèrent selon le couvert, en profondeur et en surface. 
                    
# Package F2Adonis2 => prend en compte l'hétérogénéité des dispersions et les unbalanced design 
set.seed(123)

meta_surface    <- data.frame(Couvert = droplevels(factor(dfSurface_spe$Couvert_actuel)))
meta_profondeur <- data.frame(Couvert = droplevels(factor(dfProfondeur_spe$Couvert_actuel)))

F2_adonis2(dist_surface ~ Couvert, data = meta_surface,                           # F2 = 7.6 ; Pr(>F2.ba) = 0.001 ; R2 = 3.5484/6.95 = 0.51
                          permutations = 999,
                          bootstrap = TRUE, bias.adjust = TRUE,
                          plot.dist = FALSE)

F2_adonis2(dist_profondeur ~ Couvert, data = meta_profondeur,                     # F2 = 4.4 ; Pr(>F2.ba) = 0.003 ; R2 = 1.9863/5.9041 = 0.34
                             permutations = 999,
                             bootstrap = TRUE, bias.adjust = TRUE,
                             plot.dist = FALSE)

# 2. Couverts par profondeur -------------------------------------------------------
# Le niveau d'hétérogénéité (dispersion) intra-couvert différe-t-il en fonction de la profondeur ?

disp_surface <- betadisper(dist_surface, couvert_surface, type = "centroid")
disp_profondeur <- betadisper(dist_profondeur, couvert_profondeur, type = "centroid")
# 
# # Distance moyenne au centroïde du couvert, par profondeur TEST
# mean(disp_surface$distances)
# mean(disp_profondeur$distances)
# wilcox.test(disp_surface$distances, disp_profondeur$distances)                    # Bien que par couvert, la surface abrite des communautés légèrement plus homogènes (+ distinctes par couvert),
#                                                                                   # ce résultat reste non significatif. 

# 3. Par couvert au sein d'une même profondeur ---------------------------------
# POSTULATS DE LA 1ERE PARTIE 
# Bêta-diversité différente selon les couverts EN SURFACE ? 
# /!\ On parle ici de dispersion et non de différence dans la composition. 
# Adonis2() test la différence de composition alors que permutest() et betadisper() testent la dispersion interne
permutest(disp_surface, permutations = 9999)                                       # non sig. (ou à la limite)
# TukeyHSD(disp_surface)                                                           # On teste la taille des ellipses en soi... par ex, Vaccinium et carex très similaires en terme de dispersion... à voir si ça me sert. 
# boxplot(disp_surface)

# Bêta-diversité différente selon les couverts EN PROFONDEUR ?
permutest(disp_profondeur, permutations = 9999)                                    # sig. 


# ==============================================================================
# Représentations graphiques ---------------------------------------------------
# A. NMDS Amibes à thèque
# a) Surface

df_spe <- dfSurface_spe[, colSums(dfSurface_spe != 0, na.rm = TRUE) > 0]  

mat_nmds <- df_spe %>% 
  dplyr::select(-Couvert_actuel,-Transitions, -Profondeur,-Placettes, -TOTAL) %>%                               # important d'enlever la colonne des totaux 
  column_to_rownames(var = "Nom_échantillon")
mat_env_nmds <- df_spe %>% 
  dplyr::select(Nom_échantillon, Couvert_actuel,Transitions,Profondeur,Placettes)

set.seed(123)
nmds <- metaMDS(mat_nmds, k=2, distance="bray")

nmds_stress <- nmds$stress
#nmds_stress

sites_scores_df <- vegan::scores(nmds, display = "sites") %>%
  as.data.frame() %>%
  mutate(veget = mat_env_nmds$Couvert_actuel,
         sample = mat_env_nmds$Nom_échantillon,
         transi = mat_env_nmds$Transitions)                            # rajouter qqch ici pour extraire transi (symboles sur graphique par ex)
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


ggplot(sites_scores_df, aes(x = NMDS1, y = NMDS2)) +
  scale_color_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265","#DC050C"), name = "Couvert végétal") +
  scale_fill_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265","#DC050C"), name = "Couvert végétal") +
  geom_bspline_closed(data = hulls_nmds,                                                                             # geom_polygon ou geom_bspline_closed
                      aes(x = NMDS1, y = NMDS2, fill = veget, group = veget),
                      alpha = 0.3, color = NA) +
  # geom_point(data = sites_scores_df, aes(x = NMDS1, y = NMDS2, color = veget, shape=transi), size = 2)+            # après color, mettre shape = TRANSI
  geom_point(data = sites_scores_df, aes(x = NMDS1, y = NMDS2, color = veget), size = 2)+ 
  labs(x = paste0("NMDS1\nSurface"),
       y = paste0("NMDS2")) +
  # geom_point(data = species_scores_df, aes(x = NMDS1, y = NMDS2)) +
  # geom_text_repel(data = species_scores_df, aes(x = NMDS1, y = NMDS2, label = species, size = 3)) +
  theme_bw() 


# b) Profondeur
df_spe_p <- dfProfondeur_spe[,colSums(dfProfondeur_spe != 0, na.rm = TRUE) > 0]  

mat_nmds <- df_spe_p %>% 
  dplyr::select(-Couvert_actuel,-Transitions, -Profondeur,-Placettes, -TOTAL) %>%                               # important d'enlever la colonne des totaux 
  column_to_rownames(var = "Nom_échantillon")
mat_env_nmds <- df_spe_p %>% 
  dplyr::select(Nom_échantillon, Couvert_actuel,Transitions,Profondeur,Placettes)

set.seed(123)
nmds <- metaMDS(mat_nmds, k=2, distance="bray")

nmds_stress <- nmds$stress
#nmds_stress

sites_scores_df <- vegan::scores(nmds, display = "sites") %>%
  as.data.frame() %>%
  mutate(veget = mat_env_nmds$Couvert_actuel,
         sample = mat_env_nmds$Nom_échantillon,
         transi = mat_env_nmds$Transitions)                            # rajouter qqch ici pour extraire transi (symboles sur graphique par ex)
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


ggplot(sites_scores_df, aes(x = NMDS1, y = NMDS2)) +
  scale_color_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265"), name = "Couvert végétal") +
  scale_fill_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265"), name = "Couvert végétal") +
  geom_bspline_closed(data = hulls_nmds,                                                                             # geom_polygon ou geom_bspline_closed
                      aes(x = NMDS1, y = NMDS2, fill = veget, group = veget),
                      alpha = 0.3, color = NA) +
  # geom_point(data = sites_scores_df, aes(x = NMDS1, y = NMDS2, color = veget, shape=transi), size = 2)+            # après color, mettre shape = TRANSI
  geom_point(data = sites_scores_df, aes(x = NMDS1, y = NMDS2, color = veget), size = 2)+ 
  labs(x = paste0("NMDS1"),
       y = paste0("NMDS2")) +
  # geom_point(data = species_scores_df, aes(x = NMDS1, y = NMDS2)) +
  # geom_text_repel(data = species_scores_df, aes(x = NMDS1, y = NMDS2, label = species, size = 3)) +
  theme_bw()

# ----------------------------------------------------------------------------
# B. PCA des données env. 
# (1) Préparation des données ------------------------------------------------
df3 <- df[, c(9:14)]
df3$Profondeur <- df$Profondeur
df3$Couvert_reel <- df$Couvert_reel
dfSurface<-df3[df3$Profondeur=="surface",]
dfProfondeur<-df3[df3$Profondeur=="profondeur",]

# (2.1) Calcul PCA Surface ----------------------------------------------------
# Comme mes données sont dans des unités différentes, il faut se baser sur une matrice de corrélation et non de covariance 
# scale = TRUE pour matrice de corrélation (standardise et réduit les variables afin de bien les traiter ensemble)

pca<-rda(dfSurface[,1:6],scale=TRUE)   
ev<-pca$CA$eig                                                                   # on conserve les valeurs propres
barplot(ev)                                                                      # eigen values for this analysis 
summary(pca)                                                                     # les deux premiers facteurs expliquent 71.7% de la variance
pc1 <- round(100 * ev[1] / sum(ev), 1)
pc2 <- round(100 * ev[2] / sum(ev), 1)
# pca$CA$v                
# pca$CA$u
biplot(pca,choices=c(1,2),type="text")


# (3.1) ggplot Surface --------------------------------------------------------
couvert <- factor(dfSurface$Couvert_reel)
sc_sites <- as.data.frame(scores(pca, display = "sites", scaling = 2, choices = 1:2))
sc_sites$couvert <- couvert
sc_vars <- as.data.frame(scores(pca, display = "species", scaling = 2, choices = 1:2))
sc_vars$var <- rownames(sc_vars)

sc_vars$var <- dplyr::recode(sc_vars$var,
                      "C_pourc" = "C_tot",
                      "N_pourc" = "N_tot")


mult <- 0.5 * min(max(abs(sc_sites$PC1)) / max(abs(sc_vars$PC1)),                 # Pour taille des flèches
                  max(abs(sc_sites$PC2)) / max(abs(sc_vars$PC2)))

k <- 1.15                                                                         # facteur d'agrandissement (1 = pas d'agrandissement)

hulls <- sc_sites %>%
  group_by(couvert) %>%
  filter(n() >= 3) %>%
  slice(chull(PC1, PC2)) %>%
  mutate(PC1 = mean(PC1) + k * (PC1 - mean(PC1)),
         PC2 = mean(PC2) + k * (PC2 - mean(PC2))) %>%
  ungroup()

ggplot(sc_sites, aes(PC1, PC2, colour = couvert, fill = couvert)) +
  scale_color_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265","#DC050C"), name = "Couvert végétal") +
  scale_fill_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265","#DC050C"), name = "Couvert végétal") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_bspline_closed(data = hulls, aes(group = couvert),
                      alpha = 0.2, colour = NA) +
  geom_point(size = 3) +
  geom_segment(data = sc_vars,
               aes(x = 0, y = 0, xend = PC1 * mult, yend = PC2 * mult),
               inherit.aes = FALSE, colour = "black",
               arrow = arrow(length = unit(0.2, "cm"))) +
  geom_text(data = sc_vars,
            aes(x = PC1 * mult * 1.2, y = PC2 * mult * 1.2, label = var),
            inherit.aes = FALSE, colour = "black") +
  # labs(x = paste0("PC1 (", pc1, " %)"),
  #      y = paste0("PC2 (", pc2, " %)")) +
  labs(x = bquote(atop("PC1 (" * .(pc1) * " %)", bold("Surface"))),
       y = paste0("PC2 (", pc2, " %)")) +
  theme_bw()


# (2.2) Calcul PCA Profondeur -------------------------------------------------
pca2 <- rda(dfProfondeur[,1:6], scale=TRUE)
biplot(pca2,choices=c(1,2),type="text")
summary(pca2)                                                                    # PC1 et PC2 expliquent 79% de la variance 
ev2<-pca2$CA$eig  
pc12 <- round(100 * ev2[1] / sum(ev2), 1)
pc22 <- round(100 * ev2[2] / sum(ev2), 1)

# (3.2) ggplot Profondeur -----------------------------------------------------
couvert <- factor(dfProfondeur$Couvert_reel)

sc_sites <- as.data.frame(scores(pca2, display = "sites", scaling = 2, choices = 1:2))
sc_sites$couvert <- couvert
sc_vars <- as.data.frame(scores(pca2, display = "species", scaling = 2, choices = 1:2))
sc_vars$var <- rownames(sc_vars)

sc_vars$var <- dplyr::recode(sc_vars$var,
                             "C_pourc" = "C_tot",
                             "N_pourc" = "N_tot")

mult <- 0.5 * min(max(abs(sc_sites$PC1)) / max(abs(sc_vars$PC1)),
                  max(abs(sc_sites$PC2)) / max(abs(sc_vars$PC2)))

# k <- 1.15                                                                        # déjà run pour surface 

hulls <- sc_sites %>%
  group_by(couvert) %>%
  filter(n() >= 3) %>%
  slice(chull(PC1, PC2)) %>%
  mutate(PC1 = mean(PC1) + k * (PC1 - mean(PC1)),
         PC2 = mean(PC2) + k * (PC2 - mean(PC2))) %>%
  ungroup()

ggplot(sc_sites, aes(PC1, PC2, colour = couvert, fill = couvert)) +
  scale_color_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265"), name = "Couvert végétal") +
  scale_fill_manual(values = c("#60BCE9","#F6C141", "#AE76A3","#4EB265"), name = "Couvert végétal") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_bspline_closed(data = hulls, aes(group = couvert),
                      alpha = 0.2, colour = NA) +
  geom_point(size = 3) +
  geom_segment(data = sc_vars,
               aes(x = 0, y = 0, xend = PC1 * mult, yend = PC2 * mult),
               inherit.aes = FALSE, colour = "black",
               arrow = arrow(length = unit(0.2, "cm"))) +
  geom_text(data = sc_vars,
            aes(x = PC1 * mult * 1.2, y = PC2 * mult * 1.2, label = var),
            inherit.aes = FALSE, colour = "black") +
  # labs(x = paste0("PC1 (", pc12, " %)"),
  #      y = paste0("PC2 (", pc22, " %)")) +
  labs(x = bquote(atop("PC1 (" * .(pc12) * " %)", bold("Profondeur"))),
     y = paste0("PC2 (", pc22, " %)")) +
  theme_bw()


# =============================================================================
# Quantification dispersion - Analyse mutivariée - DONNEES ABIOTIQUES -------------------------------------------  
# 1. Z-scored des variables abiotiques
vars_env <- c("pH", "HR", "PAF", "N_pourc", "C_pourc", "C_N") 
env_z    <- scale(df[, vars_env])
dist_env <- dist(env_z, method = "euclidean")

# /!\ Pour les données environnementales, il faut réintroduire la notion de paired, le nombre de permutations n'en tenant pas compte est trop permissif. 
site <- factor(df_clean$Placettes)
ctrl <- how(blocks = site, nperm = 999)

# 2. Homogénéité des dispersions 
groupe <- factor(df$Profondeur)
disp <- betadisper(dist_env, groupe, type = "centroid")
disp$group.distances
permutest(disp, permutations = ctrl)                                               # Dispersion n'est pas sig. différente entre la surface et la profondeur
                                                                                   # Pour la suite, cela permet d'assurer que le résultat donnée par adonis2 reflète une vraie diff. entre les données env. 
                                                                                   # étant liée à la position des centroides et non un biais de dispersion inégale (du moins pour ce qui concerne la profondeur...) ! 



# 3. PERMANOVA
adonis2(dist_env ~ groupe, permutations = ctrl, by = "margin")                                 # Changement sig.* de la chimie de la tourbe entre la surface et la profondeur bien que la profondeur n'explique que 4%
adonis2(dist_env ~ Profondeur + Couvert_reel, data = df,permutations = ctrl, by = "margin")    # Prof sig. si on prend également en compte le couvert (qui explique 26% de la variance contre 6% pour la Prof) => INTERACTIONS?
adonis2(dist_env ~ Profondeur * Couvert_reel, data = df,permutations = ctrl, by = "terms")     # Interaction non sig. => pas d'effet conjoint de la profondeur et du couvert. 
                                                                                               # Cela ne veut donc pas dire qu'en surface par ex., les données sont plus structurées par le couvert mais simplement 
                                                                                               # que par profondeur, le couvert permet d'expliquer de manière sig. les données (et que la profondeur a également un rôle, bien que faible)

adonis2(dist_env ~ Profondeur * Couvert_reel, data = df,permutations = ctrl, by = "margin")    # juste l'interaction : non sig. 

# Vérification des postulats 
groupe2 <- df$Couvert_reel
disp2 <- betadisper(dist_env, groupe2, type = "centroid")    
permutest(disp2, permutations = 999)                                                           # validé => résultats bien interprétables, pas de biais de dispersion. 

# 4. Dans quel sens va l'interaction ? Vérification 
couvert_surface <- factor(dfSurface$Couvert_reel)
couvert_profondeur <- factor(dfProfondeur$Couvert_reel)

dist_surface <- vegdist(dfSurface[,1:6], method = "euclidean")
dist_profondeur <- vegdist(dfProfondeur[,1:6], method = "euclidean")

# adonis2(dist_surface ~ couvert_surface, permutations = 999)                           # R2 = 0.40     
# adonis2(dist_profondeur ~ couvert_profondeur, permutations = 999)                     # R2 = 0.45       
                                                                                        # Ces résultats sont très similaires... le couvert végétal a une influence sig. sur la chimie de la tourbe, peu importe la profondeur => ABSENCE DE SIGNAL LIE A LA PROFONDEUR !! (AMIBES : SIGNAL CLAIR!)

# Vérification des postulats
disp3 <- betadisper(dist_surface, couvert_surface, type = "centroid")    
permutest(disp3, permutations = 999)                                                  # Dispersion hétérogène (toujours certainement en raison des Vaccinium et Carex) => résultats à considérés avec prudence même si, comme pour les données d'espèces, 
                                                                                      # la représentation graphique semble tout de même laisser entendre que la végétation structure plutôt bien les données. 
disp4 <- betadisper(dist_profondeur, couvert_profondeur, type = "centroid")
permutest(disp4, permutations = 999)                                                  # Dispersion homogène 

# Package F2Adonis2 => prend en compte l'hétérogénéité des dispersions et les unbalanced design 
set.seed(123)

meta_surface_env    <- data.frame(Couvert = droplevels(factor(dfSurface$Couvert_reel)))
meta_profondeur_env <- data.frame(Couvert = droplevels(factor(dfProfondeur$Couvert_reel)))

F2_adonis2(dist_surface ~ Couvert, data = meta_surface_env,                           # F2 = 4.7 ; Pr(>F2.ba) = 0.022 ; R2 = 0.40
           permutations = 999,
           bootstrap = TRUE, bias.adjust = TRUE,
           plot.dist = FALSE)

F2_adonis2(dist_profondeur ~ Couvert, data = meta_profondeur_env,                     # F2 = 5.97 ; Pr(>F2.ba) = 0.004 ; R2 = 0.45
           permutations = 999,
           bootstrap = TRUE, bias.adjust = TRUE,
           plot.dist = FALSE)



