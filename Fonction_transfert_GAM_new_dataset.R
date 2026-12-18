
# Préparation -------------------------------------------------------------


getwd()

rm(list = ls())

op <- par(no.readonly = T)

# plotlist = list()



# Packages ----------------------------------------------------------------

library(readxl)
library(rioja)
library(vegan)
library(tidyr)
library(ggplot2)
library(gridExtra)
library(dplyr)
library(grid)
library(ade4)
library(mgcv)



# Chargement des données --------------------------------------------------

# dataset calibration

EuroTF_full <- read.csv2("Full_data_20260828.csv",
                         row.names = 1,
                         stringsAsFactors = T,
                         dec = ".")

# Préparation EuroTF en selcetionnant Europe et sans mésocosmes

EuroTF <- EuroTF_full %>%
     filter(
          Continent == "Europe",          # garder seulement Europe
          Region != "Mesocosm",           # exclure Mesocosm (car on estime que pas vluers naturelles, la nappe étant trop stable)
          is.na(pH) | pH <= 5.5,          # pH filtré, pH sans valeurs préservés mais uniquement ceux < 5.5
          DWT >= -15 & DWT <= 60          # DWT filtré et suppression des sites sans WTD
     )
EuroTF <- droplevels(EuroTF)              # si on a des niveaux dans les régions sans données, on enlève le factuer existant 


Spec_full <- EuroTF[,-c(1:9)]
Sp_names <- names(Spec_full[colSums(Spec_full)==0])                       # on enlève les espèces passées à 0, colonnes = 0
Spec_raw <- Spec_full[rowSums(Spec_full) != 0, colSums(Spec_full) != 0]   # enlève les lignes snas valeurs

Spec <- decostand(Spec_raw, method="total")                               # on a des abondances à certains niveaux, des comptages à d'autres, donc on standardise tout entre 0 et 1


# une quinzaines d'espèces dont l'abondance est à 0


WT <- EuroTF$DWT[rowSums(Spec_full)!= 0] 



# Fonctions de transfert --------------------------------------------------

EuroTF_model <- WA(Spec, WT, tolDW=TRUE, mono = T)                      # mono = True, en lien avec le deshrinking. et tolDW = TRUE car on a pu vérifier que le meilleur modèle était WA.m.tol
EuroTF_model.cv <- crossval(EuroTF_model, cv.method="boot")             # cross validation du modèle --> bootstrap méthode (va faire tourner le modèle en prenant un site, l'enlever et tout recalculer et ainsi de suite => donne la force du modèle)
performance(EuroTF_model.cv)                                            # RMSE : plus petit écart à la moyenne, R2 : fit => on donne toujours ceux du crossval
rand.t.test(EuroTF_model.cv)                                            # test de rang => amélioration sig. du modèle de base par Wa.inv.tol !!! meilleure en P que Wa.m.tol même si on aurait pu penser l'inverse juste en faisant la performance.

# bien de plot le modèle aussi pour voir le fit de prédit (x) vs mesurés (y)

# Ajout de mes données 

df <- read_excel("Amibes_Général_fonctionsT.xlsx")
df[is.na(df)] <- 0
df <- df[, colSums(df != 0, na.rm = TRUE) > 0]      
df <- df[-69,]
df <- df[-69,]
df <- df[-74,]
matrice_espèces <- df[,7:71]
rownames(matrice_espèces) <- df[[1]]

espèces <- decostand(matrice_espèces, method ="total")                   # matrice en abondance relative, rownames = noms échantillons, espèces = colonnes

pred <- predict(EuroTF_model.cv, espèces, sse=TRUE, nboot=100, match.data=TRUE, verbose=TRUE)
pred0 <- pred$fit[,"WA.inv.tol"]
pred1 <- data.frame(site = names(pred0), pred0 = as.numeric(pred0))

### sse donne les erreurs spécifiques de mes échantillons, erreur standard, pas nécessaire en soi, à voir 


Optima_sp <- EuroTF_model.cv[["coefficients"]]                          # on sort du cross validation les optima (on a pour chacune des espèces, leur optimum)



# GAM ---------------------------------------------------------------------

# GAM dataset Europe -----------------------------------------------------

library("mgcv")
# nmds en amont

nmds_data <- decostand(Spec, method = "hell")

# test nombre d'axe pertinents (k)

# set.seed(777)
# stress_values <- sapply(2:6, function(k) {                         # combien d'axes on a besoin pour être pertinent (entre 2 et 6)
#      m <- metaMDS(nmds_data, k = k, trymax = 20)
#      m$stress
# })

# plot(2:6, stress_values, type = "b",                               # 3 pas mal, bien interprétable également donc good 
#      xlab = "Nombre de dimensions (k)",
#      ylab = "Stress",
#      main = "Stressplot NMDS Europe")

# NMDS finale

set.seed(777)
modern_nmds <- metaMDS(nmds_data, 
                       distance = "bray",
                       k = 3, trymax = 20,
                       plot =  F)
modern_scores <- scores(modern_nmds)
plot(modern_nmds, display = "sites")
ev <- envfit(modern_nmds, WT)
plot(ev, labels = "DWT")                                              #  nappe est dans l'esapce, pas sur l'axe 1,2
title(main = "NMDS Europe DWT -15 to 60cm")
text(x = -2.5, y = 1, 
     labels = paste("Stress: ", round(modern_nmds$stress, 3)
                    , "\nk = 3"),
     pos = 4, cex = 0.8)


# création du modèle gam

# library(mgcv)
gam_mod <- gam(WT ~ s(NMDS1) + s(NMDS2) + s(NMDS3),
               data = data.frame(DWT = WT,
                                 NMDS1 = modern_scores$sites[,1],
                                 NMDS2 = modern_scores$sites[,2],
                                 NMDS3 = modern_scores$sites[,3]))

sink("Tables/Summary_GAM_modern_EU.txt",
     append = T)
summary(gam_mod)
gam.check(gam_mod)
sink()

gam.check(gam_mod)

plot(gam_mod, pages = 1)

# vis.gam(gam_mod, view = c("NMDS1", "NMDS2"), plot.type = "contour", color = "topo")
vis.gam(gam_mod, view = c("NMDS1", "NMDS2"), plot.type = "persp", color = "topo")
vis.gam(gam_mod, view = c("NMDS1", "NMDS2"), plot.type = "persp", color = "topo", theta = -45, phi = 20)
# vis.gam(gam_mod, view = c("NMDS1", "NMDS2"), plot.type = "persp", color = "topo", theta = 100, phi = 20)


# Optima écologiques avec GAM ---------------------------------------------

# # Extraction des scores de la NMDS
# nmds <- scores(modern_nmds)$sites

# Ajout de mes données 

df <- read_excel("Amibes_Général_fonctionsT.xlsx")
df[is.na(df)] <- 0
df <- df[, colSums(df != 0, na.rm = TRUE) > 0]      
df <- df[-69,]
df <- df[-69,]
df <- df[-74,]
matrice_espèces <- df[,7:71]
rownames(matrice_espèces) <- df[[1]]
matrice_espèces <- decostand(matrice_espèces, method="hellinger")

sp_scores <- scores(modern_nmds, display="species")          # on veut extraire les scores des espèces

# Adaptations des tailles de sp_scores et matrice_espèces -----------
especes_nmds <- rownames(sp_scores)
especes_matrice <- colnames(matrice_espèces)

especes_communes <- intersect(especes_nmds, especes_matrice)

sp_scores_red <- sp_scores[especes_communes, , drop = FALSE]
matrice_espèces_red <- matrice_espèces[, especes_communes, drop = FALSE]

matrice_espèces_t <- t(matrice_espèces_red)                  # il faut la même longueur, soit que les lignes de sp_scores = lignes de matrice_espèces 

# ---------------------------- Suite 

new_scores <- wascores(sp_scores_red, matrice_espèces_t)     # on va mettre les scores de mes espèces dans la NMDS de calibration, réalisée pour la gamme 

new_data <- data.frame(NMDS1=new_scores[,1],
                      NMDS2=new_scores[,2],
                      NMDS3=new_scores[,3])                  # mes sites sont projetés dans les mêmes dimensions que ma gamme

# on peut alors fiare les prédictions de nappe : 
pred_nappe <- predict(gam_mod, new_data)
df_pred <- data.frame(site = names(pred_nappe), pred_nappe = as.numeric(pred_nappe))
