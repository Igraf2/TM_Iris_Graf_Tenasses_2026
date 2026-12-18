library(readxl)
library(tidyverse)
library(vegan)
library(Hmisc)
# library(agricolae)
library(FSA)
library(tidyr)
library(ggplot2)
library(ggiraph)
library(ggiraphExtra)
library(ggpubr)
library(rstatix)
library(forcats)
library(MASS)
library(dplyr)
library(lmtest)
library(car)
library(corrplot)
library(ggrepel)
library(ggforce)
library(RVAideMemoire)
library(patchwork)


setwd("~/Unil/MASTER/TM/Analyses pédologiques/Résultats")

# =============================================================================
# Préparation des données -----------------------------------------------------
# 1. Données abiotiques 
df0 <- read_excel("Données_Env_Général.xlsx") 
compl_placettes <- read_excel("Compléments_placettes.xlsx")
df <- merge(df0, compl_placettes)
df <- df[-1,]
df$x <- as.numeric(df$x)
df$y <- as.numeric(df$y)
df$HR <- as.numeric(df$HR)
df$PAF <- as.numeric(df$PAF)
df$N_pourc <- as.numeric(df$N_pourc)
df$C_pourc <- as.numeric(df$C_pourc)
df$C_N <- as.numeric(df$C_N)
df$Pred_nappe_GAM <- as.numeric(df$Pred_nappe_GAM)
df$Fonction_transfert <- as.numeric(df$Fonction_transfert)

dfSurface <- df[df$Profondeur=="surface",]
dfProfondeur1 <- df[df$Profondeur=="30 cm",]
dfProfondeur2 <- df[df$Profondeur=="60 cm",]

# 2. Données amibes 
amb <- read_excel("Amibes_Général.xlsx") 
amb[is.na(amb)] <- 0
amb_clean <- amb[, colSums(amb != 0, na.rm = TRUE) > 0] 
amb_clean <- amb_clean[-69,]                                            # - P1F4
amb_clean <- amb_clean[-69,]                                            # - P2F4
amb_clean <- amb_clean[-74,]                                            # - P2F6 (40 cm)
amb_clean[,7:71]  <- decostand(amb_clean[,7:71], "total", MARGIN=1)     # calcul abondances relatives par échantillon
old_names <- colnames(amb_clean)[7:71]
short_names <- sapply(old_names, function(x){
  mots <- strsplit(x, " ")[[1]]
  if(length(mots)>=2){
    paste0(substr(mots[1],1,3), "_", substr(mots[2],1,3))
  } else {
    substr(x,1,6)
  }
})

short_names <- make.unique(short_names)
colnames(amb_clean)[7:71] <- short_names

amb.surface <- amb_clean[amb_clean$Profondeur=="surface",]
amb.surface <- amb.surface[-1,]
amb.profondeur <- amb_clean[amb_clean$Profondeur=="30 cm",]
amb.profondeur2 <- amb_clean[amb_clean$Profondeur=="60 cm",]

# ============================================================================
# H1 : Stats géospatiales plot prédictions WTD GAM ---------------------------
# Prédictions nappe GAM T Ecoffey --------------------------------------------
ggplot(dfSurface[c(1:29),], aes(x=x, y=y, color=Pred_nappe_GAM)) +                 # moyenne surface (FE + T) : 18.28                                                               
  geom_point(size=5) +                                                             # moyenne surface que T : 17.72
  scale_colour_gradient2(name = "Prédictions de nappe\nGAM (cm)",
                         low = "blue", mid="green", high = "orange",
                         midpoint = 17.7, space = "Lab", na.value = "black",
                         guide = "colourbar", limits=c(10,25)) +
  labs(x="coordonnées x (m)", y="coordonnées y (m)") +
  theme_bw()


ggplot(dfProfondeur1[c(1:29),], aes(x=x, y=y, color=Pred_nappe_GAM)) +             # moyenne profondeur : 14.37
  geom_point(size=5) +                                                             # moyenne profondeur juste T : 14.13
  scale_colour_gradient2(name = "Prédictions de nappe\nGAM (cm)",
                         low = "blue", mid="green", high = "orange",
                         midpoint = 17.7, space = "Lab", na.value = "black",
                         guide = "colourbar", limits=c(10,25)) +
  labs(x="coordonnées x (m)", y="coordonnées y (m)") +
  theme_bw()

wilcox.test(dfSurface$Pred_nappe_GAM[c(1:29)], dfProfondeur1$Pred_nappe_GAM[c(1:29)])                # sig. différent. Pas besoin de réalisé un test appareillé car données proviennent des amibes. 

# Delta SURFACE - PROFONDEUR --------------------------------------------------
Delta_nappe <- dfSurface$Pred_nappe_GAM - dfProfondeur1$Pred_nappe_GAM
dfSurface$Delta_nappe <- Delta_nappe

p0 <- ggplot(dfSurface[c(1:29),], aes(x=x, y=y, color=Delta_nappe)) +                    # moyenne profondeur : 14.37
  # ggtitle("Δ nappe prédite : surface - profondeur") +
  # theme(plot.title = element_text(size=14, face="bold")) +
  geom_point(size=5) +
  scale_colour_stepsn(colours = c("#0000CD", "#1E50FF", "#4F86FF",                 # négatif = nappe est même plus haute en surface (jamais de beaucoup) => bleu
                "#CCCCCC",                                                         # env.0 = stable => gris
                "#F4A582", "#F4714F", "#E8431F", "#FF0000"),                       # positif = assèchement => rouge 
    breaks  = c(-3, -1, 0, 3, 5, 7, 9),
    limits  = c(-5, 11),
    na.value = "black"
  ) +
  guides(colour = guide_coloursteps(title = "Δ WTD GAM (cm)",
                                    show.limits = TRUE)) +
  labs(x="coordonnées x (m)", y="coordonnées y (m)") +
  theme_bw()

# install.packages("ragg")
library(ragg)
ggsave("H1_GAM_delta.pdf", plot = p0, device = cairo_pdf, width = 21, height = 14.8, units = "cm")         # pour exporter le petit triangle delta

# ============================================================================
# H4 : Delta WTD en direction de FE -----------------------------------------
df$Placettes <- factor(df$Placettes)
df <- df[-68,]                                                                    # enlève P1F4 pour lequel il n'y a pas de valeur de prédiction de nappe 

# 1. Calcul delta entre les prof. -------------------------------------------
# df[59:70,]

df_wide <- df[c(59:70),] %>%
  dplyr::select(Placettes, Profondeur, Pred_nappe_GAM) %>%
  pivot_wider(names_from = Profondeur, values_from = Pred_nappe_GAM) %>%
  mutate(diff_surf30 = surface - `30 cm`, diff_30_60  = `30 cm` - `60 cm`)

# 2. Graphique avec les petits deltas de diff de profondeur ------------------

df_labels <- df_wide %>%
  mutate(
    y_surf30 = (surface + `30 cm`) / 2,
    y_3060   = (`30 cm` + `60 cm`) / 2,
    y_surf30 = ifelse(Placettes == "F1", y_surf30 - 1, y_surf30)                  # F1 pas entre car chevauchement sinon
  )

p <- ggplot(df[c(59:70),], aes(x = Placettes, y = Pred_nappe_GAM, 
                               color = Profondeur, group = Profondeur)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_color_manual(name = "Profondeur de \nprélèvement",
                     values = c("surface" = "#FD9A44", "30 cm" = "#4EB265", "60 cm" = "#5289C7"),
                     breaks = c("surface", "30 cm", "60 cm")) +
  scale_y_reverse() +
  geom_text(
    data = df_labels,
    aes(x = Placettes, y = y_surf30, label = paste0("Δ = ", round(diff_surf30, 1))),
    inherit.aes = FALSE, size = 3, color = "black"
  ) +
  geom_text(
    data = df_labels,
    aes(x = Placettes, y = y_3060, label = paste0("Δ = ", round(diff_30_60, 1))),
    inherit.aes = FALSE, size = 3, color = "black"
  ) +
  labs(x = "Distance à la fosse d'exploitation", y = "Prédictions WTD GAM (cm)", 
       color = "Prélèvement") +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank())
p

# Exportation du graphique en conservant les petits triangles -----------------
ggsave("H4_delta_FE2.pdf", plot = p, device = cairo_pdf, width = 18, height = 12, units = "cm")

# =============================================================================
# H5 : stats géospatiales Amibes à thèque -------------------------------------
# 1. Espèces typiques des open bogs -------------------------------------------

par(mfrow = c(3, 2))

# Hyalosphenia papilio
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Hya_pap, main="Hyalosphenia papilio", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Hya_pap, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Hya_pap, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Hyalosphenia elegans
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Hya_ele, main="Hyalosphenia elegans", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Hya_ele, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Hya_ele, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Archerella flavum
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Arc_fla, main="Archerella flavum", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Arc_fla, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Arc_fla, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Amphitrema wrightianum 
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Amp_wri, main="Amphitrema wrightianum", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Amp_wri, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Amp_wri, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Heleopera sphagni
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Hel_sph, main="Heleopera sphagni", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Hel_sph, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Hel_sph, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Centropyxis aculeata 
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Cen_acu, main="Centropyxis aculeata", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Cen_acu, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Cen_acu, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# 2. Espèces caractéristiques de forêts ou milieux perturbés -------------------

par(mfrow = c(3, 2))
# Trinema lineare
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Tri_lin, main="Trinema lineare", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Tri_lin, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Tri_lin, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Corythion dubium 
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Cor_dub, main="Corythion dubium", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Cor_dub, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Cor_dub, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Nebela tincta
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Neb_tin, main="Nebela tincta", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Neb_tin, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Neb_tin, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Alabasta militaris 
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Ala_mil, main="Alabasta militaris", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Ala_mil, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Ala_mil, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Heleopera sylvatica
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Hel_syl, main="Heleopera sylvatica", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Hel_syl, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Hel_syl, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")

# Phryganella acropodia 
plot(amb.surface$x, amb.surface$y, asp=1, col="#FD9A44", cex=50*amb.surface$Phr_acr, main="Phryganella acropodia", cex.main=2,
     xlab = "coordonnées x (m)", ylab = "coordonnées y (m)", lwd=1.5)
points(amb.profondeur$x, amb.profondeur$y, asp=1, cex=50*amb.profondeur$Phr_acr, col="#4EB265", lwd=1.5)
points(amb.profondeur2$x, amb.profondeur2$y, asp=1, cex=50*amb.profondeur2$Phr_acr, col="#1965B0", lwd=1.5)
points(amb.surface$x, amb.surface$y, pch=4, cex=.5, col="black")


# =================================================================================
# Complément H2 ------------------------------------------------------------------
# Tests par transitions => pas possible de tester : n < 3

ggplot(df[c(1:58),], aes(x = Transitions, y = Pred_nappe_GAM, fill = Profondeur)) +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.7) +
  scale_y_reverse() +
  scale_fill_manual(name = "Profondeur \nd'échantillonnage",
                    values = c("surface" = "#F9D576", "30 cm" = "#C6DBED"),
                    breaks = c("surface", "30 cm")) +
  scale_x_discrete(labels = c(
    "carex_carex" = "Carex limosa \n\u2192 Carex limosa",
    "carex_sarra" = "Carex limosa \n\u2192 Sarracenia purpurea",
    "sarra_sarra" = "Sarracenia purpurea \n\u2192 Sarracenia purpurea",
    "carex_sph" = "Carex limosa \n\u2192 Sphagnum sp.",
    "pinus_pinus" = "Pinus uncinata \n\u2192 Pinus uncinata",
    "sarra_pinus" = "Sarracenia purpurea \n\u2192 Pinus uncinata",
    "sarra_sph" = "Sarracenia purpurea \n\u2192 Sphagnum sp.",
    "sph_pinus" = "Sphagnum sp. \n\u2192 Pinus uncinata",
    "sph_sarra" = "Sphagnum sp. \n\u2192 Sarracenia purpurea",
    "sph_sph" = " Sphagnum sp. \n\u2192 Sphagnum sp.",
    "sph_vacc" = "Sphagnum sp. \n\u2192 Vaccinium sp."
  )) +
  labs(x = "\nType de transition",
       y = "Profondeur de nappe prédite GAM (cm)") +
  theme_bw() +
  theme(
    axis.title.x = element_text(size = 16),   # titre de l'axe x
    axis.title.y = element_text(size = 16),   # titre de l'axe y
    legend.title = element_text(size = 14),   # titre de la légende
    legend.text  = element_text(size = 12)    # libellés de la légende
  )



# Test si les profondeurs de nappe prédites diffèrent entre couverts

kruskal.test(dfProfondeur1[c(1:29),]$Pred_nappe_GAM,dfProfondeur1[c(1:29),]$Couvert_reel)                             # non sig. en profondeur 
dunnTest(dfProfondeur1[c(1:29),]$Pred_nappe_GAM, g=as.factor(dfProfondeur1[c(1:29),]$Couvert_reel), method="none")    # uniquement sig. entre carex et sarra / carex et sphagnum


kruskal.test(dfSurface[c(1:29),]$Pred_nappe_GAM,dfSurface[c(1:29),]$Couvert_reel)                            # sig. en surface
dunnTest(dfSurface[c(1:29),]$Pred_nappe_GAM, g=as.factor(dfSurface[c(1:29),]$Couvert_reel), method="none")   

# leveneTest(dfProfondeur1[c(1:29),]$Pred_nappe_GAM,dfProfondeur1[c(1:29),]$Couvert_reel)
# leveneTest(dfSurface[c(1:29),]$Pred_nappe_GAM,dfSurface[c(1:29),]$Couvert_reel)
