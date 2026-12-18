# TM_Iris_Graf_Tenasses_2026
Analyse spatiale et reconstitution paléoécologique de l’état du haut-marais des Tenasses (VD) à partir des communautés d’amibes à thèque : influence des conditions hydriques et de l’envahissement par Sarracenia purpurea.

Auteure : Iris Graf

Directeur de mémoire : Edward Mitchell

Co-directrice de mémoire : Camille Vögeli

# Description des codes 

H1_final : code permettant de répondre à l'hypothèse 1 (T d'Ecoffey) : Statistiques de base, PERMDISP, PERMANOVA, NMDS, ACP
- Excel nécessaires : 
  - "Transitions.xlsx" : transitions de végétation de l'ensemble des cellules homogènes &rarr; test du X2
  - "NMDS_TOUTOUT_T.xlsx" : Données de comptage des AT pour le T d'Ecoffey &rarr; PERMDISP, PERMANOVA, NMDS
  - "Données_Ecoffey_Tout.xlsx" : Données abiotiques du T d'Ecoffey &rarr; PERMDISP, PERMANOVA, ACP

H2_final : Code permettant de répondre à l'hypothèse 2 (T d'Ecoffey) : NMDS générale, CWM traits morphologiques, Mixotrophie
- Excels nécessaires :
  - "NMDS_TOUTOUT_T.xlsx" : Données de comptage des AT pour le T d'Ecoffey &rarr; CWM
  - "TRAITS.xlsx" : Scores des traits morphologiques retenus pour les espèces d'AT identifiées sur le T d'Ecoffey &rarr; CWM

H3_Vivantes_Ecoffey : Code permettant de répondre à l'hypothèse 3 (T d'Ecoffey) : % relatif d'individus vivants et morts, partitionnement de la beta-diversité 
- Excels nécessaires :
  - "VIV_T.xlsx" : AT vivantes par échantillon &rarr; % relatif moyen d'AT vivantes
  - "Vivantes_Ecoffey.xlsx" : Données de comptage des AT vivantes et mortes &rarr; partitionnement de la beta-diversité
 
Fonction_transfert_GAM_new_dataset : Modèle additif généralisé, prédictions des profondeurs de nappe 
- Excels nécessaires :
  - "Full.data.20260828.xlsx" : Base de données d'entrainement compilées par Mitchell et al. (non publié) &rarr; set de calibration du GAM
  - "Amibes_Général_fonctionsT.xlsx" : Données de comptage des AT pour FE et le T d'Ecoffey, dont les noms d'espèces sont les mêmes que ceux du jeu de données d'entrainement &rarr; prédictions de nappe des échantillons

H0_Stats-geospatiales_plot-GAM : Code permettant de réaliser les cartes (statistiques géospatiales) et les graphiques liés aux prédictions de nappe du GAM 
- Excels nécessaires :
  - "Amibes_Général.xlsx" : Données de comptage des AT pour FE et le T d'Ecoffey &rarr; cartes des espèces indicatrices
  - "Données_Env_Général.xlsx" : Données abiotiques de FE et du T d'Ecoffey &rarr; cartes des profondeurs de nappe prédites et de leur évolution en fonction des transitions de végétation et graphique pour répondre à l'hypothèse 4.
  - "Compléments_placettes.xlsx" : Noms des placettes par sample_ID

H5_NMDS : Code permettant de réaliser la NMDS de deux transects réunis et la PERMANOVA générale 
- Excels nécessaires :
  - "Amibes_Général.xlsx" : Données de comptages des AT pour FE et le T d'Ecoffey &rarr; NMDS générale et isolées par couvert
  - "Données_Env_Général.xlsx" : Données abiotiques de FE et du T d'Ecoffey &rarr; PERMANOVA

