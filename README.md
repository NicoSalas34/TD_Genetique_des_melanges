# TD Génétique des mélanges

Travaux dirigés de génétique des mélanges pour l'option APIMET de l'Institut Agro Montpellier.
Le TD porte sur les effets génétiques directs et indirects, l'aptitude au mélange et la sélection en mélange.
Il reprend l'atelier GenAptiMel, conçu pour la formation MoBiDiv de mars 2025.

## Contenu du dépôt

- `fiches/fiche_cours.Rmd` et son PDF : fiche de cours. Elle dérive pas à pas, en comparant côte à côte le modèle classique et le modèle avec effets indirects, la variance phénotypique avec apparentement, la valeur génétique totale et la réponse à la sélection. Elle traite ensuite les mélanges d'espèces et le schéma de sélection pois–orge.
- `fiches/fiche_exercices.Rmd` et son PDF : exercices à réaliser avec les deux applications, avec des tableaux à remplir.
- `apps/01_melange_varietal/app.R` : sélection massale et sélection sur indice dans un mélange variétal semé en grille, sur une génération.
- `apps/02_melange_pois_orge/app.R` : sélection récurrente d'un mélange pois–orge sur plusieurs cycles, simulée avec AlphaSimR.
- `enseignant/` : corrigé des exercices, exclu du suivi git (voir `.gitignore`).

## Lancer les applications

Les deux applications sont en ligne, et les étudiants les utilisent dans un navigateur.

- Mélange variétal : https://shiny.sk8.inrae.fr/app/agap-variety-mixture
- Mélange pois–orge : https://species-mixture.sk8.inrae.fr/

Les copies du dépôt sont identiques aux versions en ligne.
Elles servent de solution de secours, depuis R, à la racine du dépôt :

```r
install.packages(c("shiny", "sommer", "AlphaSimR", "MASS", "tidyverse", "data.table",
                   "shinycssloaders", "corrplot", "ggpubr", "patchwork"))
shiny::runApp("apps/01_melange_varietal")
shiny::runApp("apps/02_melange_pois_orge")
```

L'application 1 appelle `sommer::mmes` et demande une version récente de sommer.
Les deux applications ont été testées le 2 décembre 2026 avec R 4.5.2, sommer 4.4.4 et AlphaSimR 2.1.0.
Une simulation dure environ 5 secondes avec les paramètres par défaut.

## Compiler les fiches

```r
rmarkdown::render("fiches/fiche_cours.Rmd", output_format = "pdf_document")
rmarkdown::render("fiches/fiche_exercices.Rmd", output_format = "pdf_document")
```

La fiche d'exercices existe aussi au format `html_document`.
La fiche de cours n'existe qu'en PDF, car ses dérivations côte à côte reposent sur une mise en page LaTeX.

## Provenance

Les applications sont copiées sans modification depuis le dépôt GenAptiMel (forge.inrae.fr/timothee.flutre/GenAptiMel, commit `1a00023`).
L'application 1 correspond à la copie de travail de ce dépôt au 2 décembre 2026.
Cette version, non commitée dans GenAptiMel, adapte l'appel au modèle mixte à `sommer::mmes`.
La fiche de cours reprend le document `Instructions_GenAptiMel.Rmd` et les consignes de l'école d'été ELLS 2024.

## Défauts connus des applications

Les points suivants ont été relevés en testant les applications.
Ils sont conservés à dessein, pour que la copie du dépôt reste identique aux versions en ligne.

- Application 1, lignes 376, 534 et 633 : l'effet environnemental est tiré par `rnorm(n, 0, V_env_DGE)`. La valeur saisie sert donc d'écart-type, et la variance réelle vaut son carré. La valeur par défaut de 1 n'est pas affectée.
- Application 1, ligne 62 : le curseur de pression de sélection part de 0,01 avec un pas de 0,1. Il ne propose que 0,01, 0,11, 0,21 et ainsi de suite jusqu'à 0,91.
- Application 2, ligne 649 : la boucle de SSD autoféconde `newpop_barley` au lieu de `ssd_barley`. L'orge ne reçoit donc qu'une génération d'autofécondation, quel que soit le nombre de générations de SSD choisi. Mesurée sur des lignées simulées, l'hétérozygotie de l'orge reste proche de 17 % alors que celle du pois descend à 1 % après 5 générations. Ce défaut fausse les comparaisons entre espèces et entre stratégies de SSD (exercices B5 et B6).
- Application 2, lignes 9 à 11 : l'installation automatique installe sommer à la place de patchwork, ggplot2 et dplyr.
- Application 2 : le tableau des ressources ne compte que les années de SSD. La fiche d'exercices ajoute une année d'essai au champ par cycle.

## Crédits

L'application 1 a été développée par J. David et N. Salas (Institut Agro Montpellier, UMR AGAP) pour l'école d'été ELLS Darwinian Agriculture, avec P. Bourke (Université de Wageningen).
L'application 2 a été développée par P. Bourke et L. Reig Qulis (Université de Wageningen).
T. Flutre et J. Salomon (INRAE, UMR GQE Le Moulon) ont adapté les deux applications et les instructions pour la formation MoBiDiv.
