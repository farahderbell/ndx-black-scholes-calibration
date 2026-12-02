# ndx-black-scholes-calibration-mc

Calibration et simulation du modèle de Black–Scholes sur des options européennes du **Nasdaq-100 (NDX)**.

## Présentation

Le modèle de Black–Scholes suppose une volatilité constante. Ce projet teste cette hypothèse sur des données de marché réelles : il calibre le modèle sur la chaîne d'options du NDX, vérifie ses hypothèses sur l'historique de l'indice, puis utilise le modèle calibré pour pricer par simulation et pour étudier le risque d'une compagnie d'assurance qui place ses réserves dans cet actif.

Les options NDX sont européennes (pas d'exercice anticipé) et cotées au CBOE, ce qui rend la formule de Black–Scholes directement applicable.

- **Sous-jacent** : Nasdaq-100 (`^NDX`), en USD
- **Date de cotation** : 30/11/2026, S₀ = 27 065,43
- **Langage** : R (R Markdown)

## Démarche

| Volet | Question | Méthode |
|---|---|---|
| 1. Base de données | Quelles données de marché propres et exploitables ? | Historique sur 2 ans, chaîne d'options CBOE, taux sans risque. Filtrage des options non échangées et des cotations violant les bornes de non-arbitrage |
| 2. Calibration | Quelle volatilité reproduit les prix de marché ? | Volatilité historique (1 mois, 3 mois, 1 an), volatilité implicite par inversion de Black–Scholes, smile par maturité, volatilité globale `σ*` par moindres carrés |
| 3. Hypothèses | Les rendements du NDX suivent-ils le modèle ? | Normalité (QQ-plot, asymétrie, aplatissement, Jarque–Bera), indépendance (autocorrélations, Ljung–Box), maximum de vraisemblance, trajectoires simulées vs réelle |
| 4. Monte Carlo | Peut-on retrouver le prix par simulation ? | Schémas d'Euler et de Milstein sous la probabilité risque-neutre, intervalles de confiance à 95 %, erreur en fonction du nombre de trajectoires et du pas, erreur forte |
| 5. Assurance | Un placement risqué protège-t-il de la ruine ? | Modèle de Cramér–Lundberg, réserve placée dans l'actif, probabilité de ruine comparée entre absence de placement, placement sans risque et placement risqué |

## Résultats attendus

- Une volatilité implicite non constante (effet smile ou skew), qui met en défaut l'hypothèse de volatilité constante
- Des rendements non gaussiens (queues épaisses) et des rendements au carré autocorrélés (volatilité stochastique)
- Des estimateurs Monte Carlo cohérents avec le prix exact de Black–Scholes, avec une erreur en `1/√M`
- Une probabilité de ruine qui dépend de la stratégie de placement et de la réserve initiale

## Structure

```
.
├── data/
│   ├── historical_data_NDX_2026-11-30.csv   # cours de clôture quotidiens
│   └── NDX_options_chain.csv                # chaîne d'options CBOE
├── volet1_base_de_donnees.Rmd
├── volet2_calibration.Rmd
├── volet3_hypotheses.Rmd
├── volet4_monte_carlo.Rmd
├── volet5_ruine.Rmd
└── README.md
```

## Sources des données

| Donnée | Source |
|---|---|
| Historique NDX | Yahoo Finance (`quantmod`) |
| Chaîne d'options | CBOE |
| Taux sans risque | U.S. Treasury |

Les données en ligne changent chaque jour : tout le projet se relance à partir des fichiers CSV datés du dossier `data/`.

## Reproduire

```r
install.packages(c("quantmod", "dplyr", "rmarkdown"))
```

Puis knit chaque `.Rmd` dans l'ordre. Le dossier de travail est celui du fichier. La graine aléatoire est fixée (`set.seed(29)`).
