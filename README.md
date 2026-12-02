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

## Cadre mathématique

### Modèle de Black–Scholes

Sous la probabilité historique, le prix suit un mouvement brownien géométrique :

$$dS_t = \mu S_t\,dt + \sigma S_t\,dW_t \quad\Longrightarrow\quad S_t = S_0 \exp\Big(\big(\mu - \tfrac{1}{2}\sigma^2\big)t + \sigma W_t\Big)$$

Les log-rendements quotidiens $R_k = \ln(S_{t_k}/S_{t_{k-1}})$ sont donc i.i.d. de loi $\mathcal{N}\big((\mu-\tfrac12\sigma^2)\Delta t,\ \sigma^2\Delta t\big)$.

Prix d'un call européen de maturité $\tau$ et de prix d'exercice $K$ :

$$C(\tau,K,S,r,\sigma) = S\,\Phi(d_1) - K e^{-r\tau}\,\Phi(d_2), \qquad d_1 = \frac{\ln(S/K) + (r + \tfrac12\sigma^2)\tau}{\sigma\sqrt{\tau}}, \quad d_2 = d_1 - \sigma\sqrt{\tau}$$

Bornes de non-arbitrage utilisées pour le nettoyage :

$$\max\big(S - Ke^{-r\tau},\,0\big) \le C \le S$$

### Calibration (volet 2)

- Volatilité historique annualisée : $\hat\sigma = \operatorname{sd}(R)\sqrt{252}$
- Volatilité implicite $\sigma_{\text{imp}}$ : solution de $C(\tau,K,S,r,\sigma) = C^{\text{marché}}$, résolue par `uniroot`
- Volatilité globale :

$$\sigma^\star = \arg\min_{\sigma>0} \sum_i \Big(C_i^{\text{marché}} - C(\tau_i,K_i,S,r,\sigma)\Big)^2$$

### Validation des hypothèses (volet 3)

- Maximum de vraisemblance, avec $m = (\mu-\tfrac12\sigma^2)\Delta t$ et $n$ rendements :

$$\hat m = \bar R, \qquad \hat\sigma^2\Delta t = \frac1n\sum_{k=1}^n (R_k-\bar R)^2, \qquad \hat\mu = \frac{\hat m}{\Delta t} + \frac{\hat\sigma^2}{2}$$

- Jarque–Bera (asymétrie $S$, aplatissement $K$) : $\;JB = \dfrac{n}{6}\Big(S^2 + \dfrac{(K-3)^2}{4}\Big)\sim\chi^2(2)$ sous normalité
- Ljung–Box sur $h$ retards : $\;Q = n(n+2)\sum_{k=1}^{h}\dfrac{\hat\rho_k^2}{n-k}\sim\chi^2(h)$ sous indépendance

### Monte Carlo et schémas numériques (volet 4)

Sous la probabilité risque-neutre, $dS_t = rS_t\,dt + \sigma S_t\,dW_t$ et $C = e^{-r\tau}\,\mathbb{E}\big[(S_T-K)^+\big]$.

Avec un pas $h$ et $Z\sim\mathcal{N}(0,1)$ :

$$\text{Euler : } S_{k+1} = S_k\big(1 + rh + \sigma\sqrt{h}\,Z\big)$$

$$\text{Milstein : } S_{k+1} = S_k\Big(1 + rh + \sigma\sqrt{h}\,Z + \tfrac12\sigma^2 h\,(Z^2-1)\Big)$$

Estimateur et intervalle de confiance à 95 % sur $M$ trajectoires :

$$\hat C_M = e^{-r\tau}\frac1M\sum_{i=1}^M (S_T^{(i)}-K)^+, \qquad \hat C_M \pm 1{,}96\,\frac{\hat s_M}{\sqrt{M}}$$

L'erreur forte $\varepsilon(h) = \mathbb{E}\,|S_T - S_T^h|\approx c\,h^{\gamma}$ se lit comme la pente de $\log\varepsilon$ en fonction de $\log h$ : $\gamma = 1/2$ pour Euler, $\gamma = 1$ pour Milstein.

### Ruine d'une compagnie d'assurance (volet 5)

Modèle de Cramér–Lundberg, avec $N$ un processus de Poisson d'intensité $\lambda$ et $Y_i\sim\mathrm{Exp}$ de moyenne $m$ :

$$X_t = u + ct - \sum_{i=1}^{N_t} Y_i, \qquad c = (1+\theta)\lambda m, \qquad \psi(u,T) = \mathbb{P}\Big(\inf_{t\le T} X_t < 0\Big)$$

En horizon infini, pour des sinistres exponentiels :

$$\psi(u) = \frac{1}{1+\theta}\exp\Big(-\frac{\theta\,u}{(1+\theta)\,m}\Big)$$

Avec placement dans l'actif, la réserve suit entre deux sinistres $dR_t = c\,dt + R_t(\mu\,dt + \sigma\,dW_t)$ et diminue de $Y_i$ à chaque sinistre. Le placement sans risque correspond à $\mu = r,\ \sigma = 0$.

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
