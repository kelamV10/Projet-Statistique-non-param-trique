# Estimation non paramétrique sous censure à droite

Projet de statistique non paramétrique (M2) : estimation par projection d'une fonction liée au risque instantané, à partir de données de survie censurées à droite. Tout est en Python, dans le notebook [`projet.ipynb`](projet.ipynb).

## Le problème

On veut étudier des durées positives $X_1, \dots, X_n$ i.i.d., de densité $f$ et de fonction de survie $S$. Ces durées ne sont pas observées directement : elles sont **censurées à droite** par des variables $C_i$ indépendantes des $X_i$, de fonction de survie $S_C$. On observe seulement

$$Z_i = \min(X_i, C_i), \qquad \delta_i = \mathbf 1_{\{X_i \le C_i\}},$$

c'est-à-dire la durée observée et un indicateur qui vaut 1 si la vraie durée a été vue.

L'objectif final est le **risque instantané** $r = f / S$. On estime d'abord la fonction

$$\psi = f \cdot S_C,$$

par projection sur une base orthonormée $(\varphi_j)_{1 \le j \le D}$ de $L^2([0, a])$ :

$$\hat\psi_D(x) = \sum_{j=1}^{D} \hat b_j\, \varphi_j(x), \qquad \hat b_j = \frac1n \sum_{i=1}^n \delta_i\, \varphi_j(Z_i).$$

Deux bases sont comparées : la **base trigonométrique** et la **base d'histogrammes**.

## Modèles simulés

$n = 1000$ observations, censure $C \sim \mathcal E$ de moyenne $\lambda$.

| | Loi de $X$ | $\lambda$ | Intervalle | Proportion non censurée (théorique) | Proportion non censurée (simulée) |
|---|---|---|---|---|---|
| Modèle 1 | $\gamma(4, 1)$ | 10 | $[0, 12]$ | 0,683 | 0,685 |
| Modèle 2 | $0{,}4\,\gamma(2, 1/2) + 0{,}6\,\gamma(16, 1/4)$ | 4 | $[0, 6]$ | 0,544 | 0,539 |

La proportion théorique vient de $P(\delta = 1) = \mathbb E[e^{-X/\lambda}]$, c'est-à-dire la transformée de Laplace de $X$ en $1/\lambda$.

## Résultats

### Estimées de $\psi$ dans les deux bases

Base trigonométrique ($D = 9$) et histogrammes à 15 cases :

![Estimées de psi](figures/q3_psi_trig_hist.png)

### Influence de la dimension $D$ (base trigonométrique)

![D = 3, 5, 7, 9](figures/q4_trig_D_3_5_7_9.png)

Pour $D$ petit, l'estimée est trop lisse : le biais domine. Quand $D$ augmente, elle suit mieux $\psi$, puis commence à osciller : la variance domine. C'est le compromis biais-variance du risque quadratique intégré.

### Choix de la dimension

Risque quadratique intégré moyen (200 répétitions) en fonction de $D$, calculé avec la vraie $\psi$ (choix « oracle ») :

![Risque en fonction de D](figures/q5_risque_vs_D.png)

| | $D$ oracle | Risque minimal |
|---|---|---|
| Modèle 1 | 9 | $4{,}9 \cdot 10^{-4}$ |
| Modèle 2 | 16 | $1{,}8 \cdot 10^{-3}$ |

Cinq estimations issues d'échantillons indépendants, avec la dimension oracle :

![Cinq échantillons](figures/q5_cinq_echantillons.png)

### Sélection automatique de $D$

En pratique, $\psi$ est inconnue. On sélectionne $D$ par contraste pénalisé :

$$\hat D = \arg\min_{1 \le D \le \lfloor\sqrt n\rfloor} \left\{ -\|\hat\psi_D\|^2 + \kappa \left(\frac1n \sum_{i=1}^n \delta_i\right) \frac{D}{a\,n} \right\}.$$

Avec $\kappa = 2$, sur 100 répétitions :

| | $\hat D$ moyen | Écart-type |
|---|---|---|
| Modèle 1 | 9,25 | 2,84 |
| Modèle 2 | 15,21 | 3,67 |

Les dimensions sélectionnées sont proches des dimensions oracle (9 et 16), sans utiliser la vraie fonction.

Effet de $\kappa$ sur l'erreur obtenue (rapport à l'erreur oracle minimale, 100 répétitions) :

| $\kappa$ | 0,5 | 1 | 2 | 3 | 4 | 6 | 10 |
|---|---|---|---|---|---|---|---|
| Modèle 1 | 3,33 | 2,67 | 1,49 | 1,51 | 1,47 | 2,07 | 2,58 |
| Modèle 2 | 1,54 | 1,42 | 1,16 | 1,22 | 1,30 | 1,41 | 1,95 |

Une pénalité trop faible ($\kappa < 2$) choisit des dimensions trop grandes, une pénalité trop forte des dimensions trop petites. $\kappa = 2$, la valeur suggérée par la théorie, est parmi les meilleurs choix sur les deux modèles.

## Ce qui n'est pas traité

- L'estimateur de $r = f/S$ déduit de $\hat\psi_D$ et sa comparaison avec le cas sans censure.
- L'estimateur direct de $r$ par minimisation d'un contraste des moindres carrés.

## Lancer le notebook

```
pip install -r requirements.txt
jupyter notebook projet.ipynb
```

La graine est fixée (`np.random.default_rng(2026)`), donc les résultats sont reproductibles.

---

Malek
