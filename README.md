# Modélisation thermo-hydraulique d'un canal chaud de REP

> **Jusqu'où chauffe un crayon de combustible nucléaire, et quelle marge reste-t-il avant la crise d'ébullition ?**
>
> Ce projet répond à cette question pas à pas, en Python, pour un réacteur à eau pressurisée (REP) de 900 MWe :
> on part des données globales du cœur et on remonte le chemin de la chaleur, de l'eau jusqu'au centre de la pastille d'uranium.

![Python](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-calcul-013243?logo=numpy&logoColor=white)
![Matplotlib](https://img.shields.io/badge/Matplotlib-figures-11557c)
![CoolProp](https://img.shields.io/badge/CoolProp-propri%C3%A9t%C3%A9s%20de%20l'eau-2c7fb8)
![Statut](https://img.shields.io/badge/statut-termin%C3%A9-2e7d32)

---

## Sommaire

- [Le problème en une image](#le-problème-en-une-image)
- [Les chiffres clés obtenus](#les-chiffres-clés-obtenus)
- [Démarche](#démarche)
  - [1. Géométrie et débit du sous-canal](#1-géométrie-et-débit-du-sous-canal)
  - [2. Profil axial de puissance et de température](#2-profil-axial-de-puissance-et-de-température)
  - [3. Températures dans l'épaisseur du crayon](#3-températures-dans-lépaisseur-du-crayon)
  - [3 bis. Conductivité de l'UO₂ variable avec la température](#3-bis-conductivité-de-luo₂-variable-avec-la-température)
  - [4. Canal chaud](#4-canal-chaud)
  - [5. Crise d'ébullition et DNBR](#5-crise-débullition-et-dnbr)
  - [6. Études de sensibilité](#6-études-de-sensibilité)
- [Ce que les résultats racontent](#ce-que-les-résultats-racontent)
- [Hypothèses du modèle](#hypothèses-du-modèle)
- [Feuille de route](#feuille-de-route)
- [Lancer le code](#lancer-le-code)
- [Organisation du dépôt](#organisation-du-dépôt)

---

## Le problème en une image

Un cœur de REP 900 MWe contient **157 assemblages** de **264 crayons** chacun, soit **41 448 crayons** de 3,66 m de haut.
Chaque crayon est un empilement de pastilles d'oxyde d'uranium (UO₂) enfermées dans une gaine en alliage de zirconium.
L'eau du circuit primaire, maintenue liquide à **155 bar**, monte entre les crayons et emporte la chaleur produite par la fission.

On n'étudie pas tout le cœur : on isole **un sous-canal**, le volume d'eau compris entre 4 crayons voisins.
C'est le motif élémentaire du réseau, et il correspond exactement à un crayon.

```
        Vue de dessus du réseau                Coupe d'un crayon (de l'extérieur vers le centre)

     ●─────────●─────────●                     eau (286 → 323 °C)
     │░░░░░░░░░│         │                       │  convection
     │░░░░░░░░░│         │                       ▼
     ●─────────●─────────●                     gaine en Zircaloy (0,57 mm)
     │         │         │                       │  conduction
     │         │         │                       ▼
     ●─────────●─────────●                     jeu rempli d'hélium
                                                 │  conduction + rayonnement
  ● crayon Ø 9,5 mm   pas = 12,6 mm              ▼
  ░ un sous-canal                              pastille UO₂ (Ø 8,19 mm) : la chaleur naît ici
```

**Le fil conducteur :** la seule température imposée est celle de l'eau à l'entrée du cœur (286 °C).
On suit donc la chaleur **à l'envers**, couche par couche, de l'eau vers le combustible :

```mermaid
flowchart LR
    A["Données du cœur<br/>2 785 MW · 155 bar"] --> B["Débit et<br/>échange convectif"]
    B --> C["Profil axial<br/>q'(z), T_eau(z)"]
    C --> D["T paroi"]
    D --> E["T gaine<br/>intérieure"]
    E --> F["T surface<br/>pastille"]
    F --> G["T centre<br/>UO₂"]
    C --> H["Canal chaud<br/>DNBR"]

    classDef done fill:#2e7d32,color:#fff,stroke:#1b5e20
    classDef todo fill:#eeeeee,color:#555,stroke:#999,stroke-dasharray:4 3
    class A,B,C,D,E,F,G,H done
```

<sub>En vert : déjà calculé. En gris : à venir.</sub>

---

## Les chiffres clés obtenus

| Grandeur | Valeur | Ce que ça veut dire |
|---|---|---|
| Débit d'eau dans le cœur | **13 381 kg/s** (≈ 48 000 t/h) | ≈ 19 m³ d'eau par seconde : une piscine olympique en un peu plus de 2 minutes |
| Vitesse de l'eau entre les crayons | **5,1 m/s** | Environ 18 km/h, dans un canal de 12 mm |
| Nombre de Reynolds | **5·10⁵** | Écoulement très turbulent : l'eau est fortement brassée |
| Coefficient d'échange gaine → eau | **37 kW/m²/K** | Des centaines à des milliers de fois plus que l'air (10-100 W/m²/K) |
| Puissance linéique moyenne / max | **18,4 / 28,8 kW/m** | Un mètre de crayon dégage autant que 12 à 19 radiateurs électriques de 1,5 kW |
| Température max de la paroi de la gaine | **336,5 °C** à z = +0,67 m | Sous la saturation (344,8 °C) : pas d'ébullition sur le crayon moyen |
| Température max à l'intérieur de la gaine | **370,4 °C** à z = +0,30 m | 37 K de plus à travers seulement 0,57 mm de métal |
| Température max à la surface de la pastille | **565,2 °C** à z = +0,08 m | Près de 200 K perdus dans un jeu d'hélium de moins de 0,1 mm : la plus grosse résistance thermique hors combustible |
| Température max au centre de la pastille | **1 335 °C** à z = +0,03 m | 770 K de plus dans 4 mm d'UO₂ (conductivité $k(T)$ variable), mais encore loin de la fusion (≈ 2 840 °C) |
| Crayon le plus chargé ($F_{\Delta H}$ = 1,55) | **44,7 kW/m**, paroi à **347,1 °C**, centre à **2 182 °C** | Ébullition nucléée sur 52 % de la hauteur : la paroi se cale 2 K au-dessus de la saturation (344,8 °C) |
| **DNBR minimal** (canal chaud, W-3) | **2,65** à z = +0,62 m | Le flux critique vaut 2,65 fois le flux réel : marge large face à la limite de 1,3 |

> **Contrôle de cohérence :** le profil de température calculé retombe exactement sur **286,0 °C** en bas et **323,0 °C** en haut du cœur.
> Le bilan d'énergie est donc juste de bout en bout.

---

## Démarche

### 1. Géométrie et débit du sous-canal

📄 [`src/geometrie.py`](src/geometrie.py)

| Grandeur | Formule | Résultat |
|---|---|---|
| Section de passage | $A = p^2 - \dfrac{\pi D^2}{4}$ | 87,9 mm² |
| Diamètre hydraulique | $D_h = \dfrac{4A}{\pi D}$ | 11,78 mm |
| Puissance linéique moyenne | $q'_{moy} = \dfrac{P_{th}}{N_{crayons}\, H}$ | 18,4 kW/m |
| Débit du cœur (bilan d'énergie) | $\dot m = \dfrac{P_{th}}{h_{sortie} - h_{entree}}$ | 13 381 kg/s |
| Débit par sous-canal | $\dot m_{sc} = \dot m / N_{crayons}$ | 0,323 kg/s |
| Reynolds | $Re = \dfrac{\rho v D_h}{\mu}$ | 5,0·10⁵ |
| Nusselt (Dittus-Boelter) | $Nu = 0{,}023\, Re^{0,8}\, Pr^{0,4}$ | 786 |
| Coefficient d'échange | $h_{conv} = \dfrac{Nu\, k}{D_h}$ | 37,2 kW/m²/K |

**Pourquoi l'enthalpie plutôt que $c_p \Delta T$ ?** À 155 bar et près de 300 °C, la capacité thermique de l'eau varie fortement quand on s'approche de la saturation.
Les enthalpies données par [CoolProp](http://www.coolprop.org/) en tiennent compte exactement, sans avoir à choisir un $c_p$ moyen.

### 2. Profil axial de puissance et de température

📄 [`src/profil_axial.py`](src/profil_axial.py)

Les neutrons s'échappent par le haut et le bas du cœur : la puissance est donc maximale au milieu.
Pour un cœur homogène, la théorie de la diffusion donne un profil en **cosinus** (z = 0 au milieu du cœur) :

$$
q'(z) = q'_{max} \cos\left(\frac{\pi z}{H}\right), \qquad q'_{max} = \frac{\pi}{2}\, q'_{moy}
$$

Le facteur $\pi/2$ vient du fait que la moyenne d'un cosinus sur une demi-période vaut $2/\pi$ de son maximum.

Un bilan d'énergie sur une tranche d'épaisseur $dz$ ($\dot m_{sc}\, dh = q'(z)\, dz$), intégré depuis le bas du cœur, donne l'enthalpie de l'eau,
que CoolProp convertit ensuite en température :

$$
h(z) = h_{entree} + \frac{q'_{max}\, H}{\pi\, \dot m_{sc}} \left[\sin\left(\frac{\pi z}{H}\right) + 1\right]
$$

![Profil axial de puissance et de température de l'eau](figures/profil_axial.png)

**Lecture :** la température de l'eau trace une courbe en **S**. Elle monte vite au milieu, où la puissance est forte, et presque plus aux extrémités, où le flux est quasi nul.

> 🔎 **Un détail qui ne trompe pas :** au milieu du cœur, l'eau est à **305,4 °C**, et non à la moyenne arithmétique 304,5 °C.
> À mi-hauteur, l'eau a reçu la moitié de la puissance : c'est son **enthalpie** qui vaut la moyenne, pas sa température.
> Comme $c_p$ augmente avec T, la seconde moitié de l'énergie fait moins monter la température que la première.

### 3. Températures dans l'épaisseur du crayon

📄 [`src/radial.py`](src/radial.py)

À chaque cote $z$, on ajoute l'écart de température nécessaire pour faire traverser la puissance $q'(z)$ à chaque couche :

```
T_eau ──(+ΔT convection)──► T_paroi ──(+ΔT gaine)──► T_gaine_int ──(+ΔT jeu)──► T_surface_UO₂ ──(+ΔT pastille)──► T_centre
                ✅                          ✅                            ✅                            ✅
```

| Étape | Modèle | Résultat (maximum) |
|---|---|---|
| Convection eau → gaine | Loi de Newton $\Delta T = \dfrac{q'}{h_{conv}\, \pi D}$, avec $h_{conv}(z)$ recalculé en chaque point à partir des propriétés locales de l'eau | $h_{conv}$ de 36 à 39 kW/m²/K · $\Delta T$ = 26 K · **T_paroi = 336,5 °C** |
| Conduction dans la gaine | Cylindre creux : $\Delta T = \dfrac{q'}{2\pi k}\ln\dfrac{r_{ext}}{r_{int}}$ ($k$ = 16 W/m/K) | $\Delta T$ = 36,7 K · **T_gaine_int = 370,4 °C** |
| Jeu pastille-gaine (hélium, 85 µm à froid) | Conductance globale : $\Delta T = \dfrac{q'}{h_{jeu}\, \pi D_{pastille}}$ ($h_{jeu}$ = 5 700 W/m²/K) | $\Delta T$ = 196,6 K · **T_surface_pastille = 565,2 °C** |
| Conduction dans la pastille (source de chaleur interne) | Cylindre plein avec source uniforme : $\Delta T = \dfrac{q'}{4\pi k_{UO_2}}$ ($k$ = 3 W/m/K), puis $k(T)$ variable (voir 3 bis) | $k$ constant : $\Delta T$ = 764,9 K · T_centre = 1 329,7 °C <br> $k(T)$ : $\Delta T$ = 770,3 K · **T_centre = 1 335,2 °C** |

**D'où vient le logarithme ?** Dans un cylindre, la même puissance traverse des surfaces de plus en plus grandes ($2\pi r$ par mètre) quand le rayon augmente.
Le gradient de température est donc plus fort côté intérieur, et l'intégration de $1/r$ fait apparaître un $\ln$.

**Et pourquoi pas de logarithme dans la pastille ?** Ici, la chaleur **naît** dans le volume : à travers le cylindre de rayon $r$ ne passe que la chaleur produite à l'intérieur, proportionnelle à $r^2$.
Le gradient vaut $\dfrac{dT}{dr} = -\dfrac{q''' r}{2k}$, son intégration donne un profil **parabolique**, et l'écart centre-surface $q'/(4\pi k)$ ne dépend même pas du diamètre de la pastille.

![Températures du crayon moyen le long du cœur](figures/profil_radial.png)

**Lecture :** chaque courbe est une couche du crayon, de l'eau (à gauche) au centre de la pastille (à droite). Les points marquent le maximum de chaque couche : ils descendent vers le milieu du cœur.

---

### 3 bis. Conductivité de l'UO₂ variable avec la température

📄 [`src/uo2.py`](src/uo2.py)

Prendre $k_{UO_2}$ = 3 W/m/K constant est commode, mais faux : la conductivité de l'UO₂ **baisse fortement quand la température monte**
(≈ 4,3 W/m/K vers 500 °C, ≈ 2,1 W/m/K vers 1 700 °C). Le centre de la pastille, la zone la plus chaude, est donc aussi celle qui conduit le moins bien.
On utilise la corrélation de **Fink (2000)**, recommandée par l'AIEA pour l'UO₂ à 95 % de la densité théorique ($t = T/1000$, $T$ en K) :

$$
k(T) = \underbrace{\frac{100}{7{,}5408 + 17{,}692\,t + 3{,}6142\,t^2}}_{\text{phonons}} + \underbrace{\frac{6400}{t^{5/2}}\exp\left(-\frac{16{,}35}{t}\right)}_{\text{électrons}}
$$

**Intégrale de conductivité.** Le bilan sur un cylindre de rayon $r$ reste $-k(T)\,2\pi r\,\dfrac{dT}{dr} = q''' \pi r^2$, mais on ne peut plus sortir $k$ de l'intégrale.
On regroupe $k\,dT$ d'un côté et $r\,dr$ de l'autre :

$$
\int_{T_{surf}}^{T_{centre}} k(T)\,dT = \frac{q'}{4\pi}
$$

C'est la même relation qu'avant ($k$ constant donne $k\,\Delta T = q'/4\pi$). On calcule une fois pour toutes la primitive $F(T) = \int k\,dT$ (méthode des trapèzes),
puis $T_{centre} = F^{-1}\big(F(T_{surf}) + q'/4\pi\big)$ par interpolation. Contrôle : $\int k\,dT$ de 0 °C à la fusion vaut **90 W/cm**, l'ordre de grandeur classique de la littérature.

| Crayon (cote la plus chaude) | T surface pastille | T centre, $k$ = 3 | T centre, $k(T)$ | Écart | $k$ moyen équivalent |
|---|---|---|---|---|---|
| Moyen (28,8 kW/m) | 565 °C | 1 330 °C | **1 335 °C** | +6 K | 2,98 W/m/K |
| Chaud (44,7 kW/m) | 709 °C | 1 894 °C | **2 182 °C** | **+288 K** | 2,41 W/m/K |

![Conductivité de l'UO₂ et profil radial dans la pastille](figures/conductivite_uo2.png)

**Lecture :** pour le crayon moyen, la valeur de 3 W/m/K tombait par chance sur la bonne moyenne entre 565 et 1 335 °C : les deux modèles coïncident.
Pour le crayon chaud, la pastille monte dans la zone où $k$ ≈ 2 W/m/K : $k$ constant **sous-estimait la température centrale de près de 300 K**, donc dans le sens non conservatif.
Le profil n'est plus une parabole : il est plus plat près de la surface (où $k$ est grand) et plus pentu vers le centre.
À température de surface inchangée, le centre du crayon chaud fondrait vers **66 kW/m**, soit environ 1,5 fois sa puissance nominale.

---

### 4. Canal chaud

📄 [`src/canal_chaud.py`](src/canal_chaud.py)

La sûreté ne se joue pas sur le crayon moyen, mais sur **le crayon le plus chargé du cœur**.
On le décrit avec des **facteurs de point chaud** :

| Facteur | Définition | Valeur |
|---|---|---|
| $F_{\Delta H}$ | puissance du crayon le plus chargé / crayon moyen (effet radial) | 1,55 |
| $F_z$ | pic axial / moyenne axiale ($\pi/2$ pour un cosinus) | 1,571 |
| $F_q = F_{\Delta H}\, F_z$ | pic local de puissance / moyenne du cœur | 2,43 |

Le crayon chaud garde la forme en cosinus, avec une puissance $F_{\Delta H}$ fois plus forte (**q'_max = 44,7 kW/m**).
Son sous-canal a le même débit que le sous-canal moyen et n'échange rien avec ses voisins (hypothèse conservative) : l'eau y reçoit $F_{\Delta H}$ fois plus de chaleur,
$h_{chaud}(z) = h_{entree} + F_{\Delta H}\,[h(z) - h_{entree}]$. On réapplique ensuite le calcul couche par couche de la séance 3.

L'eau du canal chaud reste liquide en moyenne (titre en sortie −0,045). Mais avec Dittus-Boelter, **la paroi dépasserait la saturation de 16 K** (360,9 °C).
Des bulles se forment alors sur la gaine et se recondensent dans l'eau plus froide : c'est l'**ébullition nucléée sous-refroidie**.
Elle n'est pas dangereuse en soi : elle **améliore** l'échange de chaleur, et Dittus-Boelter (établi sans bulles) n'est plus valable.

**Correction par Jens-Lottes.** En ébullition nucléée, l'écart entre la paroi et la saturation ne dépend que du flux et de la pression :

$$
T_{paroi} - T_{sat} = 25\, \left(q''\,[\mathrm{MW/m^2}]\right)^{0,25} \exp\left(-\frac{P\,[\mathrm{bar}]}{62}\right)
$$

Le mécanisme qui refroidit le mieux l'emporte : on garde la plus basse des deux températures (sans ébullition ou Jens-Lottes).
À 155 bar, $\exp(-155/62) \approx 0{,}08$ : avec $q''_{max}$ = 1,50 MW/m², la paroi ne dépasse T_sat que de **2,3 K**.

| Grandeur | Crayon moyen | Crayon chaud |
|---|---|---|
| Eau en sortie | 323,0 °C | **339,5 °C** (5,2 K sous la saturation) |
| Paroi de la gaine (max) | 336,5 °C | **347,1 °C** à z ≈ 0 (360,9 °C sans ébullition) |
| Zone d'ébullition nucléée | aucune | **z = −0,29 m à +1,59 m** (52 % de la hauteur) |
| Surface de la pastille (max) | 565,2 °C | **708,7 °C** |
| Centre de la pastille (max), $k(T)$ | 1 335,2 °C | **2 182,5 °C** (1 894 °C avec $k$ = 3 W/m/K constant) |

![Canal chaud](figures/canal_chaud.png)

**Lecture :** dans la zone orangée, la paroi est « collée » à la saturation, quelle que soit la température de l'eau.
Son maximum revient donc **au milieu du cœur** (z ≈ 0), là où le flux est le plus fort, alors que sans ébullition il était à z = +0,60 m.
Le crayon chaud reste refroidi efficacement ; la vraie question de sûreté est la **crise d'ébullition**.

---

### 5. Crise d'ébullition et DNBR

📄 [`src/dnbr.py`](src/dnbr.py)

Si le flux devient trop fort, les bulles se rejoignent en un **film de vapeur** sur la gaine : l'échange s'effondre et la gaine surchauffe brutalement.
C'est la **crise d'ébullition** (DNB). La marge se mesure par le rapport

$$
DNBR(z) = \frac{q''_{critique}(z)}{q''(z)}
$$

qui doit rester au-dessus d'une limite de conception (**1,3** avec la corrélation W-3) pour couvrir ses incertitudes.

**Flux critique : corrélation W-3 (Tong, Westinghouse).** Elle donne $q''_{critique}$ en fonction de la pression, du débit massique $G$, du titre local $x$, du diamètre hydraulique et du sous-refroidissement à l'entrée.
Elle a été établie en unités anglo-saxonnes : `dnbr.py` convertit les données à l'entrée de la fonction, et tout le reste reste en SI.
Pour un flux non uniforme, on divise par le **facteur de forme F de Tong** : la crise dépend aussi de la chaleur reçue en amont, avec une « mémoire » qui s'efface exponentiellement.

| Paramètre | Valeur | Domaine de W-3 |
|---|---|---|
| Pression | 2 248 psia | 1 000 à 2 300 ✅ |
| Débit massique $G$ | 3 674 kg/m²/s = 2,71·10⁶ lbm/h/ft² | 1 à 5·10⁶ ✅ |
| Diamètre hydraulique | 0,464 pouce | 0,2 à 0,7 ✅ |
| Titre $x$ (canal chaud) | −0,38 à −0,045 | −0,15 à +0,15 : ✅ seulement au-dessus de z = +0,43 m |

| | DNBR min (W-3 uniforme) | DNBR min (W-3 + F) | Position |
|---|---|---|---|
| Canal moyen | 5,23 | 5,13 | z = +0,32 m (⚠ hors domaine : x = −0,24) |
| **Canal chaud** | 2,77 | **2,65** | **z = +0,62 m** (x = −0,13, dans le domaine) |

![DNBR](figures/dnbr.png)

**Lecture :** au point le plus défavorable du canal chaud, le flux critique (3,43 MW/m²) vaut **2,65 fois** le flux réel (1,29 MW/m²) : la marge à la crise est large en fonctionnement nominal.
Le minimum n'est **ni au milieu** (flux max) **ni en haut** (eau la plus chaude) : le flux critique baisse quand l'eau se rapproche de la saturation, et le flux réel baisse au-dessus du milieu. Le rapport des deux est minimal entre les deux.
Le facteur F réduit le DNBR d'environ 5 % et déplace le minimum vers le haut : un profil en cosinus est plus pénalisant qu'un flux uniforme de même valeur locale.

---

### 6. Études de sensibilité

📄 [`src/sensibilite.py`](src/sensibilite.py)

Un résultat isolé ne dit pas **à quoi** la sûreté est sensible. On refait donc toute la chaîne du canal chaud en changeant **un seul paramètre à la fois** autour du point nominal.
Le débit est imposé par les pompes primaires : on le garde fixe (sauf quand c'est lui qu'on fait varier), et c'est la température de sortie qui s'ajuste.

![Sensibilité](figures/sensibilite.png)

| Cas (canal chaud) | T eau sortie | T centre max | DNBR min |
|---|---|---|---|
| **Nominal** | **339,5 °C** | **2 182 °C** | **2,65** |
| Puissance −10 % / +10 % | 335,2 / 343,5 °C | 1 958 / 2 389 °C | 3,18 / **2,21** |
| Débit −10 % / +10 % | 343,9 / 335,7 °C | 2 182 / 2 182 °C | **2,32** / 2,97 |
| T entrée 281 / 291 °C | 336,2 / 342,8 °C | 2 182 / 2 182 °C | 2,90 / **2,40** |
| $F_{\Delta H}$ 1,45 / 1,65 | 336,8 / 342,1 °C | 2 040 / 2 318 °C | 2,98 / **2,36** |
| Conductance du jeu ÷2 / ×1,5 | inchangée | **2 573** / 2 011 °C | inchangé |
| Conductivité $k_{UO_2}(T)$ −15 % / +15 % | inchangée | **2 448** / 1 969 °C | inchangé |

**Ce que la figure montre :**

- **Les deux marges ne dépendent pas des mêmes paramètres.** Le DNBR dépend de l'**eau** (puissance, débit, température d'entrée, $F_{\Delta H}$). La température du combustible dépend surtout du **crayon** (jeu, conductivité de l'UO₂, puissance).
- **Le débit et la température d'entrée ne changent pas la température du combustible.** Dans la zone qui bout, la paroi est calée à T_sat + 2 K (Jens-Lottes), quelle que soit l'eau. Toute la chaîne radiale part donc de la même paroi.
- **Le paramètre le plus pénalisant pour le DNBR est la puissance** (+10 % → −0,44). C'est pourquoi les transitoires de surpuissance et de perte de débit sont les scénarios de dimensionnement vis-à-vis de la crise d'ébullition.
- **Le paramètre le plus pénalisant pour le combustible est le jeu pastille-gaine** (conductance ÷2 → +391 K), devant la conductivité de l'UO₂ (−15 % → +265 K) : c'est ce qui justifie les modèles fins de jeu dans les codes combustible.
  Le cas « jeu ÷2 » amène le centre à **2 573 °C**, à moins de 300 K de la fusion : avec $k(T)$, la marge combustible du crayon chaud est bien plus faible qu'avec $k$ constant.
- Même dans le pire cas étudié, le DNBR reste à **2,21**, loin de la limite de 1,3. Les cas les plus favorables (x légèrement < −0,15 au minimum) sont un peu hors du domaine de W-3 : leur DNBR est extrapolé.

---

## Ce que les résultats racontent

Le résultat le plus intéressant à ce stade n'est pas une valeur, mais **l'endroit où se trouve le point le plus chaud.**

- **L'eau** est la plus chaude **en haut** du cœur (elle a tout reçu).
- **Le flux de chaleur** est le plus fort **au milieu**.
- Chaque température du crayon additionne les deux effets : $T = T_{eau}(z) + \Delta T(q'(z))$.

Son maximum se trouve donc **entre le milieu et le haut**, et il **descend vers le milieu** à mesure qu'on s'enfonce dans le crayon,
car les écarts proportionnels à $q'$ prennent de plus en plus de poids face à la température de l'eau :

| Température | Position du maximum |
|---|---|
| Eau | z = +1,83 m (sortie du cœur) |
| Paroi de la gaine | z = +0,67 m |
| Face intérieure de la gaine | z = +0,30 m |
| Surface de la pastille | z = +0,08 m |
| Centre de la pastille | z = +0,03 m |
| **DNBR minimal** (canal chaud) | z = +0,62 m |

C'est exactement pourquoi l'analyse de sûreté ne peut pas se contenter de regarder « le haut » ou « le milieu » du cœur :
chaque critère (température du combustible, marge à l'ébullition) a son propre point critique.

---

## Hypothèses du modèle

Un modèle n'a de valeur que si l'on sait ce qu'il néglige.

| Hypothèse | Justification | Limite / amélioration possible |
|---|---|---|
| Crayon et sous-canal **moyens** | Première étape, avant le canal chaud | Facteurs de point chaud $F_{\Delta H}$, $F_q$ (feuille de route) |
| Sous-canal **isolé**, sans échange avec ses voisins | Simple, et conservatif pour le canal chaud | Mélange turbulent entre sous-canaux (codes COBRA, FLICA) |
| Profil de puissance en **cosinus** symétrique | Solution théorique du cœur homogène | Profil réel aplati et déformé par les barres de commande et l'usure du combustible |
| Ébullition nucléée par **Jens-Lottes**, avec bascule nette (minimum des deux températures) | Corrélation simple et classique pour l'eau sous pression | Transition progressive (Bergles-Rohsenow pour le début d'ébullition, Chen pour la superposition) |
| Flux critique par **W-3** avec facteur F de Tong, sans correction de grilles | Corrélation de référence historique des REP Westinghouse | Corrélations plus récentes (WRB-1, FC-2000…), effet des grilles de mélange ; le bas du canal est hors domaine (x < −0,15) mais la marge y est très grande |
| Corrélation de **Dittus-Boelter** | Classique en convection forcée turbulente, $Re > 10^4$ | Établie pour des tubes ronds ; corrections existantes pour les faisceaux de crayons (Weisman) |
| **Pression constante** (pas de pertes de charge) | $\Delta P_{cœur}$ ≈ 1-2 bar, négligeable devant 155 bar | Effet très faible sur les propriétés de l'eau |
| Conductivité de la gaine **constante** | Varie peu entre 330 et 370 °C | Corrélation $k(T)$ du Zircaloy |
| Conductance du jeu **constante** (5 700 W/m²/K) | Valeur classique pour un combustible neuf | Le jeu se referme avec l'irradiation (gonflement de la pastille, fluage de la gaine) et les gaz de fission dégradent l'hélium : modèles de type Ross-Stoute |
| Conductivité de l'UO₂ par la corrélation de **Fink** (combustible neuf, 95 % de la densité théorique) | ✅ $k(T)$ et intégrale de conductivité $\int k\,dT = q'/4\pi$ (remplace $k$ = 3 W/m/K constant) | Dégradation de $k$ avec le taux de combustion (produits de fission, porosité) et restructuration de la pastille à haute température |
| **Pas de conduction axiale** dans le crayon | Crayon très élancé (3,66 m pour 9,5 mm) : gradients radiaux ≫ axiaux | — |
| **Régime permanent** | Fonctionnement nominal | Simulation de transitoires (feuille de route) |

---

## Feuille de route

- [x] **Séance 1** : géométrie du sous-canal, débit par bilan d'énergie, Reynolds, coefficient d'échange
- [x] **Séance 2** : profil axial de puissance en cosinus et échauffement de l'eau, figure
- [x] **Séance 3** : températures radiales jusqu'au centre du combustible
  - [x] convection eau → paroi de la gaine
  - [x] conduction dans la gaine
  - [x] jeu pastille-gaine rempli d'hélium
  - [x] conduction dans la pastille d'UO₂ avec source de chaleur interne → **température au centre**
- [x] **Séance 4** : canal chaud et sûreté
  - [x] facteurs de point chaud ($F_{\Delta H}$, $F_q$) et températures du crayon chaud
  - [x] détection de l'ébullition sur le canal le plus chargé (la paroi dépasse $T_{sat}$)
  - [x] température de paroi en ébullition nucléée (Jens-Lottes)
  - [x] flux critique (W-3 + facteur F de Tong) et **DNBR minimal** (marge à la crise d'ébullition)
- [x] **Séance 5** : synthèse, études de sensibilité, figures finales, documentation
- [ ] **Pour aller plus loin**
  - [x] conductivité de l'UO₂ variable $k(T)$ et intégrale de conductivité
  - [ ] couplage à une cinétique ponctuelle pour simuler des transitoires
  - [ ] comparaison avec un calcul CFD (code_saturne)

---

## Lancer le code

**Prérequis :** Python 3.10 ou plus récent.

```bash
pip install -r requirements.txt
```

Les scripts s'importent les uns les autres : ils se lancent **depuis le dossier `src/`**.

```bash
cd src
python geometrie.py      # séance 1 : débits, Reynolds, coefficient d'échange
python profil_axial.py   # séance 2 : profils q'(z) et T_eau(z), enregistre figures/profil_axial.png
python radial.py         # séance 3 : températures jusqu'au centre de la pastille, enregistre figures/profil_radial.png
python canal_chaud.py    # séance 4 : crayon le plus chargé et ébullition, enregistre figures/canal_chaud.png
python dnbr.py           # séance 4 : flux critique W-3 et DNBR, enregistre figures/dnbr.png
python sensibilite.py    # séance 5 : études de sensibilité, enregistre figures/sensibilite.png
python uo2.py            # k_UO2(T) et intégrale de conductivité, enregistre figures/conductivite_uo2.png
```

Exemple de sortie de `radial.py` :

```
e_jeu (à froid) = 85 µm
h_conv min/max = 36.0 / 39.0 kW/m²/K
ΔT max =   26.0 K  ->  T paroi de la gaine      max =   336.5 °C à z = +0.67 m
ΔT max =   36.7 K  ->  T face int. de la gaine  max =   370.4 °C à z = +0.30 m
ΔT max =  196.6 K  ->  T surface de la pastille max =   565.2 °C à z = +0.08 m
ΔT max =  770.3 K  ->  T centre de la pastille  max =  1335.2 °C à z = +0.03 m
```

---

## Organisation du dépôt

```
.
├── src/
│   ├── parametres.py     # toutes les données d'entrée du REP 900 MWe, en unités SI
│   ├── geometrie.py      # sous-canal, débits, Reynolds, Dittus-Boelter
│   ├── profil_axial.py   # q'(z) en cosinus, T_eau(z) par bilan d'enthalpie
│   ├── radial.py         # températures de paroi, de gaine, de la pastille et du centre
│   ├── uo2.py            # conductivité k(T) de l'UO2 et intégrale de conductivité
│   ├── canal_chaud.py    # facteurs de point chaud, crayon le plus chargé, ébullition
│   ├── dnbr.py           # flux critique (W-3) et DNBR
│   └── sensibilite.py    # études de sensibilité (un paramètre à la fois)
├── figures/
│   ├── profil_axial.png
│   ├── profil_radial.png
│   ├── canal_chaud.png
│   ├── dnbr.png
│   ├── sensibilite.png
│   └── conductivite_uo2.png
├── requirements.txt      # bibliothèques à installer (numpy, matplotlib, CoolProp)
└── README.md
```

**Quelques choix de conception :**

- **Une seule source de données.** Toutes les valeurs d'entrée sont dans `parametres.py`. Aucun chiffre n'est écrit en dur ailleurs : si une donnée change, elle change partout.
- **Unités SI dans tous les calculs.** Les conversions (°C, kW/m, mm) n'ont lieu qu'à l'affichage, ce qui évite les erreurs de facteur 1 000.
- **Un fichier par étape physique.** Chaque fichier importe les résultats du précédent (`from profil_axial import z, q, h, T`), au lieu de recopier des valeurs.
- **Propriétés de l'eau par CoolProp** plutôt que des valeurs de tables recopiées : elles restent précises et cohérentes à 155 bar, quelle que soit la température.

---

<sub>Projet réalisé dans le cadre de mes études à l'ESIEE. Les données sont des ordres de grandeur publics d'un REP 900 MWe et ne représentent pas une installation particulière.</sub>
