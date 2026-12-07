"""Paramètres de référence d'un REP 900 MWe (ordres de grandeur, unités SI)."""

# --- Cœur ---
P_TH = 2785e6                 # puissance thermique du cœur [W]
P_PRIMAIRE = 155e5            # pression primaire [Pa]
T_ENTREE = 286 + 273.15       # température d'entrée cœur [K]
T_SORTIE = 323 + 273.15       # température de sortie cœur [K]

N_ASSEMBLAGES = 157           # nombre d'assemblages [-]
N_CRAYONS_PAR_ASSEMBLAGE = 264  # crayons combustible par assemblage 17x17 [-]
H_ACTIVE = 3.66               # hauteur active du combustible [m]

# --- Géométrie du crayon et du réseau ---
D_GAINE = 9.5e-3              # diamètre extérieur de la gaine [m]
E_GAINE = 0.57e-3             # épaisseur de la gaine [m]
D_PASTILLE_UO2 = 8.19e-3      # diamètre de la pastille UO2 [m]
PAS = 12.6e-3                 # pas du réseau carré [m]

# --- Propriétés des matériaux ---
K_GAINE = 16.0                # conductivité thermique du Zircaloy [W/m/K] (ordre de grandeur vers 350 °C)
H_JEU = 5700.0                # conductance du jeu pastille-gaine rempli d'hélium [W/m²/K]
                              # (valeur classique des manuels pour un combustible neuf : 5 000 à 6 000)
K_UO2 = 3.0                   # conductivité moyenne de l'UO2 [W/m/K] (modèle simple de la séance 3)
                              # Le calcul nominal utilise maintenant k(T) (corrélation de Fink, uo2.py) ;
                              # K_UO2 ne sert plus qu'à comparer les deux modèles.

# --- Canal chaud (séance 4) ---
F_DELTA_H = 1.55              # facteur d'élévation d'enthalpie du canal chaud [-]
                              # = puissance du crayon le plus chargé / puissance du crayon moyen
                              # (limite classique des spécifications techniques d'un REP 900 MWe)
