"""Séance 4, étape 1 : le canal chaud.

Le crayon moyen ne dit rien de la sûreté : c'est le crayon LE PLUS CHARGÉ du cœur
qui fixe les limites. On le décrit avec des facteurs de point chaud :
  - F_ΔH : puissance du crayon le plus chargé / puissance du crayon moyen (effet radial),
  - F_z  : pic axial / moyenne axiale (= π/2 pour un cosinus),
  - F_q  : pic local de puissance / moyenne du cœur = F_ΔH × F_z.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from CoolProp.CoolProp import PropsSI

from parametres import P_PRIMAIRE, F_DELTA_H
from geometrie import q_lin, h_entree
from profil_axial import z, q, h
from radial import temperatures_crayon, afficher, tracer, moyen

# 1. Facteurs de point chaud
F_z = np.pi / 2                       # facteur axial du profil en cosinus (q'_max / q'_moy)
F_q = F_DELTA_H * F_z                 # facteur de point chaud total

# 2. Puissance linéique du crayon chaud : même forme en cosinus, F_ΔH fois plus forte [W/m]
q_chaud = F_DELTA_H * q

# 3. Enthalpie de l'eau dans le canal chaud [J/kg]
# Hypothèse : même débit que le sous-canal moyen et aucun échange avec les voisins.
# L'eau reçoit F_ΔH fois plus de chaleur, donc son élévation d'enthalpie est F_ΔH fois plus grande :
#   h_chaud(z) = h_entree + F_ΔH × [h(z) − h_entree]
h_chaud = h_entree + F_DELTA_H * (h - h_entree)

# 4. Toutes les températures du crayon chaud (même calcul que la séance 3)
chaud = temperatures_crayon(q_chaud, h_chaud)

# 5. Saturation à 155 bar : l'eau bout-elle ?
T_sat = PropsSI('T', 'P', P_PRIMAIRE, 'Q', 0, 'Water')         # [K]
h_l_sat = PropsSI('H', 'P', P_PRIMAIRE, 'Q', 0, 'Water')       # liquide saturé [J/kg]
h_v_sat = PropsSI('H', 'P', P_PRIMAIRE, 'Q', 1, 'Water')       # vapeur saturée [J/kg]

# Titre thermodynamique : x = (h − h_l,sat) / h_lv
#   x < 0 : liquide sous-refroidi ; x = 0 : début de saturation ; x > 0 : mélange eau-vapeur
x_chaud = (h_chaud - h_l_sat) / (h_v_sat - h_l_sat)

# Zone où le calcul sans ébullition (Dittus-Boelter) dépasse la saturation
au_dessus_sat = chaud["T_paroi_mono"] > T_sat
# Zone où l'ébullition nucléée s'installe et fixe la paroi (Jens-Lottes, calculé dans radial.py)
ebullition = chaud["ebullition"]

if __name__ == "__main__":
    print(f"F_ΔH = {F_DELTA_H:.2f}   F_z = {F_z:.3f}   F_q = {F_q:.2f}")
    print(f"q'_max crayon chaud = {q_chaud.max()/1e3:.1f} kW/m  (crayon moyen : {q.max()/1e3:.1f} kW/m)")
    print()
    print(f"T_sat (155 bar)        = {T_sat - 273.15:.1f} °C")
    print(f"T eau sortie, canal chaud = {chaud['T'][-1] - 273.15:.1f} °C "
          f"(sous-refroidissement : {T_sat - chaud['T'][-1]:.1f} K)")
    print(f"Titre en sortie        = {x_chaud[-1]:.3f}  (< 0 : l'eau reste liquide en moyenne)")
    print()
    print(f"Flux max à la paroi    = {chaud['flux'].max()/1e6:.2f} MW/m²")
    print()
    if au_dessus_sat.any():
        print(f"Sans ébullition (Dittus-Boelter) : T_paroi > T_sat de z = {z[au_dessus_sat][0]:+.2f} m "
              f"à {z[au_dessus_sat][-1]:+.2f} m, max {chaud['T_paroi_mono'].max() - 273.15:.1f} °C")
    if ebullition.any():
        print(f"Ébullition nucléée (Jens-Lottes) de z = {z[ebullition][0]:+.2f} m à {z[ebullition][-1]:+.2f} m "
              f"({ebullition.mean()*100:.0f} % de la hauteur)")
        print(f"  écart paroi - T_sat = {chaud['dT_JL'][ebullition].min():.1f} à "
              f"{chaud['dT_JL'][ebullition].max():.1f} K")
        print(f"  baisse max de T_paroi par rapport à Dittus-Boelter = "
              f"{(chaud['T_paroi_mono'] - chaud['T_paroi']).max():.1f} K")
    else:
        print("Pas d'ébullition nucléée sur le crayon chaud")
    print()
    print("Températures du crayon chaud (paroi corrigée par Jens-Lottes) :")
    afficher(chaud, z)

    # Figures : à gauche le crayon chaud complet, à droite un zoom eau / paroi face à T_sat
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 6), sharey=True)

    tracer(chaud, z, f"Crayon chaud (F_ΔH = {F_DELTA_H})", ax1)

    ax2.plot(moyen["T"] - 273.15, z, color="tab:blue", ls="--", label="Eau, canal moyen")
    ax2.plot(moyen["T_paroi"] - 273.15, z, color="tab:orange", ls="--", label="Paroi, canal moyen")
    ax2.plot(chaud["T"] - 273.15, z, color="tab:blue", label="Eau, canal chaud")
    ax2.plot(chaud["T_paroi_mono"] - 273.15, z, color="tab:gray", ls="-.",
             label="Paroi, canal chaud, sans ébullition")
    ax2.plot(chaud["T_paroi"] - 273.15, z, color="tab:orange", label="Paroi, canal chaud (Jens-Lottes)")
    ax2.fill_betweenx(z, T_sat - 273.15, chaud["T_paroi"] - 273.15, where=ebullition,
                      color="tab:orange", alpha=0.25, label="Zone d'ébullition nucléée")
    ax2.axvline(T_sat - 273.15, color="tab:red", ls=":", label=f"T_sat = {T_sat - 273.15:.1f} °C")
    ax2.set_xlabel("Température [°C]")
    ax2.set_title("Eau et paroi face à la saturation")
    ax2.grid(True)
    ax2.legend()

    fig.suptitle("Canal chaud — REP 900 MWe")
    fig.tight_layout()

    dossier_figures = Path(__file__).resolve().parent.parent / "figures"
    dossier_figures.mkdir(exist_ok=True)
    fig.savefig(dossier_figures / "canal_chaud.png", dpi=150)

    plt.show()
