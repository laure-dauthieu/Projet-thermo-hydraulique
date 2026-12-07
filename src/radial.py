"""Séance 3 : températures radiales (paroi, gaine, pastille, centre) le long d'un crayon.

Le calcul est écrit sous forme de fonction, pour pouvoir l'appliquer :
  - au crayon moyen (séance 3, ci-dessous),
  - au crayon le plus chaud (séance 4, dans canal_chaud.py).
"""

import numpy as np
import matplotlib.pyplot as plt
from CoolProp.CoolProp import PropsSI

from pathlib import Path

from parametres import P_PRIMAIRE, D_GAINE, E_GAINE, K_GAINE, D_PASTILLE_UO2, H_JEU
from geometrie import A, D_h, m_sc
from profil_axial import z, q, h
from uo2 import T_centre_kT

# Rayons utiles [m]
r_ext_gaine = D_GAINE / 2
r_int_gaine = r_ext_gaine - E_GAINE
r_pastille = D_PASTILLE_UO2 / 2
e_jeu = r_int_gaine - r_pastille              # largeur du jeu à froid [m]


def temperatures_crayon(q, h, m_sc=m_sc, h_jeu=H_JEU, k_uo2=None, facteur_k=1.0):
    """Calcule toutes les températures du crayon, couche par couche, à partir de
    la puissance linéique q(z) [W/m] et de l'enthalpie de l'eau h(z) [J/kg].
    m_sc et h_jeu valent par défaut les valeurs nominales (on les change
    pour les études de sensibilité de la séance 5).
    Conductivité de l'UO2 :
      - k_uo2 = None (défaut) : k(T) variable, intégrale de conductivité (uo2.py),
        éventuellement multipliée par facteur_k ;
      - k_uo2 = nombre : k constant (modèle de la séance 3, pour comparer).
    Renvoie un dictionnaire de tableaux (températures en K)."""

    # Température de l'eau à partir de son enthalpie (CoolProp)
    T = np.array([PropsSI('T', 'H', hi, 'P', P_PRIMAIRE, 'Water') for hi in h])

    # --- Étape 1 : convection eau -> paroi de la gaine ---
    # Propriétés de l'eau en chaque z (à partir de l'enthalpie h(z))
    mu = np.array([PropsSI('V', 'H', hi, 'P', P_PRIMAIRE, 'Water') for hi in h])
    k_eau = np.array([PropsSI('L', 'H', hi, 'P', P_PRIMAIRE, 'Water') for hi in h])
    Pr = np.array([PropsSI('PRANDTL', 'H', hi, 'P', P_PRIMAIRE, 'Water') for hi in h])

    # ρv = ṁ_sc / A est constant le long du canal : seule la viscosité varie
    Re = m_sc * D_h / (A * mu)
    Nu = 0.023 * Re**0.8 * Pr**0.4            # Dittus-Boelter (fluide chauffé)
    h_conv = Nu * k_eau / D_h                 # [W/m²/K]

    # Loi de Newton : q' traverse la surface extérieure de la gaine (π D_gaine par mètre)
    T_paroi_mono = T + q / (h_conv * np.pi * D_GAINE)   # paroi sans ébullition [K]

    # --- Étape 1 bis : ébullition nucléée (corrélation de Jens-Lottes) ---
    # Si la paroi dépasse assez la saturation, des bulles naissent sur la gaine et
    # l'échange devient bien meilleur. La paroi se « cale » alors juste au-dessus de T_sat :
    #   T_paroi − T_sat = 25 · (q'' [MW/m²])^0.25 · exp(−P [bar] / 62)
    # Le mécanisme qui refroidit le mieux l'emporte : on garde la plus basse des deux valeurs.
    T_sat = PropsSI('T', 'P', P_PRIMAIRE, 'Q', 0, 'Water')                # [K]
    flux = q / (np.pi * D_GAINE)                                          # flux surfacique q'' [W/m²]
    dT_JL = 25 * (flux / 1e6)**0.25 * np.exp(-(P_PRIMAIRE / 1e5) / 62)    # [K]
    ebullition = T_paroi_mono > T_sat + dT_JL                             # zone qui bout
    T_paroi = np.where(ebullition, T_sat + dT_JL, T_paroi_mono)           # [K]
    dT_conv = T_paroi - T                                                 # écart eau -> paroi [K]

    # --- Étape 2 : conduction à travers la gaine (cylindre creux) ---
    # En régime permanent, sans source de chaleur dans la gaine, la même puissance q'
    # traverse chaque cylindre de rayon r : q' = -2π r k dT/dr.
    # On intègre de r_int à r_ext  ->  ΔT = q' / (2π k) · ln(r_ext / r_int)
    dT_gaine = q / (2 * np.pi * K_GAINE) * np.log(r_ext_gaine / r_int_gaine)   # [K]
    T_gaine_int = T_paroi + dT_gaine          # face intérieure de la gaine [K]

    # --- Étape 3 : traversée du jeu pastille-gaine (rempli d'hélium) ---
    # Le jeu est très mince (quelques dizaines de µm) : on ne le décrit pas couche par couche,
    # on le résume par une conductance globale h_jeu [W/m²/K] (conduction dans l'hélium
    # + rayonnement + contacts pastille-gaine), comme une « convection » à travers un film.
    # La chaleur traverse la surface de la pastille (π D_pastille par mètre) :
    #   ΔT_jeu = q' / (h_jeu π D_pastille)
    dT_jeu = q / (h_jeu * np.pi * D_PASTILLE_UO2)   # [K]
    T_pastille_surf = T_gaine_int + dT_jeu    # surface de la pastille d'UO2 [K]

    # --- Étape 4 : conduction dans la pastille d'UO2 (cylindre plein avec source) ---
    # Contrairement à la gaine, la chaleur NAÎT dans la pastille, répartie uniformément :
    # source volumique q''' = q' / (π r_p²) [W/m³].
    # Bilan sur un cylindre de rayon r : la chaleur produite à l'intérieur (q''' π r²)
    # sort par sa surface (−k 2π r dT/dr)  ->  dT/dr = −q''' r / (2k).
    # On intègre du centre (r = 0) à la surface (r = r_p) :
    #   ΔT = q''' r_p² / (4k) = q' / (4π k)      (indépendant du diamètre de la pastille !)
    if k_uo2 is not None:
        dT_UO2 = q / (4 * np.pi * k_uo2)      # k constant [K]
        T_centre = T_pastille_surf + dT_UO2   # centre de la pastille [K]
    else:
        # k dépend de T : on ne peut plus sortir k de l'intégrale. Le même bilan donne
        #   ∫ k(T) dT (de T_surf à T_centre) = q' / (4π)    (intégrale de conductivité, uo2.py)
        T_centre = T_centre_kT(T_pastille_surf, q, facteur_k)   # [K]
        dT_UO2 = T_centre - T_pastille_surf

    return {
        "T": T, "h_conv": h_conv, "T_sat": T_sat, "flux": flux,
        "T_paroi_mono": T_paroi_mono, "dT_JL": dT_JL, "ebullition": ebullition,
        "dT_conv": dT_conv, "T_paroi": T_paroi,
        "dT_gaine": dT_gaine, "T_gaine_int": T_gaine_int,
        "dT_jeu": dT_jeu, "T_pastille_surf": T_pastille_surf,
        "dT_UO2": dT_UO2, "T_centre": T_centre,
    }


def afficher(res, z):
    """Affiche les écarts et les maxima de température d'un crayon."""
    print(f"h_conv min/max = {res['h_conv'].min()/1e3:.1f} / {res['h_conv'].max()/1e3:.1f} kW/m²/K")
    for dT, Tc, nom in [
        ("dT_conv", "T_paroi", "paroi de la gaine"),
        ("dT_gaine", "T_gaine_int", "face int. de la gaine"),
        ("dT_jeu", "T_pastille_surf", "surface de la pastille"),
        ("dT_UO2", "T_centre", "centre de la pastille"),
    ]:
        i = np.argmax(res[Tc])
        print(f"ΔT max = {res[dT].max():6.1f} K  ->  T {nom:<22} max = "
              f"{res[Tc][i] - 273.15:7.1f} °C à z = {z[i]:+.2f} m")


def tracer(res, z, titre, ax):
    """Trace les 5 températures du crayon en fonction de z, avec un point sur chaque maximum."""
    courbes = [
        ("T", "Eau"),
        ("T_paroi", "Paroi de la gaine"),
        ("T_gaine_int", "Face intérieure de la gaine"),
        ("T_pastille_surf", "Surface de la pastille"),
        ("T_centre", "Centre de la pastille"),
    ]
    for cle, nom in courbes:
        Tc = res[cle]
        ligne, = ax.plot(Tc - 273.15, z, label=nom)
        i = np.argmax(Tc)
        ax.plot(Tc[i] - 273.15, z[i], "o", color=ligne.get_color())   # point le plus chaud
    ax.set_xlabel("Température [°C]")
    ax.set_ylabel("Cote z [m] (0 = milieu du cœur)")
    ax.set_title(titre)
    ax.grid(True)
    ax.legend()


# Calcul pour le crayon moyen (importable : from radial import moyen)
moyen = temperatures_crayon(q, h)

if __name__ == "__main__":
    print(f"e_jeu (à froid) = {e_jeu*1e6:.0f} µm")
    afficher(moyen, z)

    fig, ax = plt.subplots(figsize=(7, 6))
    tracer(moyen, z, "Températures du crayon moyen — REP 900 MWe", ax)
    fig.tight_layout()

    dossier_figures = Path(__file__).resolve().parent.parent / "figures"
    dossier_figures.mkdir(exist_ok=True)
    fig.savefig(dossier_figures / "profil_radial.png", dpi=150)

    plt.show()
