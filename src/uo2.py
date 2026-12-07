"""Pour aller plus loin : conductivité de l'UO2 variable avec la température, k(T).

Jusqu'ici, on prenait k_UO2 = 3 W/m/K constant. En réalité, la conductivité de l'UO2
baisse quand la température monte (≈ 4,3 W/m/K vers 500 °C, ≈ 2,1 vers 1 800 °C) :
le centre de la pastille, le plus chaud, est aussi la zone qui conduit le moins bien.

Méthode : l'intégrale de conductivité.
Dans la pastille, le bilan sur un cylindre de rayon r donne toujours
    −k(T) 2π r dT/dr = q''' π r²
Avec k qui dépend de T, on ne peut plus sortir k de l'intégrale. On regroupe k(T) dT
d'un côté et r dr de l'autre, et on intègre de la surface (T_s) au centre (T_c) :
    ∫ k(T) dT  (de T_s à T_c)  =  q''' r_p² / 4  =  q' / (4π)
C'est la même relation qu'avant (avec k constant, le membre de gauche vaut k (T_c − T_s)).

Pour la résoudre, on définit la primitive F(T) = ∫ k dT (depuis 0 °C). Alors :
    F(T_c) = F(T_s) + q' / (4π)   ->   T_c = F⁻¹( F(T_s) + q' / (4π) )
F est strictement croissante (k > 0), donc l'inversion est unique : on la fait par
interpolation sur un tableau de valeurs.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

# --- Corrélation de conductivité de l'UO2 (95 % de la densité théorique, combustible neuf) ---
# Fink (2000), recommandée par l'AIEA, avec t = T / 1000 (T en K) :
#   k(T) = 100 / (7,5408 + 17,692 t + 3,6142 t²)  +  6400 / t^(5/2) · exp(−16,35 / t)    [W/m/K]
#   1er terme : conduction par les phonons (vibrations du réseau cristallin) ; plus T monte,
#               plus les vibrations se gênent entre elles, et moins la chaleur passe ;
#   2e terme  : contribution des électrons (petits polarons), qui ne compte qu'au-delà de ~1 800 °C.
T_REF = 273.15             # origine de la primitive F (0 °C) [K]
T_FUSION = 2840 + 273.15   # fusion de l'UO2 [K]


def k_phonons(T):
    """Part « phonons » de la conductivité de l'UO2 [W/m/K], T en K."""
    t = T / 1000
    return 100 / (7.5408 + 17.692 * t + 3.6142 * t**2)


def k_uo2(T):
    """Conductivité thermique de l'UO2 [W/m/K] à la température T [K] (Fink 2000, 95 % DT)."""
    t = T / 1000
    return k_phonons(T) + 6400 / t**2.5 * np.exp(-16.35 / t)


# Primitive F(T) = ∫ k dT de T_REF à T [W/m], calculée une fois pour toutes sur un tableau
# (pas de 0,5 K, jusqu'à 4 000 K) par la méthode des trapèzes : chaque petit intervalle
# ajoute (k_i + k_i+1) / 2 × ΔT.
_T_tab = np.arange(T_REF, 4000.0, 0.5)
_k_tab = k_uo2(_T_tab)
_F_tab = np.concatenate(([0.0], np.cumsum((_k_tab[1:] + _k_tab[:-1]) / 2 * np.diff(_T_tab))))


def integrale_k(T):
    """F(T) = ∫ k dT de 0 °C à T [W/m] (lecture dans le tableau)."""
    return np.interp(T, _T_tab, _F_tab)


def temperature_depuis_integrale(F):
    """Inverse de integrale_k : renvoie T [K] telle que F(T) = F."""
    if np.max(F) > _F_tab[-1]:
        raise ValueError("Température hors du tableau (> 4 000 K)")
    return np.interp(F, _F_tab, _T_tab)


def T_centre_kT(T_surf, q, facteur_k=1.0):
    """Température au centre de la pastille [K] par l'intégrale de conductivité.
    T_surf : température de surface de la pastille [K] ; q : puissance linéique [W/m].
    facteur_k multiplie toute la courbe k(T) (études de sensibilité) :
    ∫ f·k dT = q'/4π  <=>  ∫ k dT = q'/(4π f)."""
    return temperature_depuis_integrale(integrale_k(T_surf) + q / (4 * np.pi * facteur_k))


def profil_pastille(T_surf, q, r_p, n=101, facteur_k=1.0):
    """Profil T(r) dans la pastille, du centre (r = 0) à la surface (r = r_p).
    Même bilan intégré de r à r_p :  F(T(r)) = F(T_s) + q'/(4π) · (1 − r²/r_p²)."""
    r = np.linspace(0, r_p, n)
    F = integrale_k(T_surf) + q / (4 * np.pi * facteur_k) * (1 - (r / r_p)**2)
    return r, temperature_depuis_integrale(F)


if __name__ == "__main__":
    # Imports ici pour éviter une boucle (radial.py importe uo2.py)
    from parametres import K_UO2, D_PASTILLE_UO2
    from profil_axial import z, q
    from radial import moyen
    from canal_chaud import chaud, q_chaud

    # 1. Quelques valeurs de k(T)
    print("Conductivité de l'UO2 :")
    for Tc in [400, 600, 800, 1000, 1200, 1500, 1800, 2200, 2600]:
        print(f"  k({Tc:4d} °C) = {k_uo2(Tc + 273.15):.2f} W/m/K")
    print(f"Intégrale ∫k dT de 0 °C à la fusion ({T_FUSION - 273.15:.0f} °C) = "
          f"{integrale_k(T_FUSION) / 1e2:.0f} W/cm")
    print()

    # 2. Comparaison k constant / k(T) pour les deux crayons
    print(f"{'':<14}{'T surface':>11}{'T centre':>11}{'T centre':>11}{'écart':>9}{'k moyen':>10}")
    print(f"{'':<14}{'pastille':>11}{'k = 3':>11}{'k(T)':>11}{'':>9}{'équivalent':>10}")
    resultats = {}
    for nom, res, qc in [("Crayon moyen", moyen, q), ("Crayon chaud", chaud, q_chaud)]:
        T_c_const = res["T_pastille_surf"] + qc / (4 * np.pi * K_UO2)
        T_c_kT = res["T_centre"]                     # radial.py utilise maintenant k(T)
        i = np.argmax(T_c_kT)
        # k moyen équivalent : la valeur constante qui donnerait le même écart centre-surface
        k_eq = qc[i] / (4 * np.pi * (T_c_kT[i] - res["T_pastille_surf"][i]))
        print(f"{nom:<14}{res['T_pastille_surf'][i] - 273.15:9.0f} °C{T_c_const.max() - 273.15:8.0f} °C"
              f"{T_c_kT[i] - 273.15:8.0f} °C{T_c_kT[i] - T_c_const.max():+7.0f} K{k_eq:8.2f} W/m/K")
        resultats[nom] = (res, qc, i)
    print()

    # 3. Marge à la fusion exprimée en puissance linéique :
    #    le centre fond quand q'/(4π) = F(T_fusion) − F(T_surf)  ->  q'_fusion = 4π [F(T_fus) − F(T_s)]
    #    (à T_surf fixée : en réalité T_surf monte aussi avec q', donc c'est un peu optimiste)
    res, qc, i = resultats["Crayon chaud"]
    q_fusion = 4 * np.pi * (integrale_k(T_FUSION) - integrale_k(res["T_pastille_surf"][i]))
    print(f"Crayon chaud, cote la plus chaude : q' = {qc[i]/1e3:.1f} kW/m ; le centre fondrait vers "
          f"q' ≈ {q_fusion/1e3:.0f} kW/m (à T surface inchangée), soit {q_fusion/qc[i]:.2f} fois plus")

    # 3. Figure : k(T) à gauche, profils radiaux au point le plus chaud à droite
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    T = np.linspace(300, 2800, 300) + 273.15
    ax1.plot(T - 273.15, k_uo2(T), label="k(T) (Fink 2000, 95 % DT)")
    ax1.plot(T - 273.15, k_phonons(T), ls="--", color="tab:gray",
             label="part des phonons seule")
    ax1.axhline(K_UO2, color="tab:red", ls=":", label=f"k constant = {K_UO2} W/m/K")
    ax1.set_xlabel("Température [°C]")
    ax1.set_ylabel("Conductivité k [W/m/K]")
    ax1.set_title("Conductivité thermique de l'UO₂")
    ax1.grid(True)
    ax1.legend()

    r_p = D_PASTILLE_UO2 / 2
    for (nom, (res, qc, i)), couleur in zip(resultats.items(), ["tab:blue", "tab:orange"]):
        Ts = res["T_pastille_surf"][i]
        r, T_r = profil_pastille(Ts, qc[i], r_p)
        T_r_const = Ts + qc[i] / (4 * np.pi * K_UO2) * (1 - (r / r_p)**2)   # parabole k constant
        ax2.plot(r * 1e3, T_r - 273.15, color=couleur, label=f"{nom}, k(T)")
        ax2.plot(r * 1e3, T_r_const - 273.15, color=couleur, ls="--", label=f"{nom}, k = {K_UO2}")
    ax2.axhline(T_FUSION - 273.15, color="tab:red", ls=":", label="Fusion de l'UO₂ (2 840 °C)")
    ax2.set_xlabel("Rayon r [mm] (0 = centre de la pastille)")
    ax2.set_ylabel("Température [°C]")
    ax2.set_title("Profil de température dans la pastille (cote la plus chaude)")
    ax2.grid(True)
    ax2.legend(fontsize=8)

    fig.tight_layout()
    dossier_figures = Path(__file__).resolve().parent.parent / "figures"
    dossier_figures.mkdir(exist_ok=True)
    fig.savefig(dossier_figures / "conductivite_uo2.png", dpi=150)

    plt.show()
