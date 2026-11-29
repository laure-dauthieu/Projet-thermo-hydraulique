"""Séance 4, étape 3 : flux critique (corrélation W-3) et DNBR.

La crise d'ébullition (DNB, « departure from nucleate boiling ») survient quand le flux de
chaleur devient si fort que les bulles se rejoignent en un film de vapeur sur la gaine :
l'échange s'effondre et la gaine surchauffe brutalement.

  DNBR(z) = flux critique q''_CHF(z) / flux réel q''(z)

DNBR > 1 : pas de crise. En conception, on exige un DNBR minimal supérieur à une limite
(≈ 1,3 avec W-3) pour couvrir les incertitudes de la corrélation.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from CoolProp.CoolProp import PropsSI

from parametres import P_PRIMAIRE, D_GAINE
from geometrie import A, D_h, m_sc, h_entree
from profil_axial import z, q, h
from canal_chaud import q_chaud, h_chaud

DNBR_LIMITE = 1.3                     # limite de conception associée à W-3 [-]

# --- Conversions SI -> unités anglo-saxonnes (W-3 a été établie dans ces unités) ---
PA_PAR_PSI = 6894.757                 # 1 psi = 6 894,757 Pa
KGM2S_EN_LBHFT2 = 737.338             # 1 kg/m²/s = 737,338 lbm/h/ft²
J_KG_PAR_BTU_LB = 2326.0              # 1 Btu/lbm = 2 326 J/kg
W_M2_PAR_BTU_HFT2 = 3.15459           # 1 Btu/h/ft² = 3,15459 W/m²
M_PAR_POUCE = 0.0254                  # 1 pouce = 0,0254 m

# Saturation à 155 bar
h_l_sat = PropsSI('H', 'P', P_PRIMAIRE, 'Q', 0, 'Water')     # [J/kg]
h_v_sat = PropsSI('H', 'P', P_PRIMAIRE, 'Q', 1, 'Water')     # [J/kg]

# Débit massique surfacique (le même dans le canal moyen et le canal chaud) [kg/m²/s]
G = m_sc / A


def w3_uniforme(x, G, P, D_h, h_in):
    """Flux critique W-3 pour un flux UNIFORME [W/m²].
    x : titre thermodynamique local [-] ; G [kg/m²/s] ; P [Pa] ; D_h [m] ; h_in [J/kg]."""
    p = P / PA_PAR_PSI                            # [psia]
    G6 = G * KGM2S_EN_LBHFT2 / 1e6                # [10⁶ lbm/h/ft²]
    De = D_h / M_PAR_POUCE                        # [pouces]
    dh_in = (h_l_sat - h_in) / J_KG_PAR_BTU_LB    # sous-refroidissement à l'entrée [Btu/lbm]

    terme_p = (2.022 - 0.0004302 * p) + (0.1722 - 0.0000984 * p) * np.exp((18.177 - 0.004129 * p) * x)
    terme_G = (0.1484 - 1.596 * x + 0.1729 * x * np.abs(x)) * G6 + 1.037
    terme_x = 1.157 - 0.869 * x
    terme_D = 0.2664 + 0.8357 * np.exp(-3.151 * De)
    terme_h = 0.8258 + 0.000794 * dh_in

    q_chf = 1e6 * terme_p * terme_G * terme_x * terme_D * terme_h    # [Btu/h/ft²]
    return q_chf * W_M2_PAR_BTU_HFT2                                  # [W/m²]


def facteur_forme_tong(flux, x, G, z):
    """Facteur F de Tong pour un flux NON uniforme : q''_CHF = q''_CHF,uniforme / F.
    La crise dépend de toute la chaleur reçue en amont (la couche de bulles s'accumule
    le long du crayon), avec une « mémoire » qui s'efface exponentiellement :
      F(l) = C / (q''(l) (1 − e^(−C l))) × ∫₀ˡ q''(s) e^(−C (l − s)) ds
      C = 0,44 (1 − x)^7,9 / G6^1,72   [1/pouce]"""
    l = (z - z[0]) / M_PAR_POUCE                  # distance depuis l'entrée [pouces]
    G6 = G * KGM2S_EN_LBHFT2 / 1e6
    F = np.ones_like(flux)
    for i in range(1, len(z)):
        C = 0.44 * (1 - x[i])**7.9 / G6**1.72
        integrande = flux[:i + 1] * np.exp(-C * (l[i] - l[:i + 1]))
        integrale = np.trapezoid(integrande, l[:i + 1])
        F[i] = C * integrale / (flux[i] * (1 - np.exp(-C * l[i])))
    return F


def dnbr(q_lin, h_eau, G=G, h_in=h_entree):
    """DNBR le long d'un crayon de puissance linéique q_lin(z) [W/m], eau d'enthalpie h_eau(z).
    G et h_in valent par défaut les valeurs nominales (changées en séance 5)."""
    flux = q_lin / (np.pi * D_GAINE)                      # flux à la paroi [W/m²]
    x = (h_eau - h_l_sat) / (h_v_sat - h_l_sat)           # titre thermodynamique [-]
    chf_u = w3_uniforme(x, G, P_PRIMAIRE, D_h, h_in)      # flux critique, flux uniforme
    F = facteur_forme_tong(flux, x, G, z)
    chf = chf_u / F                                       # flux critique, flux en cosinus
    return {"flux": flux, "x": x, "chf_u": chf_u, "F": F, "chf": chf,
            "dnbr_u": chf_u / flux, "dnbr": chf / flux}


# On évite les extrémités, où le flux tend vers 0 (DNBR infini, sans intérêt)
interieur = slice(1, -1)
res_moyen = dnbr(q, h)
res_chaud = dnbr(q_chaud, h_chaud)

if __name__ == "__main__":
    p_psia = P_PRIMAIRE / PA_PAR_PSI
    print("Domaine de validité de W-3 :")
    print(f"  p  = {p_psia:.0f} psia          (1 000 à 2 300)")
    print(f"  G  = {G*KGM2S_EN_LBHFT2/1e6:.2f}·10⁶ lbm/h/ft²  (1 à 5)  [G = {G:.0f} kg/m²/s]")
    print(f"  De = {D_h/M_PAR_POUCE:.3f} pouce       (0,2 à 0,7)")
    print(f"  h_entrée = {h_entree/J_KG_PAR_BTU_LB:.0f} Btu/lbm   (≥ 400)")
    print(f"  x  = {res_chaud['x'].min():.3f} à {res_chaud['x'].max():.3f} (canal chaud ; domaine −0,15 à +0,15)")
    hors = res_chaud["x"] < -0.15
    print(f"  -> x < −0,15 (hors domaine) en dessous de z = {z[hors][-1]:+.2f} m")
    print()

    for nom, r in [("Canal moyen", res_moyen), ("Canal chaud", res_chaud)]:
        d, du = r["dnbr"][interieur], r["dnbr_u"][interieur]
        zi = z[interieur]
        i, j = np.argmin(d), np.argmin(du)
        print(f"{nom} :")
        print(f"  DNBR min (W-3 uniforme)      = {du[j]:.2f} à z = {zi[j]:+.2f} m")
        print(f"  DNBR min (W-3 + facteur F)   = {d[i]:.2f} à z = {zi[i]:+.2f} m   (F = {r['F'][interieur][i]:.2f})")
        print(f"  flux critique à cet endroit  = {r['chf'][interieur][i]/1e6:.2f} MW/m² "
              f"(flux réel {r['flux'][interieur][i]/1e6:.2f} MW/m²)")
        marge = "OK" if d[i] > DNBR_LIMITE else "INSUFFISANT"
        print(f"  -> {marge} par rapport à la limite {DNBR_LIMITE}")
        x_min = r["x"][interieur][i]
        if x_min < -0.15:
            print(f"  ⚠ titre au minimum x = {x_min:.3f} < −0,15 : hors domaine de W-3 (valeur extrapolée)")
        else:
            print(f"  titre au minimum x = {x_min:.3f} : dans le domaine de W-3")
        print()

    # Figures
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 6), sharey=True)

    r = res_chaud
    ax1.plot(r["flux"] / 1e6, z, color="tab:orange", label="Flux réel q''")
    ax1.plot(r["chf_u"] / 1e6, z, color="tab:gray", ls="--", label="Flux critique W-3 (uniforme)")
    ax1.plot(r["chf"] / 1e6, z, color="tab:red", label="Flux critique W-3 + facteur F")
    ax1.axhspan(z[0], z[hors][-1], color="tab:gray", alpha=0.15, label="Hors domaine W-3 (x < −0,15)")
    ax1.set_xlabel("Flux de chaleur [MW/m²]")
    ax1.set_ylabel("Cote z [m] (0 = milieu du cœur)")
    ax1.set_title("Canal chaud : flux réel et flux critique")
    ax1.set_xlim(0, 6)
    ax1.grid(True)
    ax1.legend(loc="lower right")

    for nom, rr, style in [("Canal moyen (hors domaine W-3)", res_moyen, "--"), ("Canal chaud", res_chaud, "-")]:
        d = rr["dnbr"][interieur]
        ligne, = ax2.plot(d, z[interieur], ls=style, label=nom)
        i = np.argmin(d)
        ax2.plot(d[i], z[interieur][i], "o", color=ligne.get_color())
        ax2.annotate(f"  min {d[i]:.2f}", (d[i], z[interieur][i]), color=ligne.get_color(), va="center")
    ax2.axvline(DNBR_LIMITE, color="tab:red", ls=":", label=f"Limite de conception {DNBR_LIMITE}")
    ax2.axhspan(z[0], z[hors][-1], color="tab:gray", alpha=0.15, label="Canal chaud hors domaine W-3")
    ax2.set_xlabel("DNBR = flux critique / flux réel")
    ax2.set_title("Marge à la crise d'ébullition")
    ax2.set_xlim(0, 8)
    ax2.grid(True)
    ax2.legend(loc="lower right")

    fig.suptitle("Crise d'ébullition — REP 900 MWe")
    fig.tight_layout()

    dossier_figures = Path(__file__).resolve().parent.parent / "figures"
    dossier_figures.mkdir(exist_ok=True)
    fig.savefig(dossier_figures / "dnbr.png", dpi=150)

    plt.show()
