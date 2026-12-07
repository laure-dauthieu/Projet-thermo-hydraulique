"""Séance 5 : études de sensibilité.

On change UN paramètre à la fois autour du point nominal, et on regarde comment
réagissent les deux grandeurs de sûreté du canal chaud :
  - le DNBR minimal (marge à la crise d'ébullition),
  - la température maximale au centre de la pastille (marge à la fusion).

Important : en exploitation, le débit est imposé par les pompes primaires.
On garde donc le débit nominal fixe (sauf quand c'est lui qu'on fait varier),
et c'est la température de sortie qui s'ajuste quand la puissance change.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from CoolProp.CoolProp import PropsSI

from parametres import P_TH, P_PRIMAIRE, T_ENTREE, H_ACTIVE, F_DELTA_H, H_JEU
from geometrie import A, m_sc, q_lin
from profil_axial import z
from radial import temperatures_crayon
from dnbr import dnbr, interieur


def scenario(P_th=P_TH, debit=1.0, T_in=T_ENTREE, F_dh=F_DELTA_H, h_jeu=H_JEU, facteur_k=1.0):
    """Refait toute la chaîne de calcul du canal chaud pour un jeu de paramètres.
    debit : débit relatif au débit nominal (1.0 = nominal).
    facteur_k : multiplie toute la courbe k(T) de l'UO2 (1.0 = corrélation nominale).
    Renvoie les grandeurs de sûreté du canal chaud."""
    H = H_ACTIVE
    m = m_sc * debit                                         # débit du sous-canal [kg/s]
    q_max = q_lin * (P_th / P_TH) * np.pi / 2                # pic de puissance linéique moyen [W/m]
    q = q_max * np.cos(np.pi * z / H)
    h_in = PropsSI('H', 'T', T_in, 'P', P_PRIMAIRE, 'Water')
    h = h_in + q_max * H / (np.pi * m) * (np.sin(np.pi * z / H) + 1)

    # Canal chaud (même méthode que canal_chaud.py)
    q_c = F_dh * q
    h_c = h_in + F_dh * (h - h_in)

    temp = temperatures_crayon(q_c, h_c, m_sc=m, h_jeu=h_jeu, facteur_k=facteur_k)
    d = dnbr(q_c, h_c, G=m / A, h_in=h_in)

    dn = d["dnbr"][interieur]
    i = np.argmin(dn)
    return {
        "mdnbr": dn[i],
        "z_mdnbr": z[interieur][i],
        "x_mdnbr": d["x"][interieur][i],
        "T_centre": temp["T_centre"].max() - 273.15,
        "T_paroi": temp["T_paroi"].max() - 273.15,
        "T_sortie": temp["T"][-1] - 273.15,
    }


# Paramètres étudiés : (nom, valeur basse, valeur haute, arguments de scenario)
ETUDES = [
    ("Puissance ±10 %",           "−10 %",   "+10 %",   lambda s: {"P_th": P_TH * (1 + s * 0.10)}),
    ("Débit ±10 %",               "−10 %",   "+10 %",   lambda s: {"debit": 1 + s * 0.10}),
    ("T entrée ±5 K",             "281 °C",  "291 °C",  lambda s: {"T_in": T_ENTREE + s * 5}),
    ("F_ΔH 1,45 / 1,65",          "1,45",    "1,65",    lambda s: {"F_dh": F_DELTA_H + s * 0.10}),
    ("Conductance du jeu ÷2 / ×1,5", "÷2",   "×1,5",    lambda s: {"h_jeu": H_JEU * (0.5 if s < 0 else 1.5)}),
    ("Conductivité k_UO2(T) ±15 %", "−15 %",  "+15 %",   lambda s: {"facteur_k": 1 + s * 0.15}),
]

nominal = scenario()
resultats = []   # (nom, étiquette, résultat) pour chaque cas
for nom, bas, haut, args in ETUDES:
    resultats.append((nom, bas, scenario(**args(-1))))
    resultats.append((nom, haut, scenario(**args(+1))))


if __name__ == "__main__":
    print(f"{'Cas':<30} {'':>7} {'T sortie':>9} {'T paroi':>8} {'T centre':>9} {'DNBR min':>9} {'z min':>7} {'x min':>7}")
    print(f"{'Nominal':<30} {'':>7} {nominal['T_sortie']:9.1f} {nominal['T_paroi']:8.1f} "
          f"{nominal['T_centre']:9.0f} {nominal['mdnbr']:9.2f} {nominal['z_mdnbr']:+7.2f} {nominal['x_mdnbr']:7.3f}")
    for nom, etiquette, r in resultats:
        alerte = "  ⚠ hors domaine W-3" if r["x_mdnbr"] < -0.15 else ""
        print(f"{nom:<30} {etiquette:>7} {r['T_sortie']:9.1f} {r['T_paroi']:8.1f} {r['T_centre']:9.0f} "
              f"{r['mdnbr']:9.2f} {r['z_mdnbr']:+7.2f} {r['x_mdnbr']:7.3f}{alerte}")
    print("(températures en °C, canal chaud)")

    # --- Figure « tornade » : écart à la valeur nominale pour chaque paramètre ---
    # Une barre par cas ; bleu = favorable à la sûreté, rouge = défavorable.
    BLEU, ROUGE = "#2370cd", "#ec4647"
    noms = [e[0] for e in ETUDES]
    y = np.arange(len(noms))[::-1]          # premier paramètre en haut

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.5), sharey=True)
    grandeurs = [
        (ax1, "mdnbr", "Écart de DNBR minimal", "{:+.2f}", +1),       # DNBR qui monte = favorable
        (ax2, "T_centre", "Écart de T centre max [K]", "{:+.0f}", -1),  # T qui baisse = favorable
    ]
    for ax, cle, titre, fmt, sens in grandeurs:
        for k, (nom, bas, haut, _) in enumerate(ETUDES):
            for decal, (_, etiquette, r) in zip((+0.19, -0.19), resultats[2 * k: 2 * k + 2]):
                ecart = r[cle] - nominal[cle]
                couleur = BLEU if ecart * sens > 0 else ROUGE
                ax.barh(y[k] + decal, ecart, height=0.34, color=couleur,
                        edgecolor="white", linewidth=1)
                valeur = fmt.format(ecart).replace(".", ",").replace("-", "−")   # écriture française
                ax.annotate(f"{etiquette}  {valeur}", (ecart, y[k] + decal),
                            xytext=(4 if ecart >= 0 else -4, 0), textcoords="offset points",
                            ha="left" if ecart >= 0 else "right", va="center",
                            fontsize=8, color="#333333")
        ax.axvline(0, color="#555555", linewidth=1)
        ax.set_title(titre, loc="left", fontsize=11)
        ax.grid(axis="x", color="#e5e5e5")
        ax.set_axisbelow(True)
        for cote in ("top", "right"):
            ax.spines[cote].set_visible(False)
        lim = max(abs(r[cle] - nominal[cle]) for _, _, r in resultats) * 1.6
        ax.set_xlim(-lim, lim)

    ax1.set_yticks(y)
    ax1.set_yticklabels(noms)
    ax1.text(0, 1.06, f"Nominal : DNBR min = {nominal['mdnbr']:.2f}", transform=ax1.transAxes,
             fontsize=9, color="#555555")
    ax2.text(0, 1.06, f"Nominal : T centre max = {nominal['T_centre']:.0f} °C", transform=ax2.transAxes,
             fontsize=9, color="#555555")

    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=BLEU, label="Favorable à la sûreté"),
                        Patch(color=ROUGE, label="Défavorable à la sûreté")],
               loc="lower center", ncol=2, frameon=False)
    fig.suptitle("Sensibilité du canal chaud à chaque paramètre (un seul paramètre changé à la fois)")
    fig.tight_layout(rect=(0, 0.05, 1, 1))

    dossier_figures = Path(__file__).resolve().parent.parent / "figures"
    dossier_figures.mkdir(exist_ok=True)
    fig.savefig(dossier_figures / "sensibilite.png", dpi=150)

    plt.show()
