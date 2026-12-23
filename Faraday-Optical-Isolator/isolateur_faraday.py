"""Projet 3 : conception d'un isolateur optique à effet Faraday.

Toutes les figures et tous les chiffres du rapport sont produits par ce script.
Lancement : python isolateur_faraday.py          (environ 10 s)
Sorties   : figures/*.pdf, figures/*.png, resultats.json, résumé dans le terminal.

Conventions (fiche du projet) : dépendance temporelle exp(-i w t), axes fixes (x, y) du laboratoire
pour les deux sens de propagation, azimuts mesurés de x vers y,
R(phi) = [[cos, sin], [-sin, cos]],  P_r(phi) = R(-phi) diag(1, sqrt(r)) R(phi).
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------- paramètres de l'étude (fiche du projet) ----------------
V = 100.0                     # constante de Verdet (rad T^-1 m^-1)
ALPHA = 5.0                   # absorption en intensité alpha_abs (m^-1), eta = exp(-ALPHA L)
B_RANGE = (0.1, 1.0)          # champ magnétique étudié (T)
L_RANGE = (1e-3, 30e-3)       # longueur du milieu étudiée (m)
T_FWD_MIN = 0.75              # objectif : transmission directe minimale
T_BWD_MAX = 1e-3              # objectif : transmission inverse maximale
R_EXT = 1e-4                  # extinction finie des polariseurs (intensité axe bloqué / axe passant)
ERR_B = 0.02                  # erreur relative de champ étudiée (+/- 2 %)
ERR_PHI = np.radians(1.0)     # erreur d'orientation du second polariseur (+/- 1 degré)
B_CHOIX = 1.0                 # champ retenu pour la fiche finale (T)
OUT = "figures"

# ---------------- matrices de Jones ----------------
def R(phi):
    """Matrice de rotation de la fiche (changement d'axes d'angle phi)."""
    c, s = np.cos(phi), np.sin(phi)
    return np.array([[c, s], [-s, c]])

def P(phi, r=0.0):
    """Polariseur d'azimut phi, extinction r en intensité (r = 0 : idéal)."""
    return R(-phi) @ np.diag([1.0, np.sqrt(r)]) @ R(phi)

def faraday(theta, eta):
    """Milieu de Faraday dans les axes du laboratoire, valable dans les DEUX sens :
    les indices n -/+ bB sont attachés au sens de rotation du champ autour de B (fixe),
    pas au sens de propagation. Rotation de x vers y d'angle theta = R(-theta)."""
    return np.sqrt(eta) * R(-theta)

def rotateur_reciproque(theta, eta, sens):
    """Activité optique naturelle réglée à theta à l'aller : la rotation change de signe au retour."""
    return np.sqrt(eta) * R(-theta if sens == "aller" else theta)

def transmissions(theta, eta, r=0.0, phi2=np.pi / 4, milieu=faraday):
    """T_aller et T_retour pour une traversée, entrées alignées sur le polariseur d'entrée correspondant."""
    x = np.array([1.0, 0.0])
    u2 = np.array([np.cos(phi2), np.sin(phi2)])          # axe réel du second polariseur
    if milieu is faraday:
        Ma, Mr = faraday(theta, eta), faraday(theta, eta)
    else:
        Ma, Mr = milieu(theta, eta, "aller"), milieu(theta, eta, "retour")
    ea = P(phi2, r) @ Ma @ P(0.0, r) @ x                  # aller : P1 -> milieu -> P2
    er = P(0.0, r) @ Mr @ P(phi2, r) @ u2                 # retour : P2 -> milieu -> P1
    return float(np.sum(np.abs(ea) ** 2)), float(np.sum(np.abs(er) ** 2))

T_vec = np.vectorize(transmissions, excluded={"milieu"})

def T_analytique(delta, eta, r=0.0, eps=0.0):
    """Expressions démontrées dans le rapport (theta = pi/4 + delta, second polariseur à 45° + eps)."""
    Ta = eta * (np.cos(delta - eps) ** 2 + r * np.sin(delta - eps) ** 2)
    Tr = eta * (np.sin(delta + eps) ** 2 + r * np.cos(delta + eps) ** 2)
    return Ta, Tr

def delta_max(eta, r=0.0):
    """Tolérance analytique |delta| satisfaisant T_aller >= T_FWD_MIN et T_retour <= T_BWD_MAX."""
    s2_bwd = (T_BWD_MAX / eta - r) / (1 - r)               # sin^2 delta maximal (retour)
    c2_fwd = (T_FWD_MIN / eta - r) / (1 - r)               # cos^2 delta minimal (aller)
    d_bwd = np.arcsin(np.sqrt(np.clip(s2_bwd, 0, 1))) if s2_bwd > 0 else 0.0
    d_fwd = np.arccos(np.sqrt(np.clip(c2_fwd, 0, 1))) if c2_fwd <= 1 else 0.0
    return min(d_bwd, d_fwd), d_fwd, d_bwd

def intervalle_numerique(d, ok):
    """Bornes de l'intervalle contigu de points valides contenant delta = 0 (lecture sur la grille)."""
    i0 = np.argmin(np.abs(d))
    if not ok[i0]:
        return None
    i, j = i0, i0
    while i > 0 and ok[i - 1]:
        i -= 1
    while j < len(d) - 1 and ok[j + 1]:
        j += 1
    return d[i], d[j]

def style():
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
                         "axes.linewidth": 0.7, "xtick.direction": "in", "ytick.direction": "in",
                         "xtick.top": True, "ytick.right": True, "legend.frameon": False,
                         "savefig.bbox": "tight", "savefig.pad_inches": 0.02})

def sauver(fig, nom):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{nom}.{ext}"), dpi=200)
    plt.close(fig)

# ---------------- programme principal ----------------
def main():
    os.makedirs(OUT, exist_ok=True)
    style()
    res = {}

    # --- vérifications élémentaires ---
    th, eta = 0.3, 0.8
    F = faraday(th, eta)
    assert np.allclose(F.T.conj() @ F, eta * np.eye(2))            # F^dagger F = eta I
    assert np.allclose(P(0.3) @ P(0.3), P(0.3))                     # polariseur idéal : projecteur
    Ta, Tr = transmissions(np.pi / 4, 1.0)
    assert abs(Ta - 1) < 1e-15 and Tr < 1e-30                       # delta = 0 : T_aller = eta, T_retour = 0
    Ta_rec, Tr_rec = transmissions(np.pi / 4, 1.0, milieu=rotateur_reciproque)
    assert abs(Ta_rec - Tr_rec) < 1e-15                             # rotateur réciproque : aucune isolation
    res["rotateur_reciproque_45deg"] = {"T_aller": Ta_rec, "T_retour": Tr_rec}

    # --- 1. simulation brève : delta dans [-10°, 10°], 401 points ---
    d = np.radians(np.linspace(-10, 10, 401))
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.5))
    res["simulation_breve"] = {}
    for eta, ls in ((1.0, "-"), (0.8, "--")):
        Ta, Tr = T_vec(np.pi / 4 + d, eta)
        Ta_an, Tr_an = T_analytique(d, eta)
        err = max(np.max(np.abs(Ta - Ta_an)), np.max(np.abs(Tr - Tr_an)))
        assert err < 1e-12 and np.allclose(Ta + Tr, eta)           # projection = formules, T_a + T_r = eta
        ok = (Ta >= T_FWD_MIN) & (Tr <= T_BWD_MAX)
        a, b = intervalle_numerique(d, ok)
        dm, dfwd, dbwd = delta_max(eta)
        res["simulation_breve"][f"eta={eta}"] = {
            "ecart_max_numerique_analytique": err,
            "delta_max_analytique_deg": np.degrees(dm), "delta_max_aller_deg": np.degrees(dfwd),
            "delta_max_retour_deg": np.degrees(dbwd),
            "intervalle_numerique_deg": [np.degrees(a), np.degrees(b)], "pas_grille_deg": 0.05}
        axs[0].plot(np.degrees(d), Ta, "k" + ls, lw=1, label=rf"$\eta={eta}$")
        nz = Tr > 0
        axs[1].semilogy(np.degrees(d[nz]), Tr[nz], "k" + ls, lw=1, label=rf"$\eta={eta}$")
    axs[0].axhline(T_FWD_MIN, color="0.5", lw=0.6, ls=":")
    axs[1].axhline(T_BWD_MAX, color="0.5", lw=0.6, ls=":")
    axs[1].plot([0], [2e-6], marker="v", color="k", ms=5)
    axs[1].annotate(r"$T_\leftarrow=0$ exact en $\delta=0$", xy=(0, 2e-6), xytext=(1.0, 1.6e-6), fontsize=7)
    for ax, lab, tag in ((axs[0], r"$T_\rightarrow$", "(a)"), (axs[1], r"$T_\leftarrow$", "(b)")):
        ax.set_xlabel(r"$\delta$ (degrés)"); ax.set_ylabel(lab); ax.set_xlim(-10, 10)
        ax.text(0.03, 0.9, tag, transform=ax.transAxes)
    axs[0].legend(fontsize=7.5, loc="lower center"); axs[1].legend(fontsize=7.5, loc="upper center")
    axs[0].set_ylim(0.7, 1.02); axs[1].set_ylim(1e-6, 0.1)
    fig.subplots_adjust(wspace=0.32)
    sauver(fig, "fig_simulation_breve")

    # --- 2. cartes (B, L) ---
    Bs = np.linspace(*B_RANGE, 181)
    Ls = np.linspace(*L_RANGE, 581)
    BB, LL = np.meshgrid(Bs, Ls, indexing="xy")
    theta = V * BB * LL
    eta = np.exp(-ALPHA * LL)
    Ta_map = eta * np.cos(theta - np.pi / 4) ** 2                  # formules générales (theta quelconque)
    Tr_map = eta * np.cos(theta + np.pi / 4) ** 2
    i, j = 37, 290                                                 # contrôle ponctuel par produit de matrices
    assert np.allclose(transmissions(theta[j, i], eta[j, i]), (Ta_map[j, i], Tr_map[j, i]))
    ok_map = (Ta_map >= T_FWD_MIN) & (Tr_map <= T_BWD_MAX)
    eta_Lmax = np.exp(-ALPHA * L_RANGE[1])                       # plus faible champ admissible : L = L_max, delta = -delta_max
    res["cartes_BL"] = {"nb_points": int(ok_map.size), "nb_points_admissibles": int(ok_map.sum()),
                        "B_min_admissible_grille_T": float(BB[ok_map].min()),
                        "B_min_admissible_analytique_T": (np.pi / 4 - delta_max(eta_Lmax)[0]) / (V * L_RANGE[1])}
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.7), sharey=True)
    c0 = axs[0].pcolormesh(Bs, 1e3 * Ls, Ta_map, cmap="Greys_r", shading="auto", vmin=0, vmax=1)
    c1 = axs[1].pcolormesh(Bs, 1e3 * Ls, np.log10(np.maximum(Tr_map, 1e-8)), cmap="Greys_r",
                           shading="auto", vmin=-6, vmax=0)
    Bc = np.linspace(np.pi / (4 * V * L_RANGE[1]), B_RANGE[1], 200)
    for ax in axs:
        ax.contour(Bs, 1e3 * Ls, ok_map.astype(float), levels=[0.5], colors="r", linewidths=0.9)
        ax.plot(Bc, 1e3 * np.pi / (4 * V * Bc), "--", color="tab:blue", lw=0.8)
        ax.set_xlabel(r"$B$ (T)")
    axs[0].set_ylabel(r"$L$ (mm)")
    fig.colorbar(c0, ax=axs[0], label=r"$T_\rightarrow$")
    fig.colorbar(c1, ax=axs[1], label=r"$\log_{10}T_\leftarrow$")
    axs[0].text(0.04, 0.05, "(a)", transform=axs[0].transAxes)
    axs[1].text(0.04, 0.05, "(b)", transform=axs[1].transAxes)
    sauver(fig, "fig_cartes_BL")

    # --- 3. polariseurs à extinction finie ---
    fig, ax = plt.subplots(figsize=(3.6, 2.6))
    res["extinction_finie"] = {}
    for eta, ls in ((1.0, "-"), (0.8, "--")):
        for r, col in ((0.0, "0.6"), (R_EXT, "k")):
            Ta, Tr = T_vec(np.pi / 4 + d, eta, r)
            Ta_an, Tr_an = T_analytique(d, eta, r)
            assert np.allclose(Ta, Ta_an, atol=1e-14) and np.allclose(Tr, Tr_an, atol=1e-14)
            nz = Tr > 0
            ax.semilogy(np.degrees(d[nz]), Tr[nz], ls, color=col, lw=1,
                        label=rf"$\eta={eta}$, $r={'0' if r == 0 else '10^{-4}'}$")
            if r > 0:
                ok = (Ta >= T_FWD_MIN) & (Tr <= T_BWD_MAX)
                a, b = intervalle_numerique(d, ok)
                res["extinction_finie"][f"eta={eta}"] = {
                    "T_retour_min": float(Tr.min()), "I_max_dB": float(10 * np.log10(Ta.max() / Tr.min())),
                    "A_inv_max_dB": float(-10 * np.log10(Tr.min())),
                    "delta_max_analytique_deg": np.degrees(delta_max(eta, r)[0]),
                    "intervalle_numerique_deg": [np.degrees(a), np.degrees(b)]}
    ax.axhline(T_BWD_MAX, color="0.5", lw=0.6, ls=":")
    ax.set_xlabel(r"$\delta$ (degrés)"); ax.set_ylabel(r"$T_\leftarrow$"); ax.set_xlim(-10, 10)
    ax.set_ylim(1e-6, 0.1); ax.legend(fontsize=6.5, loc="lower right", ncol=1)
    sauver(fig, "fig_extinction_finie")

    # --- 4. compromis : configuration à 45° en fonction de B ---
    Bk = np.linspace(np.pi / (4 * V * L_RANGE[1]), B_RANGE[1], 300)
    L45 = np.pi / (4 * V * Bk)
    eta45 = np.exp(-ALPHA * L45)
    dmax_k = np.array([delta_max(e, R_EXT)[0] for e in eta45])
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.4))
    axs[0].plot(Bk, -10 * np.log10(eta45), "k-", lw=1)
    axs[0].set_ylabel(r"pertes directes $-10\log_{10}\eta$ (dB)")
    axs[1].plot(Bk, np.degrees(dmax_k), "k-", lw=1)
    axs[1].set_ylabel(r"tolérance $|\delta|_{\max}$ (degrés)")
    for ax, tag in zip(axs, ("(a)", "(b)")):
        ax.set_xlabel(r"$B$ (T)"); ax.text(0.88, 0.9, tag, transform=ax.transAxes)
    fig.subplots_adjust(wspace=0.38)
    sauver(fig, "fig_compromis")
    res["compromis"] = {"B_min_T": float(Bk[0]), "L45_max_mm": float(1e3 * L45[0]),
                        "pertes_dB_Bmin": float(-10 * np.log10(eta45[0])),
                        "pertes_dB_Bmax": float(-10 * np.log10(eta45[-1])),
                        "delta_max_deg_Bmin": float(np.degrees(dmax_k[0])),
                        "delta_max_deg_Bmax": float(np.degrees(dmax_k[-1]))}

    # --- 5. défauts de réglage sur la configuration retenue ---
    Lc = np.pi / (4 * V * B_CHOIX)
    etac = np.exp(-ALPHA * Lc)
    eb = np.linspace(-ERR_B, ERR_B, 201)
    ep = np.linspace(-ERR_PHI, ERR_PHI, 201)
    TB = np.array([transmissions(V * B_CHOIX * (1 + e) * Lc, etac, R_EXT) for e in eb])
    TP = np.array([transmissions(np.pi / 4, etac, R_EXT, phi2=np.pi / 4 + e) for e in ep])
    _, Trp_an = T_analytique(0.0, etac, R_EXT, ep)
    assert np.allclose(TP[:, 1], Trp_an)                            # défaut d'orientation : formule vérifiée
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.4), sharey=True)
    for ax, x, T, lab, tag in ((axs[0], 100 * eb, TB, r"erreur de champ $\Delta B/B$ (%)", "(a)"),
                               (axs[1], np.degrees(ep), TP, r"erreur d'orientation de $P_2$ (degrés)", "(b)")):
        ax.semilogy(x, T[:, 0], "k-", lw=1, label=r"$T_\rightarrow$")
        ax.semilogy(x, T[:, 1], "k--", lw=1, label=r"$T_\leftarrow$")
        ax.axhline(T_FWD_MIN, color="0.5", lw=0.6, ls=":"); ax.axhline(T_BWD_MAX, color="0.5", lw=0.6, ls=":")
        ax.set_xlabel(lab); ax.text(0.04, 0.55, tag, transform=ax.transAxes)
    axs[0].set_ylabel("transmission"); axs[0].set_ylim(5e-5, 2); axs[1].legend(fontsize=7.5, loc="center right")
    fig.subplots_adjust(wspace=0.08)
    sauver(fig, "fig_defauts")

    def ligne(Ta, Tr):
        return {"T_aller": Ta, "T_retour": Tr, "pertes_dB": -10 * np.log10(Ta),
                "A_inv_dB": -10 * np.log10(Tr), "I_dB": 10 * np.log10(Ta / Tr),
                "objectifs_tenus": bool(Ta >= T_FWD_MIN and Tr <= T_BWD_MAX)}
    cas = {"nominal": transmissions(np.pi / 4, etac, R_EXT),
           "champ +2 %": transmissions(np.pi / 4 * (1 + ERR_B), etac, R_EXT),
           "champ -2 %": transmissions(np.pi / 4 * (1 - ERR_B), etac, R_EXT),
           "P2 +1 deg": transmissions(np.pi / 4, etac, R_EXT, np.pi / 4 + ERR_PHI),
           "P2 -1 deg": transmissions(np.pi / 4, etac, R_EXT, np.pi / 4 - ERR_PHI),
           "champ +2 % et P2 +1 deg": transmissions(np.pi / 4 * (1 + ERR_B), etac, R_EXT, np.pi / 4 + ERR_PHI)}
    dmc = delta_max(etac, R_EXT)[0]
    res["fiche_finale"] = {"B_T": B_CHOIX, "L_mm": 1e3 * Lc, "eta": etac, "r": R_EXT,
                           "cas": {k: ligne(*v) for k, v in cas.items()},
                           "tolerance_delta_deg": np.degrees(dmc),
                           "tolerance_relative_B_ou_L_pct": 100 * dmc / (np.pi / 4),
                           "tolerance_orientation_P2_deg": np.degrees(dmc)}

    # --- 6. défauts cumulés : carte (Delta B / B, epsilon) ---
    eB2 = np.linspace(-0.04, 0.04, 161)
    eP2 = np.radians(np.linspace(-2.0, 2.0, 161))
    TR = np.array([[transmissions(np.pi / 4 * (1 + b), etac, R_EXT, np.pi / 4 + p)[1] for b in eB2] for p in eP2])
    fig, ax = plt.subplots(figsize=(3.6, 2.8))
    cm = ax.pcolormesh(100 * eB2, np.degrees(eP2), np.log10(TR), cmap="Greys_r", shading="auto", vmin=-4, vmax=-2)
    ax.contour(100 * eB2, np.degrees(eP2), TR, levels=[T_BWD_MAX], colors="r", linewidths=0.9)
    ax.plot(100 * np.array([-ERR_B, ERR_B, ERR_B, -ERR_B, -ERR_B]),
            np.degrees(np.array([-ERR_PHI, -ERR_PHI, ERR_PHI, ERR_PHI, -ERR_PHI])), "--", color="tab:blue", lw=0.9)
    ax.set_xlabel(r"$\Delta B/B$ (%)"); ax.set_ylabel(r"$\varepsilon$ (degrés)")
    fig.colorbar(cm, ax=ax, label=r"$\log_{10}T_\leftarrow$")
    sauver(fig, "fig_defauts_cumules")
    ok_rect = TR[(np.abs(eP2) <= ERR_PHI + 1e-12)][:, np.abs(eB2) <= ERR_B + 1e-12] <= T_BWD_MAX
    res["defauts_cumules"] = {"fraction_rectangle_admissible": float(ok_rect.mean()),
                              "condition_analytique": "|pi/4 * dB/B + epsilon| <= delta_max"}

    # --- 7. Faraday contre rotateur réciproque : T_retour en fonction de theta ---
    thg = np.radians(np.linspace(0, 90, 361))
    Tf = T_vec(thg, 1.0)[1]
    Trc = T_vec(thg, 1.0, milieu=rotateur_reciproque)[1]
    Taf = T_vec(thg, 1.0)[0]
    fig, ax = plt.subplots(figsize=(3.6, 2.5))
    ax.plot(np.degrees(thg), Taf, "k-", lw=1, label=r"$T_\rightarrow$ (les deux)")
    ax.plot(np.degrees(thg), Tf, "k--", lw=1, label=r"$T_\leftarrow$ Faraday")
    ax.plot(np.degrees(thg)[::12], Trc[::12], "o", color="0.35", ms=3, mfc="white", label=r"$T_\leftarrow$ réciproque")
    ax.set_xlabel(r"rotation à l'aller $\theta$ (degrés)"); ax.set_ylabel(r"transmission ($\eta=1$)")
    ax.set_xlim(0, 90); ax.set_ylim(0, 1.05); ax.legend(fontsize=7, loc="center right")
    sauver(fig, "fig_reciproque")

    # --- 8. convergence de la lecture numérique de l'intervalle (eta = 1, r = 0) ---
    Ns = np.array([51, 101, 201, 401, 801, 1601, 3201, 6401])
    erreurs = []
    for N in Ns:
        dN = np.radians(np.linspace(-10, 10, N))
        TaN, TrN = T_analytique(dN, 1.0)
        a, b = intervalle_numerique(dN, (TaN >= T_FWD_MIN) & (TrN <= T_BWD_MAX))
        erreurs.append(delta_max(1.0)[0] - b)
    erreurs = np.degrees(np.array(erreurs))
    pas = 20.0 / (Ns - 1)
    fig, ax = plt.subplots(figsize=(3.6, 2.5))
    ax.loglog(pas, erreurs, "ko", ms=3.5, mfc="white", label="lecture sur la grille")
    ax.loglog(pas, pas, "k-", lw=0.8, label="borne : pas de la grille")
    ax.set_xlabel(r"pas de la grille (degrés)"); ax.set_ylabel(r"$\delta_{\max}-\delta_{\mathrm{lu}}$ (degrés)")
    ax.legend(fontsize=7, loc="lower right")
    sauver(fig, "fig_convergence")
    assert np.all(erreurs >= 0) and np.all(erreurs <= pas)
    res["convergence"] = {"N": Ns.tolist(), "pas_deg": pas.tolist(), "erreur_deg": erreurs.tolist()}

    with open("resultats.json", "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, ensure_ascii=False, default=float)
    print(json.dumps(res, indent=2, ensure_ascii=False, default=float))

if __name__ == "__main__":
    main()
