"""Champ sur l'axe de l'aimant à trois anneaux, anneaux radiaux en N secteurs.
Version sans magpylib : numpy seul (intégration directe des dipôles).
python aimant_3anneaux_numpy.py
"""
import numpy as np

BR, RI, RO = 1.3, 3e-3, 20e-3          # T, m, m
HC, HS = 16e-3, 16e-3                  # longueurs des anneaux central et latéraux (m)
V = 40.0                               # rad T^-1 m^-1, TGG à 1064 nm
NR, NZ, NPHI = 60, 48, 24              # points d'intégration (r, z', phi par secteur)

def grille(z1, z2, phi1, phi2, nphi):
    """Points milieux et volumes élémentaires dV = r dr dphi dz'."""
    r = RI + (np.arange(NR) + 0.5) * (RO - RI) / NR
    zp = z1 + (np.arange(NZ) + 0.5) * (z2 - z1) / NZ
    ph = phi1 + (np.arange(nphi) + 0.5) * (phi2 - phi1) / nphi
    R, Z, P = np.meshgrid(r, zp, ph, indexing='ij')
    dV = R * (RO - RI) / NR * (z2 - z1) / NZ * (phi2 - phi1) / nphi
    return R, Z, P, dV

def bz_axe(z, n_sect):
    """B_z (T) au point (0, 0, z) ; dipôle J dV : B = [3(J.R)R/|R|^5 - J/|R|^3] dV / 4pi."""
    # anneau central, J = (0, 0, -BR)
    R, Z, P, dV = grille(-HC / 2, HC / 2, 0, 2 * np.pi, 4 * NPHI)
    d = z - Z; D2 = R**2 + d**2
    b = np.sum((-3 * BR * d**2 / D2**2.5 + BR / D2**1.5) * dV)
    # anneaux radiaux : vers l'axe en amont (s=-1), vers l'extérieur en aval (s=+1)
    for s, (z1, z2) in ((-1, (-HC / 2 - HS, -HC / 2)), (+1, (HC / 2, HC / 2 + HS))):
        for k in range(n_sect):
            p1, p2 = 2 * np.pi * k / n_sect, 2 * np.pi * (k + 1) / n_sect
            R, Z, P, dV = grille(z1, z2, p1, p2, NPHI)
            d = z - Z; D2 = R**2 + d**2
            JR = -s * BR * R * np.cos(P - (p1 + p2) / 2)   # J.R, J selon la bissectrice du secteur
            b += np.sum(3 * JR * d / D2**2.5 * dV)
    return b / (4 * np.pi)

z = np.linspace(-10e-3, 10e-3, 121)
for n in (8, 16, 64):
    bz = np.array([bz_axe(t, n) for t in z])
    for L in np.arange(8e-3, 30e-3, 0.05e-3):       # L centrée telle que V int B dz = pi/4
        m = np.abs(z) <= L / 2 + 1e-12
        zi = np.linspace(-L / 2, L / 2, 201)
        if V * np.trapezoid(np.interp(zi, z, bz), zi) >= np.pi / 4:
            break
    print(f"N = {n:2d} secteurs : Bz(0) = {bz[60]:.3f} T, L(45°) = {L*1e3:.2f} mm")

# contrôle : avec 64 secteurs on retrouve le modèle des charges (1,496 T au centre)
assert abs(bz_axe(0.0, 64) - 1.496) < 0.01
