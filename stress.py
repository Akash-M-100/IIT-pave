# stress.py
# =========================================================
# STEP 2: Stress and strain computation (Elastic theory)
# Axisymmetric multilayer elastic system (IITPAVE style)
# =========================================================

import math


def lame_constants(E, nu):
    """
    Compute Lamé constants from Young's modulus and Poisson's ratio
    E  : MPa
    nu : -
    """
    lam = (E * nu) / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    return lam, mu



def compute_stress_strain(u, du_dr, du_dz, w, dw_dr, dw_dz, r, z, layers):

    # ---- layer detection (same as before) ----
    depth = 0.0
    layer = layers[-1]
    for lyr in layers:
        if lyr["h"] is None or z <= depth + lyr["h"]:
            layer = lyr
            break
        depth += lyr["h"]

    E, nu = layer["E"], layer["nu"]
    lam, mu = lame_constants(E, nu)

    # ---- strains (CORRECT) ----
    eps_r = du_dr
    eps_z = dw_dz

    if r > 1e-8:
        eps_t = u / r
    else:
        eps_t = eps_r

    gamma_rz = du_dz + dw_dr

    # ---- stresses (Hooke’s law) ----
    trace = eps_r + eps_t + eps_z

    sigma_r = lam * trace + 2 * mu * eps_r
    sigma_t = lam * trace + 2 * mu * eps_t
    sigma_z = lam * trace + 2 * mu * eps_z
    tau_rz  = mu * gamma_rz

    return {
        "SigmaZ": sigma_z,
        "SigmaR": sigma_r,
        "SigmaT": sigma_t,
        "TauRZ": tau_rz,
        "DispZ": w,
        "epZ": eps_z,
        "epR": eps_r,
        "epT": eps_t
    }
