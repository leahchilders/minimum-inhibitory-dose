# src/regeos_params.py
import numpy as np

# PD parameters (psi_max, psi_min, n, MIC) from Regoes et al. 2004

# Ciprofloxacin
half_life_c = 4 # Bayer HealthCare Pharmaceuticals 2023 (label)
lam_c = np.log(2) / half_life_c
cip = {
    "lam": lam_c,
    "psi_max": 0.88,
    "psi_min": -6.5,
    "n": 1.1,
    "MIC": 0.017, 
}

# Ampicillin
half_life_a = 1 # Pfizer 2020 (label)
lam_a = np.log(2) / half_life_a
amp = {
    "lam": lam_a,
    "psi_max": 0.75,
    "psi_min": -4.0,
    "n": 0.75,
    "MIC": 3.4,
}

# Rifampin
half_life_r = 3.5 # Sanofi-Aventis 2022 (label); dose-dependent, this is for 600 mg
lam_r = np.log(2) / half_life_r
rif = {
    "lam": lam_r,
    "psi_max": 0.70,
    "psi_min": -4.3,
    "n": 2.5,
    "MIC": 12.0,
}

# Streptomycin
half_life_s = 2.5 # Turnidge 2003, Zhu et al. 2001
lam_s = np.log(2) / half_life_s
stp = {
    "lam": lam_s,
    "psi_max": 0.89,
    "psi_min": -8.8,
    "n": 1.9,
    "MIC": 18.5,
}

# Tetracycline
half_life_t = 9 # National Center for Biotechnology Information 2004
lam_t = np.log(2) / half_life_t
tet = {
    "lam": lam_t,
    "psi_max": 0.81,
    "psi_min": -8.1,
    "n": 0.61,
    "MIC": 0.67,
}

def get_params():
    return {"cip": cip, "amp": amp, "rif": rif, "stp": stp, "tet": tet}

