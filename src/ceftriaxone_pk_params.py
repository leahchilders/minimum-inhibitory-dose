# src/ceftriaxone_pk_params.py

half_life = 7.5  # hours; Unemo et al. 2024
vol = 10  # L; Roche Laboratories 2009, Garot et al. 2011
u_free_unbound = 0.05  # fraction; Unemo et al. 2024
p_free_unbound = 0.10  # fraction; Allan-Blitz et al. 2024, Blumer et al. 2005
u_ratio_to_plasma = 1  # fraction
p_ratio_to_plasma = 0.2  # fraction; Kong et al. 2019


def get_uro_params():
    return {
        "half_life": half_life,
        "vol": vol,
        "free_unbound": u_free_unbound,
        "ratio_to_plasma": u_ratio_to_plasma,
        "pk_factor": vol / (u_free_unbound * u_ratio_to_plasma),
    }


def get_pharynx_params():
    return {
        "half_life": half_life,
        "vol": vol,
        "free_unbound": p_free_unbound,
        "ratio_to_plasma": p_ratio_to_plasma,
        "pk_factor": vol / (p_free_unbound * p_ratio_to_plasma),
    }

def get_pk_factor(location):
    if location == "uro":
        return get_uro_params()["pk_factor"]
    elif location == "pharynx":
        return get_pharynx_params()["pk_factor"]
    else:
        raise ValueError("Invalid location")
