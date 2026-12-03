# src/ceftriaxone_pd_params.py
from strain_params import StrainParams

half_life = 7.5  # Unemo et al. 2024


# strains from Gubenšek et al. 2022. WHOF and WHOX are used in the main text of 
# the present paper. CS03307 is unused but included for completeness. 
WHOF = StrainParams(
    half_life=half_life,
    psi_max=0.79,
    psi_min=-2.0,
    n=0.78,
    MIC=0.00012,
    antibiotic="Ceftriaxone",
    source_year=2022,
    strain="WHOF",
    reference_strain=True,
)


WHOX = StrainParams(
    half_life=half_life,
    psi_max=0.54,
    psi_min=-0.76,
    n=1.7,
    MIC=0.42,
    antibiotic="Ceftriaxone",
    source_year=2022,
    strain="WHOX",
    reference_strain=True,
)


CS03307 = StrainParams(
    half_life=half_life,
    psi_max=0.59,
    psi_min=-0.84,
    n=3.94,
    MIC=0.0029,
    antibiotic="Ceftriaxone",
    source_year=2022,
    strain="CS03307",
    reference_strain=False,
    clinical_isolate=True,
)



def get_pd_params():
    return {
        "WHOF": WHOF,
        "WHOX": WHOX,
        "CS03307": CS03307,
    }
