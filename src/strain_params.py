# src/strain_params.py
import numpy as np


class StrainParams:
    def __init__(
        self,
        strain="",

        psi_max=0.0,
        psi_min=0.0,
        n=0.0,
        MIC=0.0,
        half_life=0.0,
        antibiotic="",
        year_reported_or_discovered=None,
        year_isolated=None,
        source=None,
        source_year=None,
        reference_strain=False,
        clinical_isolate=False,
        
    ):
        self.strain = strain

        self.psi_max = psi_max
        self.psi_min = psi_min
        self.n = n
        self.MIC = MIC
        self.half_life = half_life

        self.antibiotic = antibiotic
        self.year_reported_or_discovered = year_reported_or_discovered
        self.year_isolated = year_isolated
        self.source = source
        self.source_year = source_year
        self.reference_strain = reference_strain
        self.clinical_isolate = clinical_isolate
    # Calculate the decay rate from the half-life
    @property
    def lam(self):
        hl = self.half_life
        return 0.0 if hl == 0 else float(np.log(2) / hl)
