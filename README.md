# Repository accompanying "The minimum inhibitory dose (MID): a dynamic alternative to the minimum inhibitory concentration (MIC) for guiding antibiotic treatment"

## Leah Childers, Sören Abel, Bente Børud, Pia Abel zur Wiesch, Jessica M. Conway

### Citation

If you use this code, please cite the paper:

Childers L, Abel S, Børud B, Abel zur Wiesch P, Conway JM. The minimum inhibitory dose (MID): a dynamic alternative to the minimum inhibitory concentration (MIC) for guiding antibiotic treatment. *bioRxiv*. 2026. doi: 10.64898/2026.12.03.771163.

Zenodo: [https://zenodo.org/records/24795046](https://zenodo.org/records/24795046)

### Contents

- `data`: contains reported *Neisseria gonorrhoeae* vs. Ceftriaxone surveillance data for CDC's GISP 2016--2023 and data summaries for the NIPH's private data 2016--2025.
- `src`: contains a Python source code module used to calculate the MID, MID/T, and $\mathrm{MID}^{(\mu)}$ used to compute results in the paper. Also contains data from Regoes et al. (2004) and Gubenšek et al. (2022) as importable Python objects.
- `notebook_demo`: contains a Python Jupyter notebook which gives examples of how to use the Python source code for both the Regoes et al. (2004) parameters and the Gubenšek et al. (2022) strains of *Neisseria gonorrhoeae*.
- `selected_figures`: contains four notebooks to generate selected figures in the main text and supplementary material which are from MID and related calculations rather than illustrative.
- `MID-repository-bibliography.md`: contains citations for the sources used in this repository. (Each source is also cited in the paper)

### Requirements

Any modern version of Python, + NumPy and Matplotlib. The results in the paper were computed with Python 3.12.12, NumPy 2.4.4, and Matplotlib 3.10.9, pinned in `requirements.txt`. To run the notebooks you also need Jupyter. From the repository root,

```
pip install -r requirements.txt jupyter
```

The LaTeX option for the plots defaults to `False` but can be set to `True` if you have LaTeX installed. The paper figures were generated with LaTeX enabled. The saved outputs were generated with LaTeX enabled and have not been re-run since the setting was switched back to `False`.

### License

- The code (`src`, `notebook_demo`, `selected_figures`) is released under the MIT License (see `LICENSE`). 
- The data files in `data` are released under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/); please cite the sources listed in `data/data-specific-bibliography.md` when reusing them. 
- The Norwegian surveillance summaries in `data/niph_2016_2025_mic_percentiles.csv` were provided by the Norwegian Institute of Public Health and are reproduced with permission. Access to these data are restricted.
