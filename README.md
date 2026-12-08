# Fatigue crack growth in perforated 316L stainless steel

This Python package reproduces published crack growth curves from a multi-laboratory 316L stainless steel study and asks how well a Paris-type growth law transfers to a different laboratory. It aligns crack growth rate and stress intensity measurements by crack-tip position, checks the reconstructed curves against the published data, and compares three models by holding out one laboratory at a time.

![Reconstructed crack growth curves at two nominal loads and model error for each held-out laboratory](docs/fatigue-growth.png)

## Results

The workflow recovered **2,204 published points** across five series in Figures 15 and 16, with exact agreement at the precision of the CSV files. Each Team 9 high-load figure export has five additional points beyond the corresponding position tables. The reconstruction stops where those tables end.

The transfer analysis used **1,564 positive observations from 12 traces across five laboratory groups**. The lowest aggregate error came from the local stress intensity ranges supplied by the source teams. They reduced error in four of five laboratory groups. The simple position correction increased aggregate error relative to the local stress intensity model.

| Model | Held-out RMSE in ln(growth rate) |
| --- | ---: |
| Nominal straight edge crack | 0.612 |
| Local stress intensity from source tables | **0.424** |
| Local stress intensity with a position term | 0.452 |

## Run the analysis

Use Python 3.10 or newer. From the repository root:

```sh
python -m pip install .
fatigue-growth --output output
```

The command downloads and checks the SHA-256 of the versioned Zenodo archive. To rerun without network access, pass a previously downloaded copy of the [source archive](https://zenodo.org/records/3891441/files/data.zip?download=1).

```sh
fatigue-growth --archive path/to/data.zip --output output
```

The output directory contains `curves.csv` with the reconstructed points, `results.json` with alignment counts, fit coefficients and errors by laboratory, and `fatigue-growth.png` with the figure above.

For your own position tables, the reusable alignment function accepts two arrays with columns `position_mm, value`.

```python
from fatigue_growth import align_by_position

paired = align_by_position(growth_table, stress_intensity_table)
print(paired.position_mm, paired.rate_um_cycle, paired.intensity_mpa_sqrt_m)
```

## Analysis choices

- **Match by crack-tip position.** Preserve the deposited pairing when both position grids are identical. Otherwise average any duplicate intensity values at each position and interpolate linearly onto the growth-rate grid within the measured support. The published paired CSVs serve as a comparison after reconstruction. Their headers list the columns in reverse order relative to the data.
- **Compare three predictors of growth rate.** Fit a log-linear Paris-type relation using either nominal mode-I stress intensity for a straight edge crack or the local stress intensity supplied by the measurement teams. A third fit adds the exploratory term `max(0, 1 - abs(x - 25) / 5)` with position `x` in mm. The nominal model uses the 50 mm width, 4 mm thickness, load ratio 0.1 and the nominal peak load of 16 or 22.5 kN. Its geometry factor is the finite-width single-edge polynomial in [Chatzigeorgiou et al. (2020), Eq. 14](https://doi.org/10.3221/IGF-ESIS.53.24).
- **Evaluate transfer by laboratory.** Use positive growth rates and intensity ranges between 9 and 29 mm. Give equal weight to each laboratory and each trace within that laboratory so that denser tables do not dominate the comparison. Keep opposing specimen faces together and group Team 6 with Team 4 because its series was acquired there.

The comparison is specific to the selected 316L geometry, load range and measurements. Local stress intensity is supplied for the held-out laboratory, so this measures transfer conditional on that information. Differences in apparatus and in how teams estimate stress intensity contribute to between-laboratory variation. The position term is an empirical sensitivity check.

## Data and credit

The experimental data are from Langlois et al. (2020), [Zenodo v2, DOI 10.5281/zenodo.3891441](https://zenodo.org/records/3891441), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The accompanying study is published in [*Engineering Fracture Mechanics*, 235, 107157](https://doi.org/10.1016/j.engfracmech.2020.107157).

The figure adapts the deposited data through position alignment, filtering for log-scale display, and a new cross-laboratory analysis. The experimental measurements and published curves are credited to the original study.

## Software license

The repository owner's original software and documentation are licensed under the [PolyForm Noncommercial License 1.0.0](LICENSE). Use of that material outside the permitted purposes requires separate permission from the owner.

Langlois et al.'s experimental traces and published growth curves remain available under CC BY 4.0.
