# RC-HGPT2 (v2.0) / Model 2

Frozen source code accompanying the GMD manuscript
*Regional Calibration of HGPT2 Grid Coefficients for Improved Weighted Mean
Temperature Estimation over China: a case study with RC-HGPT2 (v2.0)*.

Model 2 is the recommended configuration of RC-HGPT2 and corresponds to the
version identified in the manuscript title. It extends the surface-temperature
correction with annual, semiannual and diurnal Fourier terms:

    Tm = Tm_H + a2 + b2*(Ts - Ts_H)
        + c2*cos(d) + d2*sin(d)       annual       d = 2*pi*doy/365.25
        + e2*cos(2d) + f2*sin(2d)    semiannual
        + g2*cos(u) + h2*sin(u)      diurnal      u = 2*pi*hour/24

hour MUST be UTC (0-23). BJT/UTC+8 input must be shifted as a whole datetime
with doy rolled over accordingly. 7-argument interface; no semidiurnal term.

## Contents
| File | Description |
|---|---|
| `Model2.m` | Evaluation function, 2x2 neighbouring-grid bilinear interpolation |
| `demo_Model2.m` | Two worked examples + reproducibility check |
| `Model2_coeff.mat` | `Lat`, `Lon` and `Model2a2`..`Model2h2`, 153 x 281 at 0.25 deg |
| `MANIFEST.txt` | Per-file coefficient names, dimensions and units |
| `CITATION.cff` | Citation metadata read by Zenodo |

## Requirements
MATLAB (no external toolbox required). No hard-coded absolute paths.

## Run
Open this folder in MATLAB and execute `demo_Model2.m`. It clears the
persistent cache, prints the grid coverage and coefficient ranges, evaluates
two example points (doy=1/00UTC and doy=38/12UTC) and checks reproducibility.
After editing the .mat, run `clear Model2` before re-calling the function.

## Input data
ERA5 (Copernicus Climate Data Store) and IGRA v2 (NOAA/NCEI) are NOT
redistributed here. See the manuscript's Code and data availability section
for their DOIs.

## Licence
MIT; see `LICENSE`.

## Cite
Cite the Zenodo DOI of this exact version, not the GitHub URL:
`https://doi.org/10.5281/zenodo.YYYYYYY` (fill after Release is published).
Development versions: https://github.com/paper-qx/RC-HGPT2-v2