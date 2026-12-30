# RS Sagittarii — Eclipsing Binary Star Modeling

**Brendan Valenzuela | Computational Physics | University of Dallas**

This project investigates the eclipsing binary star system RS Sagittarii by constructing a physical binary-star model and comparing its predicted light curve with real photometric observations from NASA's Transiting Exoplanet Survey Satellite (TESS). The objective is to reproduce key features of the system's light curve and visualize its orbital dynamics and Roche geometry.

## Results and visualizations

### Observed vs. theoretical light curves

![Comparison of TESS observations and PHOEBE model, with residuals](RS_Sgr_Comparison.png)

The observations and theoretical flux are normalized using out-of-eclipse phase windows. The model is interpolated onto the observational phases; observed-minus-calculated (O−C) residuals and their RMS are computed to quantify agreement.

### Roche geometry

![PHOEBE Roche geometry of RS Sagittarii](Roche_Geometry.png)

The model constrains the secondary to fill its Roche lobe, representing a semi-detached binary. The surface mesh visualizes temperature-dependent geometry.

### Radial velocities

![Predicted radial velocity curves](Radial_Velocity_Curves.png)

The model calculates the projected orbital velocities of both stars as a function of orbital phase. These are theoretical predictions, not a fit to observed radial velocity data.

## Model parameters

| Parameter | Value |
|---|---:|
| Orbital period | 2.4156835 days |
| Orbital inclination | 82.829° |
| Eccentricity | 0 |
| Mass ratio, secondary / primary | 0.325 |
| Binary semimajor axis | 17.32 solar radii |
| Primary effective temperature | 19,000 K |
| Secondary effective temperature | 9,680 K |
| Primary equivalent radius | 5.524 solar radii |
| Model phase samples | 501 |

## Methodology

1. Retrieve the 120-second-cadence SPOC TESS Sector 66 light curve for TIC 62280889 using Lightkurve.
2. Remove invalid measurements, normalize stellar flux and phase-fold the time series using the adopted orbital period and epoch.
3. Build a semi-detached binary model using PHOEBE 2, with synchronous rotation and a circular orbit.
4. Compute synthetic TESS-band photometry, radial velocities, orbital trajectories and Roche surface geometry.
5. Compare the theoretical and observed light curves and calculate residual statistics.

## Run the model

Install the required Python packages:

```bash
python -m pip install numpy matplotlib lightkurve phoebe
```

Run from the repository directory:

```bash
python RS_Sgr_Combined.py
```

Internet access is required for retrieval of TESS observations and any PHOEBE passband data not already cached. A compatible PHOEBE 2 environment is required; model computation can take several minutes. The script saves its figures and numerical data in the same directory.

## Outputs

- Observational, phase-folded and theoretical light curves
- Observed–theoretical light-curve comparison and residuals
- Predicted radial velocity curves
- Roche geometry and orbital trajectories
- Observational and model data in NumPy NPZ format

## Scope and limitations

The model adopts predetermined physical parameters rather than optimizing them against the TESS data. It is a computational reproduction and comparison, not a new best-fit orbital solution. The combined script uses a simplified model without starspots and one TESS sector; additional sectors, spot modeling, and spectroscopic fitting are potential extensions.

## Tools and data

- [TESS data archive (MAST)](https://mast.stsci.edu/)
- [PHOEBE 2](https://phoebe-project.org/) — physics-based eclipsing binary model
- [Lightkurve](https://lightkurve.github.io/lightkurve/) — photometric data retrieval and processing
- NumPy and Matplotlib
