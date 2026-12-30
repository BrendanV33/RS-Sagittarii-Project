#!/usr/bin/env python3
"""RS Sagittarii: TESS observations, PHOEBE simulation, and residual analysis.

Based on the parameters in Brendan Valenzuela's three original scripts.
Run using Spyder's Run File button or: python RS_Sgr_Combined.py
All seven PNG files and both NPZ data files are saved beside this script.
"""

from pathlib import Path
import sys
import numpy as np
import matplotlib
import matplotlib.pyplot as plt

FOLDER = Path(__file__).resolve().parent
PERIOD = 2.4156835
T0 = 2452502.4058
TARGET = "TIC 62280889"
SECTOR = 66
N_PHASES = 501


def display_plot():
    """Keep GUI windows responsive; PNG output does not require a GUI."""
    if matplotlib.get_backend().lower() != "agg":
        plt.show(block=False)


def save_plot(fig, filename, **kwargs):
    path = FOLDER / filename
    fig.savefig(path, dpi=300, **kwargs)
    print(f"Saved: {path}", flush=True)
    display_plot()


def observations():
    import lightkurve as lk

    print("\n===== 1. TESS OBSERVATIONS =====", flush=True)
    search = lk.search_lightcurve(
        TARGET, mission="TESS", sector=SECTOR, author="SPOC", exptime=120
    )
    print(search, flush=True)
    if len(search) == 0:
        raise RuntimeError("No matching TESS observations found.")

    lc = search[0].download()
    if lc is None:
        raise RuntimeError("TESS download failed.")
    lc = lc.remove_nans().normalize()

    times = np.asarray(lc.time.jd, dtype=float)
    btjd = np.asarray(lc.time.value, dtype=float)
    flux = np.asarray(lc.flux.value, dtype=float)
    flux_err = np.asarray(lc.flux_err.value, dtype=float)
    valid = np.isfinite(times) & np.isfinite(btjd) & np.isfinite(flux)
    times, btjd, flux, flux_err = (
        arr[valid] for arr in (times, btjd, flux, flux_err)
    )
    if not len(times):
        raise RuntimeError("No valid TESS observations remain.")

    phase = ((times - T0) / PERIOD) % 1
    np.savez(FOLDER / "observed_data.npz", time=times, phase=phase,
             flux=flux, flux_err=flux_err)

    fig, ax = plt.subplots(figsize=(12, 5))
    ax.scatter(btjd, flux, s=1)
    ax.set(xlabel="Time (BTJD)", ylabel="Normalized Flux",
           title="RS Sagittarii - TESS Sector 66")
    ax.grid(alpha=0.2)
    fig.tight_layout()
    save_plot(fig, "Observed_Light_Curve.png")

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.scatter(phase, flux, s=2, color="black")
    ax.set(xlabel="Orbital Phase", ylabel="Normalized Flux", xlim=(0, 1),
           title="RS Sagittarii - Observed Light Curve")
    ax.grid(alpha=0.2)
    fig.tight_layout()
    save_plot(fig, "Phase_Folded_Observations.png")

    print(f"Observational data saved ({len(flux)} points).", flush=True)
    return phase, flux


def theoretical_model():
    import phoebe

    print("\n===== 2. PHOEBE MODEL =====", flush=True)
    b = phoebe.default_binary()
    for key, value in {
        "period": PERIOD, "incl": 82.829, "ecc": 0.0,
        "q": 0.325, "sma": 17.32
    }.items():
        b.set_value(key, component="binary", value=value)

    b.set_value("teff", component="primary", value=19000)
    b.set_value("teff", component="secondary", value=9680)
    b.set_value("requiv", component="primary", value=5.524)
    b.add_constraint("semidetached", "secondary")
    b.set_value_all("gravb_bol", 1.0)
    b.set_value_all("irrad_frac_refl_bol", 1.0)
    b.set_value_all("syncpar", 1.0)

    phases = np.linspace(0, 1, N_PHASES)
    b.add_dataset("lc", compute_phases=phases,
                  passband="TESS:T", dataset="lc01")
    b.add_dataset("rv", compute_phases=phases, dataset="rv01")
    b.add_dataset("mesh", compute_phases=[0.25], columns=["teffs"],
                  dataset="mesh01")
    b.add_dataset("orb", compute_phases=phases, dataset="orb01")

    print("Computing RS Sagittarii model...", flush=True)
    b.run_compute()
    print("Model computation complete.", flush=True)

    times = np.asarray(b.get_value("times@lc01@model"), dtype=float)
    flux = np.asarray(b.get_value("fluxes@lc01@model"), dtype=float)
    phase = np.asarray(b.to_phase(times), dtype=float) % 1
    if not len(flux) or not np.all(np.isfinite(flux)) or np.max(flux) <= 0:
        raise RuntimeError("PHOEBE returned invalid model fluxes.")
    flux = flux / np.max(flux)
    order = np.argsort(phase)
    phase, flux = phase[order], flux[order]
    phase, unique = np.unique(phase, return_index=True)
    flux = flux[unique]
    np.savez(FOLDER / "model_data.npz", phase=phase, flux=flux)

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(phase, flux, color="black", linewidth=1.5)
    ax.set(xlabel="Orbital Phase", ylabel="Normalized Flux", xlim=(0, 1),
           title="RS Sagittarii - Theoretical TESS Light Curve")
    ax.grid(alpha=0.2)
    fig.tight_layout()
    save_plot(fig, "Theoretical_Light_Curve.png")
    return b, phase, flux


def normalize_flux(phase, flux):
    mask = (((phase > 0.20) & (phase < 0.30)) |
            ((phase > 0.70) & (phase < 0.80)))
    if not np.any(mask):
        raise ValueError("No samples in out-of-eclipse normalization windows.")
    reference = np.median(flux[mask])
    if not np.isfinite(reference) or reference <= 0:
        raise ValueError("Invalid normalization reference.")
    return flux / reference


def compare_curves(obs_phase, obs_flux, model_phase, model_flux):
    print("\n===== 3. OBSERVED VS THEORETICAL =====", flush=True)
    model_flux = normalize_flux(model_phase, model_flux)
    obs_flux = normalize_flux(obs_phase, obs_flux)
    predicted_flux = np.interp(obs_phase, model_phase, model_flux, period=1.0)
    residuals = obs_flux - predicted_flux
    rms = np.sqrt(np.mean(residuals**2))

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(12, 8), sharex=True,
        gridspec_kw={"height_ratios": [3, 1]}
    )
    ax1.scatter(obs_phase, obs_flux, s=2, color="black", alpha=0.4,
                label="TESS Observations")
    ax1.plot(model_phase, model_flux, color="red", linewidth=2,
             label="PHOEBE Model")
    ax1.set(ylabel="Normalized Flux",
            title="RS Sagittarii - Observed vs Theoretical")
    ax1.legend()
    ax1.grid(alpha=0.2)

    ax2.scatter(obs_phase, residuals, s=2, color="blue", alpha=0.4)
    ax2.axhline(0, color="black", linestyle="--")
    ax2.set(xlabel="Orbital Phase", ylabel="O - C", xlim=(0, 1))
    ax2.grid(alpha=0.2)
    fig.tight_layout()
    save_plot(fig, "RS_Sgr_Comparison.png", bbox_inches="tight")

    print("Number of observations:", len(obs_flux))
    print("RMS residual:", rms)
    print("Mean residual:", np.mean(residuals))
    print("Standard deviation:", np.std(residuals), flush=True)


def additional_plots(b):
    print("\n===== 4. RADIAL VELOCITY, ROCHE GEOMETRY, ORBITS =====", flush=True)
    plots = [
        ("Radial_Velocity_Curves.png", dict(dataset="rv01", x="phases")),
        ("Roche_Geometry.png", dict(dataset="mesh01", fc="teffs",
                                   fcmap="plasma", ec="black")),
        ("Orbital_Trajectories.png", dict(dataset="orb01", x="us", y="vs"))
    ]
    failed = []
    for filename, options in plots:
        print(f"Generating {filename}...", flush=True)
        try:
            # Use the actual Matplotlib figure returned by PHOEBE.
            # The separate figure prevents Autofig from clearing another plot.
            fig = plt.figure(figsize=(10, 6))
            _, mplfig = b.plot(fig=fig, show=False,
                               save=str(FOLDER / filename), **options)
            if mplfig is not None and mplfig.axes:
                save_plot(mplfig, filename)
            elif fig.axes:
                save_plot(fig, filename)
            else:
                raise RuntimeError("PHOEBE did not return a populated figure.")
        except Exception as exc:
            failed.append(filename)
            print(f"Could not create {filename}: {exc}", file=sys.stderr,
                  flush=True)
    return failed


def print_parameters(b):
    print("\n===== PHYSICAL PARAMETERS =====")
    print(b.filter(context="component"))
    for component in ("primary", "secondary"):
        print(f"\n{component.upper()}")
        for param, label, unit, precision in [
            ("mass", "Mass", "solar masses", 4),
            ("requiv", "Radius", "solar radii", 4),
            ("teff", "Temperature", "K", 1),
            ("logg", "Surface gravity (log g)", "", 4),
        ]:
            value = b.get_value(param, component=component, context="component")
            print(f"{label}: {value:.{precision}f} {unit}")


def main():
    plt.close("all")
    print(f"Output folder: {FOLDER}", flush=True)
    print(f"Matplotlib backend: {matplotlib.get_backend()}", flush=True)
    try:
        obs_phase, obs_flux = observations()
        b, model_phase, model_flux = theoretical_model()
        # Save the comparison before trying specialized PHOEBE plots.
        compare_curves(obs_phase, obs_flux, model_phase, model_flux)
        failures = additional_plots(b)
        print_parameters(b)
        if failures:
            raise RuntimeError("Some PHOEBE plots failed: " + ", ".join(failures))
        print("\n===== PROJECT COMPLETE =====", flush=True)
        print(f"All seven plots saved to: {FOLDER}", flush=True)
    finally:
        if matplotlib.get_backend().lower() != "agg":
            plt.show()


if __name__ == "__main__":
    main()
