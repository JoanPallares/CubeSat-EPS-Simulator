"""
validate_solar_cell.py

Session 1 deliverable:
  1. Fit the single-diode model to the AzurSpace 3G30A datasheet (BOL).
  2. Verify the model reproduces Isc, Voc, Vmp, Imp, Pmax within tolerance.
  3. Plot I-V and P-V curves at reference conditions and at a couple of
     off-reference irradiance/temperature points (sanity check of the
     translation equations, useful later for eclipse/sunlit modeling).
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import matplotlib.pyplot as plt
from solar_cell import (SolarCell, fit_datasheet_params,
                         REF_ISC, REF_VOC, REF_VMP, REF_IMP, REF_G, REF_T)

OUT_DIR = os.path.join(os.path.dirname(__file__), "..", "outputs")
os.makedirs(OUT_DIR, exist_ok=True)


def main():
    print("=" * 70)
    print("Fitting single-diode model to AzurSpace 3G30A datasheet (BOL)")
    print("=" * 70)

    params, sol = fit_datasheet_params()
    print(f"Fit converged: {sol.success}, cost = {sol.cost:.3e}")
    print(f"  n   = {params.n:.4f}")
    print(f"  Rs  = {params.Rs*1000:.3f} mOhm")
    print(f"  Rsh = {params.Rsh:.2f} Ohm")
    print(f"  Iph = {params.Iph_ref*1000:.3f} mA")
    print(f"  I0  = {params.I0_ref:.4e} A")

    cell = SolarCell(params)
    curve_ref = cell.iv_curve(G=REF_G, T=REF_T)

    print("\nValidation vs. datasheet (BOL, AM0 1367 W/m^2, 28 C):")
    print(f"{'Metric':<8}{'Datasheet':>12}{'Model':>12}{'Error':>10}")
    for name, target, model in [
        ("Isc [A]", REF_ISC, curve_ref["Isc"]),
        ("Voc [V]", REF_VOC, curve_ref["Voc"]),
        ("Vmp [V]", REF_VMP, curve_ref["Vmp"]),
        ("Imp [A]", REF_IMP, curve_ref["Imp"]),
        ("Pmax [W]", REF_VMP * REF_IMP, curve_ref["Pmax"]),
    ]:
        err = 100 * (model - target) / target
        print(f"{name:<8}{target:>12.4f}{model:>12.4f}{err:>9.2f}%")
    print(f"Fill Factor: {curve_ref['FF']:.4f}")

    # --- Sensitivity check: irradiance and temperature sweeps ---
    conditions = [
        (1367.0, 28.0 + 273.15, "1367 W/m^2, 28 C (BOL ref.)"),
        (1367.0, 60.0 + 273.15, "1367 W/m^2, 60 C (hot, sunlit)"),
        (1367.0, -20.0 + 273.15, "1367 W/m^2, -20 C (cold, sunlit)"),
        (683.5, 28.0 + 273.15, "50% irradiance (partial/terminator)"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    colors = plt.cm.viridis(np.linspace(0, 0.85, len(conditions)))

    for (G, T, label), c in zip(conditions, colors):
        curve = cell.iv_curve(G=G, T=T)
        axes[0].plot(curve["V"], curve["I"], color=c, label=label)
        axes[1].plot(curve["V"], curve["P"], color=c, label=label)
        axes[0].plot(curve["Vmp"], curve["Imp"], "o", color=c, ms=5)
        axes[1].plot(curve["Vmp"], curve["Pmax"], "o", color=c, ms=5)

    axes[0].set_xlabel("Voltage [V]")
    axes[0].set_ylabel("Current [A]")
    axes[0].set_title("I-V curve — AzurSpace 3G30A (single-diode model)")
    axes[0].grid(alpha=0.3)
    axes[0].legend(fontsize=8)

    axes[1].set_xlabel("Voltage [V]")
    axes[1].set_ylabel("Power [W]")
    axes[1].set_title("P-V curve — MPP marked")
    axes[1].grid(alpha=0.3)
    axes[1].legend(fontsize=8)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, "solar_cell_iv_pv_curves.png")
    plt.savefig(out_path, dpi=160)
    print(f"\nPlot saved to: {out_path}")


if __name__ == "__main__":
    main()
