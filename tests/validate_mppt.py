"""
validate_mppt.py

Session 3 deliverable:
  1. Run Perturb & Observe and Incremental Conductance MPPT against the
     solar_cell.py single-diode model under a time-varying irradiance
     profile (step changes, emulating passing shadows / attitude changes).
  2. Compare tracked power vs. the true MPP power, report tracking
     efficiency (energy tracked / energy available).
  3. Compare two P&O step sizes to show the classic speed-vs-ripple
     trade-off.
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import matplotlib.pyplot as plt
from solar_cell import SolarCell, fit_datasheet_params, REF_T
from mppt import PerturbObserveMPPT, IncrementalConductanceMPPT, simulate_mppt

OUT_DIR = os.path.join(os.path.dirname(__file__), "..", "outputs")
os.makedirs(OUT_DIR, exist_ok=True)


def irradiance_profile(n, dt):
    """Piecewise-constant G(t) [W/m^2]: full sun -> partial shading -> full
    sun -> brief near-total shading -> recovery, to stress-test tracking."""
    t = np.arange(n) * dt
    G = np.full(n, 1367.0)
    G[(t >= 20) & (t < 45)] = 700.0
    G[(t >= 45) & (t < 70)] = 1367.0
    G[(t >= 70) & (t < 80)] = 150.0
    G[(t >= 80)] = 1367.0
    return G


def main():
    params, _ = fit_datasheet_params()
    cell = SolarCell(params)

    dt = 0.2  # controller update period [s]
    n = int(100 / dt)
    G_profile = irradiance_profile(n, dt)

    v0 = 2.0  # initial operating voltage guess [V]

    print("=" * 70)
    print("MPPT tracking comparison")
    print("=" * 70)

    po_fast = PerturbObserveMPPT(v_init=v0, step=0.02)
    res_po_fast = simulate_mppt(cell, po_fast, G_profile, dt=dt)
    print(f"P&O (step=0.02V): tracking efficiency = {100*res_po_fast.tracking_efficiency:.2f}%")

    po_slow = PerturbObserveMPPT(v_init=v0, step=0.005)
    res_po_slow = simulate_mppt(cell, po_slow, G_profile, dt=dt)
    print(f"P&O (step=0.005V): tracking efficiency = {100*res_po_slow.tracking_efficiency:.2f}%")

    incc = IncrementalConductanceMPPT(v_init=v0, step=0.02)
    res_incc = simulate_mppt(cell, incc, G_profile, dt=dt)
    print(f"IncCond (step=0.02V): tracking efficiency = {100*res_incc.tracking_efficiency:.2f}%")

    # --- Plots ---
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))

    axes[0, 0].plot(res_po_fast.t, res_po_fast.G, color="black")
    axes[0, 0].set_xlabel("Time [s]")
    axes[0, 0].set_ylabel("Irradiance [W/m^2]")
    axes[0, 0].set_title("Test irradiance profile")
    axes[0, 0].grid(alpha=0.3)

    axes[0, 1].plot(res_po_fast.t, res_po_fast.v_mpp_true, color="gray", label="True Vmp", linewidth=2)
    axes[0, 1].plot(res_po_fast.t, res_po_fast.v_ref, color="crimson", label="P&O (step=0.02V)", alpha=0.8)
    axes[0, 1].plot(res_po_slow.t, res_po_slow.v_ref, color="steelblue", label="P&O (step=0.005V)", alpha=0.8)
    axes[0, 1].set_xlabel("Time [s]")
    axes[0, 1].set_ylabel("Voltage [V]")
    axes[0, 1].set_title("Tracked operating voltage vs. true Vmp")
    axes[0, 1].legend(fontsize=8)
    axes[0, 1].grid(alpha=0.3)

    axes[1, 0].plot(res_po_fast.t, res_po_fast.p_mpp_true, color="gray", label="True Pmax", linewidth=2)
    axes[1, 0].plot(res_po_fast.t, res_po_fast.p_meas, color="crimson", label="P&O (step=0.02V)", alpha=0.8)
    axes[1, 0].plot(res_po_slow.t, res_po_slow.p_meas, color="steelblue", label="P&O (step=0.005V)", alpha=0.8)
    axes[1, 0].set_xlabel("Time [s]")
    axes[1, 0].set_ylabel("Power [W]")
    axes[1, 0].set_title("Tracked power vs. true MPP power (P&O step comparison)")
    axes[1, 0].legend(fontsize=8)
    axes[1, 0].grid(alpha=0.3)

    axes[1, 1].plot(res_incc.t, res_incc.p_mpp_true, color="gray", label="True Pmax", linewidth=2)
    axes[1, 1].plot(res_incc.t, res_incc.p_meas, color="seagreen", label="Incremental Conductance", alpha=0.8)
    axes[1, 1].plot(res_po_fast.t, res_po_fast.p_meas, color="crimson", label="P&O (step=0.02V)", alpha=0.6)
    axes[1, 1].set_xlabel("Time [s]")
    axes[1, 1].set_ylabel("Power [W]")
    axes[1, 1].set_title("IncCond vs. P&O")
    axes[1, 1].legend(fontsize=8)
    axes[1, 1].grid(alpha=0.3)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, "mppt_tracking.png")
    plt.savefig(out_path, dpi=160)
    print(f"\nPlot saved to: {out_path}")


if __name__ == "__main__":
    main()
