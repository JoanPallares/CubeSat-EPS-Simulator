"""
validate_battery.py

Session 2 deliverable:
  1. Discharge the NCR18650B cell model at several C-rates (0.2C, 0.5C, 1C)
     and check delivered capacity and voltage sag behave as expected
     (higher C-rate -> lower voltage, capacity-limited stop near rated Ah).
  2. Run a CC-CV charge simulation and check it reaches full SoC with the
     expected CC->CV transition and current taper to cut-off.
  3. Simulate a small 2S1P pack under a constant-power bus load, typical of
     a 1U/3U CubeSat housekeeping load.
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import matplotlib.pyplot as plt
from battery import LiIonCell, BatteryPack, ocv_soc, CELL_CAPACITY_AH

OUT_DIR = os.path.join(os.path.dirname(__file__), "..", "outputs")
os.makedirs(OUT_DIR, exist_ok=True)


def main():
    cell = LiIonCell()

    print("=" * 70)
    print("OCV(SoC) curve check")
    print("=" * 70)
    for s in [0.0, 0.1, 0.5, 0.9, 1.0]:
        print(f"  SoC={s:.1f} -> OCV={ocv_soc(np.array(s)):.3f} V")

    print("\n" + "=" * 70)
    print("Constant-current discharge at several C-rates")
    print("=" * 70)
    c_rates = [0.2, 0.5, 1.0]
    discharge_results = {}
    for c in c_rates:
        current = c * CELL_CAPACITY_AH
        res = cell.simulate_constant_current(current=current, soc0=1.0, t_max=8 * 3600)
        delivered_ah = (1 - res["soc"][-1]) * cell.Q / 3600
        discharge_results[c] = res
        print(f"  {c:.1f}C ({current:.2f} A): t_end={res['t'][-1]/60:6.1f} min, "
              f"V_end={res['v_terminal'][-1]:.3f} V, delivered={delivered_ah:.3f} Ah "
              f"({100*delivered_ah/CELL_CAPACITY_AH:.1f}% of rated)")

    print("\n" + "=" * 70)
    print("CC-CV charge (0.5C)")
    print("=" * 70)
    chg = cell.simulate_cc_cv_charge(i_cc=0.5 * CELL_CAPACITY_AH, soc0=0.05)
    print(f"  t_end={chg['t'][-1]/60:.1f} min, SoC_end={chg['soc'][-1]:.3f}, "
          f"V_end={chg['v_terminal'][-1]:.3f} V, I_end={chg['current'][-1]*1000:.1f} mA")

    print("\n" + "=" * 70)
    print("2S1P pack, constant-power bus load (2.0 W, typical CubeSat housekeeping)")
    print("=" * 70)
    pack = BatteryPack(cell, ns=2, np_=1)
    pack_res = pack.simulate_constant_power(power_w=2.0, soc0=0.9, t_max=6 * 3600)
    print(f"  Pack capacity: {pack.capacity_ah:.2f} Ah, V_max={pack.v_max:.2f} V")
    print(f"  t_end={pack_res['t'][-1]/60:.1f} min, SoC_end={pack_res['soc'][-1]:.3f}, "
          f"V_end={pack_res['v_terminal'][-1]:.3f} V")

    # --- Plots ---
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))

    # OCV-SoC curve
    soc_range = np.linspace(0, 1, 200)
    axes[0, 0].plot(soc_range * 100, ocv_soc(soc_range), color="darkorange")
    axes[0, 0].set_xlabel("State of Charge [%]")
    axes[0, 0].set_ylabel("OCV [V]")
    axes[0, 0].set_title("Open-circuit voltage vs. SoC (NCR18650B, modeled)")
    axes[0, 0].grid(alpha=0.3)

    # Discharge curves
    colors = plt.cm.plasma(np.linspace(0.1, 0.8, len(c_rates)))
    for c, color in zip(c_rates, colors):
        res = discharge_results[c]
        delivered = (1 - res["soc"]) * cell.Q / 3600
        axes[0, 1].plot(delivered, res["v_terminal"], color=color, label=f"{c}C")
    axes[0, 1].set_xlabel("Delivered capacity [Ah]")
    axes[0, 1].set_ylabel("Terminal voltage [V]")
    axes[0, 1].set_title("Discharge curves at various C-rates")
    axes[0, 1].legend()
    axes[0, 1].grid(alpha=0.3)

    # CC-CV charge
    ax2 = axes[1, 0]
    ax2b = ax2.twinx()
    ax2.plot(chg["t"] / 60, chg["v_terminal"], color="crimson", label="V terminal")
    ax2b.plot(chg["t"] / 60, np.abs(chg["current"]), color="steelblue", label="|I|")
    ax2.set_xlabel("Time [min]")
    ax2.set_ylabel("Voltage [V]", color="crimson")
    ax2b.set_ylabel("Current [A]", color="steelblue")
    ax2.set_title("CC-CV charge profile (0.5C)")
    ax2.grid(alpha=0.3)

    # Pack under constant power
    ax3 = axes[1, 1]
    ax3b = ax3.twinx()
    ax3.plot(pack_res["t"] / 60, pack_res["soc"] * 100, color="seagreen", label="SoC")
    ax3b.plot(pack_res["t"] / 60, pack_res["v_terminal"], color="gray", linestyle="--", label="V pack")
    ax3.set_xlabel("Time [min]")
    ax3.set_ylabel("SoC [%]", color="seagreen")
    ax3b.set_ylabel("Pack voltage [V]", color="gray")
    ax3.set_title("2S1P pack @ 2.0 W constant-power discharge")
    ax3.grid(alpha=0.3)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, "battery_validation.png")
    plt.savefig(out_path, dpi=160)
    print(f"\nPlot saved to: {out_path}")


if __name__ == "__main__":
    main()
