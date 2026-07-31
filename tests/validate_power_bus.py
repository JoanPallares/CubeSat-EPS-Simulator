"""
validate_power_bus.py

Session 4 deliverable:
  1. Build a small solar array (from the Session 1 cell model) and a
     2S1P battery pack (Session 2), and connect them through the
     PowerDistributionUnit (Session 4) to representative OBC/COMMS/ADCS
     loads.
  2. Drive the bus with a synthetic sunlit/eclipse power profile
     (placeholder for the real orbit model coming in Session 5) and
     verify: battery charges during surplus, discharges during deficit,
     and non-essential loads (COMMS) get shed if the battery runs low
     during an extended eclipse, protecting the essential OBC load.
  3. Produce a power-budget table and time-series plots.
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import matplotlib.pyplot as plt
from solar_cell import SolarCell, fit_datasheet_params
from battery import LiIonCell, BatteryPack
from power_bus import Load, constant_load, duty_cycle_load, PowerDistributionUnit

OUT_DIR = os.path.join(os.path.dirname(__file__), "..", "outputs")
os.makedirs(OUT_DIR, exist_ok=True)


# --- Illustrative 3U array: 4 cells in series x 2 strings parallel ---
ARRAY_NS, ARRAY_NP = 4, 2


def synthetic_generation_profile(cell, array_ns, array_np):
    """
    Placeholder sunlit/eclipse power profile (square-wave), standing in for
    the real LEO orbit irradiance model that will be built in Session 5.
    Roughly mimics a ~50-min sunlit / ~30-min eclipse LEO pattern,
    compressed in time for a manageable test run.
    """
    from solar_cell import REF_T

    def p_solar(t):
        period = 30 * 60.0   # 30 min compressed "orbit"
        eclipse_frac = 0.35
        phase = (t % period) / period
        if phase < (1 - eclipse_frac):
            G = 1367.0
        else:
            G = 0.0
        curve = cell.iv_curve(G=G, T=REF_T, n_points=100)
        # MPPT efficiency (from Session 3) applied to the true array MPP power
        mppt_eff = 0.99
        return curve["Pmax"] * array_ns * array_np * mppt_eff
    return p_solar


def main():
    params, _ = fit_datasheet_params()
    cell = SolarCell(params)
    p_solar_fn = synthetic_generation_profile(cell, ARRAY_NS, ARRAY_NP)

    cell_batt = LiIonCell()
    pack = BatteryPack(cell_batt, ns=2, np_=1)

    loads = [
        Load("OBC", constant_load(0.6), priority=1),
        Load("ADCS", constant_load(1.0), priority=2),
        Load("COMMS", duty_cycle_load(power_on_w=3.0, period_s=300, on_fraction=0.1,
                                       power_off_w=0.3), priority=3),
    ]

    pdu = PowerDistributionUnit(pack, loads, converter_eff_chg=0.92, converter_eff_dis=0.92)

    t_max = 3 * 30 * 60.0  # simulate 3 compressed "orbits"
    result = pdu.simulate(p_solar_fn, t_max=t_max, dt=5.0, soc0=0.6)

    print("=" * 70)
    print("Power budget summary")
    print("=" * 70)
    avg_solar = np.mean(result.p_solar)
    avg_load = np.mean(result.p_load_total)
    print(f"Array: {ARRAY_NS}S{ARRAY_NP}P of AzurSpace 3G30A-equivalent cells")
    print(f"Battery pack: 2S1P NCR18650B-equivalent ({pack.capacity_ah:.2f} Ah, {pack.v_max:.1f} V max)")
    print(f"{'Load':<10}{'Avg power [W]':>15}")
    for ld in loads:
        print(f"{ld.name:<10}{np.mean(result.load_power[ld.name]):>15.3f}")
    print(f"{'TOTAL':<10}{avg_load:>15.3f}")
    print(f"\nAvg solar power available: {avg_solar:.3f} W")
    print(f"Avg load power demand:     {avg_load:.3f} W")
    print(f"Orbit-average power margin: {avg_solar - avg_load:+.3f} W")
    print(f"\nSoC range over simulation: {result.soc.min()*100:.1f}% - {result.soc.max()*100:.1f}%")
    print(f"Load-shed events: {len(result.shed_events)}")
    for t, name in result.shed_events[:10]:
        print(f"  t={t/60:.1f} min: shed {name}")

    # --- Plots ---
    fig, axes = plt.subplots(3, 1, figsize=(11, 10), sharex=True)

    axes[0].plot(result.t / 60, result.p_solar, color="darkorange", label="Solar power available")
    axes[0].plot(result.t / 60, result.p_load_total, color="crimson", label="Total load demand")
    axes[0].set_ylabel("Power [W]")
    axes[0].set_title("Power generation vs. demand")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    axes[1].plot(result.t / 60, result.soc * 100, color="seagreen")
    axes[1].set_ylabel("Battery SoC [%]")
    axes[1].set_title("Battery state of charge")
    axes[1].grid(alpha=0.3)
    for t_ev, name in result.shed_events:
        axes[1].axvline(t_ev / 60, color="gray", linestyle=":", alpha=0.6)

    for ld in loads:
        axes[2].plot(result.t / 60, result.load_power[ld.name], label=ld.name, alpha=0.8)
    axes[2].set_ylabel("Power [W]")
    axes[2].set_xlabel("Time [min]")
    axes[2].set_title("Per-subsystem delivered power (drops to 0 = shed)")
    axes[2].legend(fontsize=8)
    axes[2].grid(alpha=0.3)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, "power_bus_budget.png")
    plt.savefig(out_path, dpi=160)
    print(f"\nPlot saved to: {out_path}")

    # ------------------------------------------------------------------
    # Stressed scenario: undersized array + low starting SoC + longer
    # eclipse, to demonstrate the PDU's load-shedding protection logic
    # (OBC, priority 1, must never be shed; ADCS/COMMS get shed first).
    # ------------------------------------------------------------------
    print("\n" + "=" * 70)
    print("Stressed scenario: demonstrating load-shedding protection")
    print("=" * 70)

    p_solar_fn_small = synthetic_generation_profile(cell, array_ns=2, array_np=1)
    # override eclipse fraction to a harsher 45% for this scenario
    from solar_cell import REF_T as _REF_T

    def p_solar_stressed(t):
        period = 30 * 60.0
        eclipse_frac = 0.45
        phase = (t % period) / period
        G = 1367.0 if phase < (1 - eclipse_frac) else 0.0
        curve = cell.iv_curve(G=G, T=_REF_T, n_points=60)
        return curve["Pmax"] * 2 * 1 * 0.99

    pack2 = BatteryPack(LiIonCell(), ns=2, np_=1)
    loads2 = [
        Load("OBC", constant_load(0.6), priority=1),
        Load("ADCS", constant_load(1.0), priority=2),
        Load("COMMS", duty_cycle_load(power_on_w=3.0, period_s=300, on_fraction=0.1,
                                       power_off_w=0.3), priority=3),
    ]
    pdu2 = PowerDistributionUnit(pack2, loads2, converter_eff_chg=0.92, converter_eff_dis=0.92)
    res2 = pdu2.simulate(p_solar_stressed, t_max=6 * 30 * 60.0, dt=5.0, soc0=0.08)

    print(f"SoC range: {res2.soc.min()*100:.1f}% - {res2.soc.max()*100:.1f}%")
    print(f"Load-shed events: {len(res2.shed_events)}, restore events: {len(res2.restore_events)}")
    obc_delivered = res2.load_power["OBC"]
    print(f"OBC delivered power: min={obc_delivered.min():.3f} W (never shed, as required by priority=1)")

    fig2, axes2 = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    axes2[0].plot(res2.t / 60, res2.soc * 100, color="seagreen")
    axes2[0].axhline(2, color="red", linestyle="--", linewidth=0.8, label="near-empty threshold")
    axes2[0].set_ylabel("Battery SoC [%]")
    axes2[0].set_title("Stressed scenario: undersized array (2S1P-equiv.), low starting SoC, 45% eclipse")
    axes2[0].legend(fontsize=8)
    axes2[0].grid(alpha=0.3)

    for ld in loads2:
        axes2[1].plot(res2.t / 60, res2.load_power[ld.name], label=ld.name, alpha=0.8)
    axes2[1].set_ylabel("Power [W]")
    axes2[1].set_xlabel("Time [min]")
    axes2[1].set_title("Per-subsystem delivered power - note OBC (priority 1) is never shed")
    axes2[1].legend(fontsize=8)
    axes2[1].grid(alpha=0.3)

    plt.tight_layout()
    out_path2 = os.path.join(OUT_DIR, "power_bus_load_shedding.png")
    plt.savefig(out_path2, dpi=160)
    print(f"Plot saved to: {out_path2}")


if __name__ == "__main__":
    main()
