"""
validate_orbit_mission.py

Session 5 deliverable - the original project goal:
  1. Define a real LEO orbit (altitude + beta angle) and compute its
     period and eclipse fraction (orbit.py).
  2. Drive the solar array (solar_cell.py) with the resulting irradiance
     profile, apply the MPPT tracking efficiency (mppt.py, session 3
     result folded in as a constant efficiency factor here), and feed the
     available power into the PDU (power_bus.py) together with the
     battery (battery.py) and OBC/ADCS/COMMS loads.
  3. Simulate several consecutive orbits and produce:
       - Irradiance / generated power vs. time across orbits
       - Battery SoC vs. time across orbits
       - A power budget table (generation, consumption, margin, per orbit)
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import matplotlib.pyplot as plt

from solar_cell import SolarCell, fit_datasheet_params, REF_T
from battery import LiIonCell, BatteryPack
from power_bus import Load, constant_load, duty_cycle_load, PowerDistributionUnit
from orbit import define_orbit, irradiance_profile, SOLAR_CONSTANT

OUT_DIR = os.path.join(os.path.dirname(__file__), "..", "outputs")
os.makedirs(OUT_DIR, exist_ok=True)

# --- Mission parameters ---
ALTITUDE_KM = 500.0     # typical CubeSat LEO altitude
BETA_DEG = 30.0          # beta angle (Sun-orbit plane angle); 0 = worst case eclipse
ARRAY_NS, ARRAY_NP = 4, 2   # illustrative 3U-face array sizing (Session 4)
MPPT_EFFICIENCY = 0.99      # from Session 3 tracking-efficiency result
N_ORBITS = 5


def main():
    orbit = define_orbit(ALTITUDE_KM, BETA_DEG)
    print("=" * 70)
    print("Orbit definition")
    print("=" * 70)
    print(f"Altitude: {ALTITUDE_KM:.0f} km, beta angle: {BETA_DEG:.1f} deg")
    print(f"Orbital period: {orbit.period_s/60:.2f} min")
    print(f"Eclipse fraction: {orbit.eclipse_frac*100:.1f}% "
          f"({orbit.eclipse_duration_s/60:.2f} min eclipse, "
          f"{orbit.sunlit_duration_s/60:.2f} min sunlit)")

    dt = 10.0  # simulation time step [s]
    t, G, sun_flag = irradiance_profile(orbit, n_orbits=N_ORBITS, dt=dt)

    # --- Solar array model ---
    params, _ = fit_datasheet_params()
    cell = SolarCell(params)

    def array_power(G_val):
        if G_val <= 0:
            return 0.0
        curve = cell.iv_curve(G=G_val, T=REF_T, n_points=60)
        return curve["Pmax"] * ARRAY_NS * ARRAY_NP * MPPT_EFFICIENCY

    p_solar_lookup = np.array([array_power(g) for g in G])

    def p_solar_fn(tt):
        idx = min(int(tt / dt), len(p_solar_lookup) - 1)
        return p_solar_lookup[idx]

    # --- Battery + loads (as in Session 4) ---
    pack = BatteryPack(LiIonCell(), ns=2, np_=1)
    loads = [
        Load("OBC", constant_load(0.6), priority=1),
        Load("ADCS", constant_load(1.0), priority=2),
        Load("COMMS", duty_cycle_load(power_on_w=3.0, period_s=300, on_fraction=0.1,
                                       power_off_w=0.3), priority=3),
    ]
    pdu = PowerDistributionUnit(pack, loads, converter_eff_chg=0.92, converter_eff_dis=0.92)

    result = pdu.simulate(p_solar_fn, t_max=N_ORBITS * orbit.period_s, dt=dt, soc0=0.8)

    # --- Power budget table (per orbit) ---
    print("\n" + "=" * 70)
    print("Power budget (per-orbit averages)")
    print("=" * 70)
    print(f"{'Orbit':<8}{'Gen [W]':>10}{'Load [W]':>10}{'Margin [W]':>12}"
          f"{'SoC start':>11}{'SoC end':>10}")
    orbit_steps = int(orbit.period_s / dt)
    for i in range(N_ORBITS):
        lo, hi = i * orbit_steps, min((i + 1) * orbit_steps, len(result.t))
        gen = result.p_solar[lo:hi].mean()
        load = result.p_load_total[lo:hi].mean()
        soc_start = result.soc[lo] * 100
        soc_end = result.soc[hi - 1] * 100
        print(f"{i+1:<8}{gen:>10.3f}{load:>10.3f}{gen-load:>12.3f}"
              f"{soc_start:>10.1f}%{soc_end:>9.1f}%")

    avg_gen = result.p_solar.mean()
    avg_load = result.p_load_total.mean()
    print(f"\nMission-average generation: {avg_gen:.3f} W")
    print(f"Mission-average load:       {avg_load:.3f} W")
    print(f"Mission-average margin:     {avg_gen-avg_load:+.3f} W")
    print(f"Battery SoC range over {N_ORBITS} orbits: "
          f"{result.soc.min()*100:.1f}% - {result.soc.max()*100:.1f}%")
    print(f"Load-shed events: {len(result.shed_events)}")

    # --- Plots ---
    fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)

    axes[0].plot(t / 60, G, color="gold")
    axes[0].set_ylabel("Irradiance [W/m^2]")
    axes[0].set_title(f"LEO irradiance profile - {ALTITUDE_KM:.0f} km, beta={BETA_DEG:.0f} deg "
                       f"({orbit.eclipse_frac*100:.0f}% eclipse, T={orbit.period_s/60:.1f} min)")
    axes[0].grid(alpha=0.3)

    axes[1].plot(result.t / 60, result.p_solar, color="darkorange", label="Solar power generated")
    axes[1].plot(result.t / 60, result.p_load_total, color="crimson", label="Load demand", alpha=0.8)
    axes[1].set_ylabel("Power [W]")
    axes[1].set_title("Generated vs. consumed power")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)

    axes[2].plot(result.t / 60, result.soc * 100, color="seagreen")
    axes[2].set_ylabel("Battery SoC [%]")
    axes[2].set_xlabel("Time [min]")
    axes[2].set_title(f"Battery state of charge over {N_ORBITS} orbits")
    axes[2].grid(alpha=0.3)
    for i in range(1, N_ORBITS):
        axes[2].axvline(i * orbit.period_s / 60, color="gray", linestyle=":", linewidth=0.7)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, "mission_power_budget.png")
    plt.savefig(out_path, dpi=160)
    print(f"\nPlot saved to: {out_path}")


if __name__ == "__main__":
    main()
