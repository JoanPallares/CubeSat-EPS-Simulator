"""
validate_long_term_mission.py

Session 6 deliverable: "can solar panels realistically support 2-3 years
in space?" - a small 5-panel spinning spacecraft, its battery and solar
array aging over time (Session 6's aging.py, calibrated to real published
degradation rates), and an explicit comparison between an *unserviced*
platform (a CubeSat: battery ages until end-of-life, no repair possible)
and a *serviced* platform (a small station-like craft: battery is
periodically replaced/refurbished, as real crewed/serviceable platforms
do - only the battery is serviceable here, the solar array is not).

Two end-of-life (EOL) criteria are tracked together, whichever triggers
first:
  1. Functional failure: the battery can no longer get through a full
     eclipse (SoC would hit ~0 before sunlight returns).
  2. Capacity threshold: battery SoH (state of health) falls below the
     standard industry criterion of 80% of Beginning-of-Life capacity.

COMPUTATIONAL APPROACH: simulating every second for 2-3 years would mean
~10,000+ full orbits - unnecessary and slow, since aging changes on a
timescale of weeks/months, not seconds. Instead, this script uses a
two-timescale approach: one full-fidelity representative orbit is
simulated per week (using the *current*, degraded battery/array
parameters), and its resulting depth-of-discharge (DoD) and functional
outcome are scaled by the number of orbits that actually occurred that
week to update the slow-changing aging state. The battery's operational
SoC/V1 state is carried forward continuously week to week (only the
*parameters* - capacity, resistance, array power - change weekly), so the
day-to-day charge/discharge behavior stays continuous and realistic.
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import matplotlib.pyplot as plt

from solar_cell import SolarCell, fit_datasheet_params, REF_T
from battery import LiIonCell, BatteryPack, CELL_R0
from power_bus import Load, constant_load, duty_cycle_load, PowerDistributionUnit
from orbit import define_orbit, SOLAR_CONSTANT
from spacecraft import SmallShip, face_illumination, FACE_NAMES
from aging import (BatteryHealthState, SolarArrayHealthState,
                    EOL_CAPACITY_THRESHOLD, solar_degradation_rate_per_year)

OUT_DIR = os.path.join(os.path.dirname(__file__), "..", "outputs")
os.makedirs(OUT_DIR, exist_ok=True)

# --- Mission / spacecraft parameters ---
ALTITUDE_KM = 500.0
BETA_DEG = 30.0
SPIN_PERIOD_S = 600.0
SPIN_TILT_DEG = 45.0
PANEL_NS, PANEL_NP = 4, 1
MPPT_EFFICIENCY = 0.99
N_YEARS = 3
SAMPLE_INTERVAL_DAYS = 7.0
MAINTENANCE_SOH_TRIGGER = 0.90   # service the battery once SoH drops to this
FUNCTIONAL_FAILURE_SOC = 0.02    # matches the PDU's own emergency-shed threshold


def make_loads():
    return [
        Load("OBC", constant_load(0.6), priority=1),
        Load("ADCS", constant_load(1.0), priority=2),
        Load("COMMS", duty_cycle_load(power_on_w=3.0, period_s=300, on_fraction=0.1,
                                       power_off_w=0.3), priority=3),
    ]


def run_representative_orbit(ship, orbit, battery_capacity_ah, battery_r0,
                              solar_power_factor, soc0, v1_0, dt=10.0):
    """One full-fidelity orbit simulation at the *current* (possibly
    degraded) battery and array parameters. Returns (dod, soc_min,
    soc_end, v1_end)."""
    cell_batt = LiIonCell(capacity_ah=battery_capacity_ah, r0=battery_r0)
    pack = BatteryPack(cell_batt, ns=2, np_=1)
    pdu = PowerDistributionUnit(pack, make_loads(), converter_eff_chg=0.92, converter_eff_dis=0.92)

    T = orbit.period_s
    eclipse_frac = orbit.eclipse_frac

    def p_solar_fn(t):
        phase = (t % T) / T
        G = SOLAR_CONSTANT if phase < (1 - eclipse_frac) else 0.0
        return ship.total_power(t, G, REF_T, degradation_factor=solar_power_factor)

    result = pdu.simulate(p_solar_fn, t_max=T, dt=dt, soc0=soc0, v1_0=v1_0)
    dod = float(result.soc.max() - result.soc.min())
    soc_min = float(result.soc.min())
    return dod, soc_min, float(result.soc[-1]), float(result.v1[-1]), result


def run_long_term_mission(ship, orbit, bol_capacity_ah, serviced: bool,
                           n_years=N_YEARS, sample_interval_days=SAMPLE_INTERVAL_DAYS):
    total_days = n_years * 365.25
    n_samples = int(total_days / sample_interval_days)
    orbits_per_interval = sample_interval_days * 86400.0 / orbit.period_s

    battery_health = BatteryHealthState()
    solar_health = SolarArrayHealthState(altitude_km=ALTITUDE_KM)
    soc_op, v1_op = 0.9, 0.0
    dod, functional_ok = 0.0, True

    days_hist = np.zeros(n_samples)
    soh_hist = np.zeros(n_samples)
    solar_factor_hist = np.zeros(n_samples)
    dod_hist = np.zeros(n_samples)
    functional_ok_hist = np.zeros(n_samples, dtype=bool)
    maintenance_events = []
    eol_day = None
    eol_reason = None
    mission_active = True

    for i in range(n_samples):
        day = i * sample_interval_days

        if mission_active:
            r0_current = CELL_R0 * battery_health.resistance_scale_factor()
            cap_current = bol_capacity_ah * battery_health.soh
            solar_factor = solar_health.power_factor()

            dod, soc_min, soc_op, v1_op, _ = run_representative_orbit(
                ship, orbit, cap_current, r0_current, solar_factor, soc_op, v1_op)

            functional_ok = soc_min > FUNCTIONAL_FAILURE_SOC
            battery_health.update(dod_fraction=dod, n_cycles=orbits_per_interval,
                                   days_elapsed=sample_interval_days)
            solar_health.advance(sample_interval_days)

            if eol_day is None:
                if battery_health.soh <= EOL_CAPACITY_THRESHOLD:
                    eol_day, eol_reason = day, "capacity threshold (SoH <= 80%)"
                    if not serviced:
                        mission_active = False
                elif not functional_ok:
                    eol_day, eol_reason = day, "functional failure (battery can't clear eclipse)"
                    if not serviced:
                        mission_active = False

            if serviced and battery_health.soh <= MAINTENANCE_SOH_TRIGGER:
                battery_health.replace_battery()
                maintenance_events.append(day)
                # a successful maintenance event clears a capacity-threshold
                # EOL flag (the mission continues); a functional-failure EOL
                # (if driven by array degradation, not battery) is NOT cleared
                if eol_reason == "capacity threshold (SoH <= 80%)":
                    eol_day, eol_reason = None, None
                mission_active = True

        days_hist[i] = day
        soh_hist[i] = battery_health.soh
        solar_factor_hist[i] = solar_health.power_factor()
        dod_hist[i] = dod
        functional_ok_hist[i] = functional_ok

    return {"days": days_hist, "soh": soh_hist, "solar_factor": solar_factor_hist,
            "dod": dod_hist, "maintenance_events": maintenance_events,
            "eol_day": eol_day, "eol_reason": eol_reason,
            "n_maintenance": battery_health.n_maintenance_events}


def main():
    orbit = define_orbit(ALTITUDE_KM, BETA_DEG)
    params, _ = fit_datasheet_params()
    cell = SolarCell(params)
    ship = SmallShip(cell=cell, panel_ns=PANEL_NS, panel_np=PANEL_NP,
                      spin_period_s=SPIN_PERIOD_S, spin_tilt_deg=SPIN_TILT_DEG)

    print("=" * 70)
    print("Part 1: single representative orbit - 5-panel illumination breakdown")
    print("=" * 70)
    t_arr = np.arange(0, orbit.period_s, 10.0)
    eclipse_frac = orbit.eclipse_frac
    panel_power_hist = {face: [] for face in FACE_NAMES}
    total_hist = []
    for t in t_arr:
        phase = (t % orbit.period_s) / orbit.period_s
        G = SOLAR_CONSTANT if phase < (1 - eclipse_frac) else 0.0
        powers = ship.panel_powers(t, G, REF_T)
        for face in FACE_NAMES:
            panel_power_hist[face].append(powers[face])
        total_hist.append(sum(powers.values()))
    print(f"Orbit period: {orbit.period_s/60:.1f} min, eclipse fraction: {eclipse_frac*100:.1f}%")
    print(f"Peak total array power (5 panels): {max(total_hist):.2f} W, "
          f"orbit-average: {np.mean(total_hist):.2f} W")

    fig1, ax1 = plt.subplots(figsize=(11, 5))
    for face in FACE_NAMES:
        ax1.plot(t_arr / 60, panel_power_hist[face], label=f"Panel {face}", alpha=0.8)
    ax1.plot(t_arr / 60, total_hist, color="black", linewidth=2, label="Total (5 panels)")
    ax1.set_xlabel("Time [min]")
    ax1.set_ylabel("Power [W]")
    ax1.set_title(f"5-panel spinning ship: per-face power over one orbit "
                   f"(spin period {SPIN_PERIOD_S/60:.0f} min, tilt {SPIN_TILT_DEG:.0f}°)")
    ax1.legend(fontsize=8, ncol=3)
    ax1.grid(alpha=0.3)
    plt.tight_layout()
    ship_plot_path = os.path.join(OUT_DIR, "ship_panel_illumination.png")
    plt.savefig(ship_plot_path, dpi=160)
    print(f"Plot saved to: {ship_plot_path}")

    print("\n" + "=" * 70)
    print(f"Part 2: nominal battery (3.2 Ah, well-margined), unserviced, {N_YEARS} years")
    print("=" * 70)
    nominal = run_long_term_mission(ship, orbit, bol_capacity_ah=3.2, serviced=False)
    print(f"Final SoH: {nominal['soh'][-1]*100:.1f}%, final solar factor: "
          f"{nominal['solar_factor'][-1]*100:.1f}%, representative DoD/orbit: "
          f"{np.mean(nominal['dod'])*100:.1f}%")
    print(f"EOL reached: {nominal['eol_day'] is not None} "
          f"({nominal['eol_reason'] if nominal['eol_day'] else 'survived full duration'})")

    print("\n" + "=" * 70)
    print(f"Part 3: undersized battery (1.0 Ah, stressed/higher DoD), "
          f"unserviced vs. serviced, {N_YEARS} years")
    print("=" * 70)
    stressed_unserviced = run_long_term_mission(ship, orbit, bol_capacity_ah=1.0, serviced=False)
    stressed_serviced = run_long_term_mission(ship, orbit, bol_capacity_ah=1.0, serviced=True)

    print(f"Representative DoD/orbit (stressed config): "
          f"{np.mean(stressed_unserviced['dod'])*100:.1f}%")
    print(f"[Unserviced] EOL: {stressed_unserviced['eol_day']} days "
          f"({stressed_unserviced['eol_reason']})" if stressed_unserviced['eol_day']
          else "[Unserviced] survived full duration")
    print(f"[Serviced]   maintenance events: {stressed_serviced['n_maintenance']} "
          f"at days {[int(d) for d in stressed_serviced['maintenance_events']]}")
    print(f"[Serviced]   final SoH: {stressed_serviced['soh'][-1]*100:.1f}%, "
          f"EOL: {stressed_serviced['eol_day']}")

    # --- Plots ---
    fig2, axes = plt.subplots(2, 1, figsize=(12, 9), sharex=True)

    axes[0].plot(nominal["days"] / 365.25, nominal["soh"] * 100, color="seagreen",
                 label="Nominal battery (3.2 Ah) - unserviced")
    axes[0].axhline(EOL_CAPACITY_THRESHOLD * 100, color="red", linestyle="--",
                     linewidth=0.8, label="EOL capacity threshold (80%)")
    axes[0].set_ylabel("Battery SoH [%]")
    axes[0].set_title("Nominal, well-margined battery: survives the mission comfortably")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    axes[1].plot(stressed_unserviced["days"] / 365.25, stressed_unserviced["soh"] * 100,
                 color="crimson", label="Undersized battery (1.0 Ah) - unserviced (CubeSat-like)")
    axes[1].plot(stressed_serviced["days"] / 365.25, stressed_serviced["soh"] * 100,
                 color="steelblue", label="Same battery - serviced (station-like)")
    for d in stressed_serviced["maintenance_events"]:
        axes[1].axvline(d / 365.25, color="steelblue", linestyle=":", alpha=0.6)
    if stressed_unserviced["eol_day"]:
        axes[1].axvline(stressed_unserviced["eol_day"] / 365.25, color="crimson",
                         linestyle="-.", alpha=0.7, label="Unserviced EOL")
    axes[1].axhline(EOL_CAPACITY_THRESHOLD * 100, color="red", linestyle="--", linewidth=0.8)
    axes[1].set_xlabel("Mission time [years]")
    axes[1].set_ylabel("Battery SoH [%]")
    axes[1].set_title("Undersized battery: unserviced (CubeSat) fails vs. serviced "
                       "(station-like, periodic replacement) survives")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)

    plt.tight_layout()
    aging_plot_path = os.path.join(OUT_DIR, "mission_lifetime_aging.png")
    plt.savefig(aging_plot_path, dpi=160)
    print(f"\nPlot saved to: {aging_plot_path}")


if __name__ == "__main__":
    main()
