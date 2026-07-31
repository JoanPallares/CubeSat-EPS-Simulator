"""
power_bus.py

Power Distribution Unit (PDU) / power bus model for Session 4.

Architecture modeled (see README diagram): the solar array (through the
Session 3 MPPT) delivers available power P_solar(t) to the bus. The PDU
regulates this power (with a converter efficiency loss) to feed the
subsystem loads (OBC, COMMS, ADCS) and/or charge the battery. When solar
power is insufficient, the battery supplies the deficit through the PDU
(again with an efficiency loss). If the battery is also near its discharge
cut-off and generation still cannot meet demand, the PDU sheds load by
priority (lowest-priority / non-essential loads switched off first) -
this is standard CubeSat EPS behavior to protect the battery.

SCOPE NOTE: The converter itself (buck/boost topology, switching
dynamics) is not modeled - only its steady-state efficiency. Battery
electrical behavior reuses the LiIonCell / BatteryPack equivalent circuit
from battery.py (session 2). Solar input in the validation script uses a
placeholder synthetic profile; the real LEO eclipse/sunlit irradiance
profile is Session 5's job.

Load power figures used by default are *representative, illustrative
values* for a 3U CubeSat (not tied to one specific commercial board) -
replace with mission-specific numbers once you have real subsystem specs.
Typical published ranges: OBC ~0.3-1 W, ADCS ~0.4-3 W (higher during
detumble/slew), COMMS ~0.3 W idle / 1.5-5 W transmit burst.
"""

from dataclasses import dataclass, field
from typing import Callable, List
import numpy as np
from scipy.optimize import brentq


@dataclass
class Load:
    """A subsystem electrical load with a time-dependent power draw."""
    name: str
    power_fn: Callable[[float], float]   # power_fn(t) -> watts
    priority: int   # 1 = highest priority (never shed), higher = shed first
    enabled: bool = True

    def power(self, t: float) -> float:
        return self.power_fn(t) if self.enabled else 0.0


def constant_load(power_w: float) -> Callable[[float], float]:
    return lambda t: power_w


def duty_cycle_load(power_on_w: float, period_s: float, on_fraction: float,
                     phase_s: float = 0.0, power_off_w: float = 0.0) -> Callable[[float], float]:
    """Square-wave duty-cycled load, e.g. a COMMS transmit burst every
    `period_s` seconds, active for `on_fraction` of each period."""
    def fn(t):
        phase = ((t + phase_s) % period_s) / period_s
        return power_on_w if phase < on_fraction else power_off_w
    return fn


@dataclass
class PowerBusResult:
    t: np.ndarray
    p_solar: np.ndarray
    p_load_total: np.ndarray
    p_battery: np.ndarray     # >0 battery discharging (supplying bus), <0 charging
    soc: np.ndarray
    v1: np.ndarray            # RC-branch polarization voltage history [V]
    v_bus: np.ndarray
    load_power: dict          # name -> array of delivered power
    shed_events: list         # list of (t, load_name) when a load was shed
    restore_events: list      # list of (t, load_name) when a load was restored


class PowerDistributionUnit:
    """
    Central power balance controller: solar generation, battery, and
    prioritized loads.
    """

    def __init__(self, battery_pack, loads: List[Load],
                 converter_eff_chg: float = 0.92, converter_eff_dis: float = 0.92,
                 v_cutoff_margin: float = 0.05):
        self.pack = battery_pack
        self.loads = loads
        self.eta_chg = converter_eff_chg
        self.eta_dis = converter_eff_dis
        # stop discharging a little above the hard cell cutoff, to protect
        # the battery and leave headroom (typical BMS undervoltage lockout
        # margin)
        self.v_cutoff = self.pack.ns * (2.5 + v_cutoff_margin)

    def _battery_current_for_power(self, soc, v1, p_bus, sign):
        """
        Solve for the pack current that delivers/absorbs p_bus watts at the
        battery terminals (after converter efficiency has already been
        applied by the caller), sign convention: current>0 discharge.
        """
        def f(I):
            return self.pack.pack_voltage(soc, v1, I) * I - p_bus
        try:
            return brentq(f, -20.0, 20.0, xtol=1e-9)
        except ValueError:
            return 0.0

    def simulate(self, p_solar_fn: Callable[[float], float], t_max: float,
                 dt: float = 5.0, soc0: float = 0.9, v1_0: float = 0.0):
        n = int(t_max / dt)
        t_arr = np.arange(n) * dt

        soc, v1 = soc0, v1_0
        soc_hist = np.zeros(n)
        v1_hist = np.zeros(n)
        vbus_hist = np.zeros(n)
        psolar_hist = np.zeros(n)
        pload_hist = np.zeros(n)
        pbatt_hist = np.zeros(n)
        load_power_hist = {ld.name: np.zeros(n) for ld in self.loads}
        shed_events, restore_events = [], []
        currently_shed = set()

        # Loads sorted by priority: 1 = essential (shed last), higher = shed first
        loads_by_priority = sorted(self.loads, key=lambda ld: ld.priority)

        for k in range(n):
            t = t_arr[k]
            p_solar = max(p_solar_fn(t), 0.0)

            # Re-enable any previously shed load whose priority we can now
            # afford, re-evaluated each step (simple hysteresis-free policy)
            for ld in self.loads:
                ld.enabled = True

            def total_load(t):
                return sum(ld.power(t) for ld in self.loads)

            p_load = total_load(t)
            p_net_bus = p_solar - p_load  # >0 surplus (available to charge)

            v_bus_est = self.pack.pack_voltage(soc, v1, 0.0)

            if p_net_bus >= 0:
                # Surplus: charge battery, subject to converter efficiency.
                # Power INTO the battery is p_batt_in (positive); with our
                # discharge-positive current convention that means
                # V(I)*I = -p_batt_in (I negative).
                p_batt_in = p_net_bus * self.eta_chg
                I_batt = self._battery_current_for_power(soc, v1, -p_batt_in, sign=-1)
                I_batt = min(I_batt, 0.0)  # never allow it to flip to discharge here

                # CV-style cap: don't let terminal voltage exceed the pack's
                # max charge voltage (mimics the CC-CV taper from battery.py)
                v_candidate = self.pack.pack_voltage(soc, v1, I_batt)
                if v_candidate > self.pack.v_max:
                    def f_cv(I):
                        return self.pack.pack_voltage(soc, v1, I) - self.pack.v_max
                    try:
                        I_batt = brentq(f_cv, -20.0, 0.0, xtol=1e-9)
                    except ValueError:
                        I_batt = 0.0

                shed_now = []
            else:
                # Deficit: battery must supply it, through converter losses
                p_batt_out_needed = -p_net_bus / self.eta_dis
                v_check = self.pack.pack_voltage(soc, v1, p_batt_out_needed / max(v_bus_est, 1e-3))
                shed_now = []

                if v_check <= self.v_cutoff or soc <= 0.02:
                    # Shed loads by priority (highest number = shed first)
                    # until either demand is met or only priority-1 loads remain.
                    for ld in reversed(loads_by_priority):
                        if ld.priority == 1:
                            continue
                        ld.enabled = False
                        shed_now.append(ld.name)
                        p_load = total_load(t)
                        p_net_bus = p_solar - p_load
                        p_batt_out_needed = max(-p_net_bus / self.eta_dis, 0.0)
                        v_check = self.pack.pack_voltage(soc, v1, p_batt_out_needed / max(v_bus_est, 1e-3))
                        if v_check > self.v_cutoff and soc > 0.02:
                            break

                I_batt = self._battery_current_for_power(soc, v1, p_batt_out_needed, sign=1)
                I_batt = max(I_batt, 0.0)

            for name in shed_now:
                if name not in currently_shed:
                    shed_events.append((t, name))
            for ld in self.loads:
                if ld.enabled and ld.name in currently_shed:
                    restore_events.append((t, ld.name))
            currently_shed = {ld.name for ld in self.loads if not ld.enabled}

            # Advance battery state
            dsoc_dt, dv1_dt = self.pack.cell.state_derivative(soc, v1, I_batt / self.pack.np)
            soc = float(np.clip(soc + dsoc_dt * dt, 0.0, 1.0))
            v1 = v1 + dv1_dt * dt

            soc_hist[k] = soc
            v1_hist[k] = v1
            vbus_hist[k] = self.pack.pack_voltage(soc, v1, I_batt)
            psolar_hist[k] = p_solar
            pload_hist[k] = total_load(t)
            pbatt_hist[k] = I_batt * vbus_hist[k]
            for ld in self.loads:
                load_power_hist[ld.name][k] = ld.power(t)

        return PowerBusResult(t=t_arr, p_solar=psolar_hist, p_load_total=pload_hist,
                               p_battery=pbatt_hist, soc=soc_hist, v1=v1_hist,
                               v_bus=vbus_hist, load_power=load_power_hist,
                               shed_events=shed_events, restore_events=restore_events)
