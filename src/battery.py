"""
battery.py

Equivalent-circuit model of a Li-ion cell (and series/parallel pack) for
CubeSat EPS simulation: 1st-order Thevenin circuit (R0 + R1||C1) driven by
a state-of-charge-dependent open-circuit voltage OCV(SoC), with coulomb
counting for SoC integration.

Reference cell: Panasonic NCR18650B (18650 cylindrical Li-ion, NCA/NCM-type
chemistry), a cell family widely used in commercial CubeSat EPS boards.

Reference datasheet values:
    Nominal voltage         : 3.6 V   (3.7 V marketing)
    Rated capacity          : 3200 mAh (min), 3350 mAh (typ)
    Charge                  : CC-CV, 0.5C max, 4.20 V, 65 mA cut-off, 25 C
    Discharge cut-off        : 2.50 V @ 1C, 25 C
    Internal DC resistance   : ~50-65 mOhm (typical measured value; not
                                always published precisely by the
                                manufacturer - treat as a calibratable
                                parameter, see NOTES below)
Source: Panasonic/Sanyo NCR18650B datasheet; internal resistance from
independent cell teardown/measurement sources (order-of-magnitude figure,
consistent across several independent measurements of this cell).

NOTE on the OCV(SoC) curve: no public point-by-point OCV-SoC lookup table
was available for this cell, so OCV(SoC) is modeled with a smooth
phenomenological curve (tanh-based "S-shape") that is characteristic of
NMC/NCA Li-ion chemistries and is anchored to the datasheet's two known
points: full-charge voltage (4.20 V at SoC=1) and an empirically reasonable
near-empty open-circuit voltage (~3.00 V at SoC=0, well above the 2.50 V
*loaded* cut-off, since OCV always sits above terminal voltage under
discharge). This is flagged clearly so it can be replaced with a lab-
measured OCV-SoC table later without changing the rest of the model.
"""

from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp

# --- Reference cell parameters (Panasonic NCR18650B) ---
CELL_V_MAX = 4.20       # [V] full charge voltage (SoC=1)
CELL_V_MIN_OCV = 3.00    # [V] open-circuit voltage at SoC=0 (phenomenological)
CELL_V_CHARGE = 4.20     # [V] CC-CV charge voltage
CELL_V_DISCHARGE_CUTOFF = 2.50  # [V] terminal voltage cut-off @1C, 25C
CELL_CAPACITY_AH = 3.2    # [Ah] rated capacity (conservative, "min" spec)
CELL_R0 = 0.065           # [Ohm] series (ohmic) resistance, typical value
CELL_R1 = 0.020           # [Ohm] polarization resistance (RC branch)
CELL_C1 = 2500.0          # [F] polarization capacitance (~tens of seconds tau)
CELL_COULOMB_EFF_CHARGE = 0.99   # coulombic efficiency while charging
CELL_ICHG_CUTOFF_A = 0.065       # [A] CV-phase current cut-off (~65 mA, "0.02C")


def ocv_soc(soc: np.ndarray, v_max=CELL_V_MAX, v_min=CELL_V_MIN_OCV,
            steepness=6.0, tilt=0.15) -> np.ndarray:
    """
    Phenomenological open-circuit-voltage vs. state-of-charge curve for a
    Li-ion NMC/NCA-type cell (tanh 'S-shape' + small linear tilt to break
    symmetry, matching the characteristic sharper voltage rise near 100%
    SoC and softer knee near 0% typical of these chemistries).

    soc in [0, 1]. Clipped internally for numerical safety.
    """
    s = np.clip(soc, 0.0, 1.0)
    base = 0.5 * (1.0 + np.tanh(steepness * (s - 0.5)))
    v = v_min + (v_max - v_min) * base + tilt * (s - 0.5) * (v_max - v_min) / (v_max - v_min)
    # renormalize endpoints exactly to v_min, v_max after adding the tilt term
    v0 = v_min + (v_max - v_min) * 0.5 * (1 + np.tanh(steepness * (0 - 0.5))) + tilt * (0 - 0.5)
    v1 = v_min + (v_max - v_min) * 0.5 * (1 + np.tanh(steepness * (1 - 0.5))) + tilt * (1 - 0.5)
    v_raw = v_min + (v_max - v_min) * base + tilt * (s - 0.5)
    v_scaled = v_min + (v_raw - v0) * (v_max - v_min) / (v1 - v0)
    return v_scaled


@dataclass
class CellState:
    soc: float      # state of charge [0-1]
    v1: float        # polarization RC branch voltage [V]


class LiIonCell:
    """Single Li-ion cell, 1st-order Thevenin equivalent circuit."""

    def __init__(self, capacity_ah=CELL_CAPACITY_AH, r0=CELL_R0, r1=CELL_R1,
                 c1=CELL_C1, v_max=CELL_V_MAX, v_min_ocv=CELL_V_MIN_OCV,
                 coulomb_eff_charge=CELL_COULOMB_EFF_CHARGE):
        self.Q = capacity_ah * 3600.0  # [C] (Coulombs) = Ah * 3600
        self.r0 = r0
        self.r1 = r1
        self.c1 = c1
        self.v_max = v_max
        self.v_min_ocv = v_min_ocv
        self.eta_chg = coulomb_eff_charge

    def terminal_voltage(self, soc, v1, current):
        """
        Terminal voltage for a given SoC, RC-branch voltage and current.
        Sign convention: current > 0 = discharge (flows out of the cell),
        current < 0 = charge.
        """
        return ocv_soc(soc, self.v_max, self.v_min_ocv) - current * self.r0 - v1

    def state_derivative(self, soc, v1, current):
        """
        d(soc)/dt and d(v1)/dt for a given operating point.
        Coulomb counting uses charge efficiency only while charging
        (current < 0); discharge efficiency assumed 100% (typical
        simplification at moderate C-rates).
        """
        eff = self.eta_chg if current < 0 else 1.0
        dsoc_dt = -(current * eff) / self.Q
        dv1_dt = -v1 / (self.r1 * self.c1) + current / self.c1
        return dsoc_dt, dv1_dt

    def simulate_constant_current(self, current, soc0=1.0, v1_0=0.0,
                                   t_max=3 * 3600.0, v_cutoff=CELL_V_DISCHARGE_CUTOFF,
                                   max_step=5.0):
        """
        Simulate a constant-current discharge (current>0) or charge
        (current<0) from soc0 until either t_max is reached or the
        terminal voltage crosses v_cutoff (discharge) / v_max (charge).
        Returns dict with time, soc, v1, v_terminal arrays.
        """
        def rhs(t, y):
            soc, v1 = y
            dsoc, dv1 = self.state_derivative(soc, v1, current)
            return [dsoc, dv1]

        def event_cutoff(t, y):
            soc, v1 = y
            vt = self.terminal_voltage(soc, v1, current)
            if current > 0:
                return vt - v_cutoff
            elif current < 0:
                return vt - self.v_max
            return 1.0
        event_cutoff.terminal = True
        event_cutoff.direction = -1 if current > 0 else 1

        # Hard physical bounds on SoC (0 or 1), only triggered once actually
        # reached (not at t=0), to stop the integration before SoC goes
        # out of [0, 1] under sustained current after the voltage cutoff
        # would normally have stopped it.
        def event_soc_empty(t, y):
            return y[0] - 0.0
        event_soc_empty.terminal = True
        event_soc_empty.direction = -1

        def event_soc_full(t, y):
            return y[0] - 1.0
        event_soc_full.terminal = True
        event_soc_full.direction = 1

        events = [event_cutoff]
        if current > 0:
            events.append(event_soc_empty)
        elif current < 0:
            events.append(event_soc_full)

        sol = solve_ivp(rhs, [0, t_max], [soc0, v1_0], max_step=max_step,
                         events=events, dense_output=False)

        soc = sol.y[0]
        v1 = sol.y[1]
        vt = self.terminal_voltage(soc, v1, current)
        return {"t": sol.t, "soc": soc, "v1": v1, "v_terminal": vt,
                "current": current, "stopped_by_cutoff": len(sol.t_events[0]) > 0}

    def simulate_cc_cv_charge(self, i_cc, v_charge=CELL_V_CHARGE,
                               i_cutoff=CELL_ICHG_CUTOFF_A, soc0=0.0, v1_0=0.0,
                               t_max=6 * 3600.0, max_step=5.0):
        """
        Simulate a CC-CV charge: constant current i_cc (as a positive
        magnitude) until terminal voltage reaches v_charge, then constant
        voltage v_charge (current tapering) until current drops to
        i_cutoff. Returns time series of soc, v_terminal, current.
        """
        dt = max_step
        t, soc, v1 = 0.0, soc0, v1_0
        ts, socs, v1s, vts, currents = [], [], [], [], []
        current = -abs(i_cc)  # charging: negative convention
        phase = "CC"

        while t < t_max:
            # Switch CC -> CV once terminal voltage reaches the charge voltage
            vt_now = self.terminal_voltage(soc, v1, current)
            if phase == "CC" and vt_now >= v_charge:
                phase = "CV"

            if phase == "CV":
                # Solve for current such that terminal voltage == v_charge
                # vt = ocv(soc) - current*r0 - v1 = v_charge  -> current = (ocv - v1 - v_charge)/r0
                ocv = ocv_soc(soc, self.v_max, self.v_min_ocv)
                current = (ocv - v1 - v_charge) / self.r0
                current = min(current, 0.0)  # never let it flip to discharge
                if abs(current) <= i_cutoff:
                    ts.append(t); socs.append(soc); v1s.append(v1)
                    vts.append(self.terminal_voltage(soc, v1, current)); currents.append(current)
                    break

            dsoc_dt, dv1_dt = self.state_derivative(soc, v1, current)
            soc = float(np.clip(soc + dsoc_dt * dt, 0.0, 1.0))
            v1 = v1 + dv1_dt * dt
            t += dt

            ts.append(t); socs.append(soc); v1s.append(v1)
            vts.append(self.terminal_voltage(soc, v1, current)); currents.append(current)

            if soc >= 1.0 and phase == "CC":
                phase = "CV"

        return {"t": np.array(ts), "soc": np.array(socs), "v1": np.array(v1s),
                "v_terminal": np.array(vts), "current": np.array(currents)}


class BatteryPack:
    """Ns (series) x Np (parallel) pack built from identical LiIonCell units."""

    def __init__(self, cell: LiIonCell, ns: int = 2, np_: int = 1):
        self.cell = cell
        self.ns = ns
        self.np = np_
        self.capacity_ah = cell.Q / 3600.0 * np_
        self.v_max = cell.v_max * ns
        self.v_min_ocv = cell.v_min_ocv * ns

    def pack_voltage(self, soc, v1, pack_current):
        """Pack terminal voltage; pack_current > 0 = discharge."""
        cell_current = pack_current / self.np
        return self.ns * self.cell.terminal_voltage(soc, v1, cell_current)

    def simulate_constant_power(self, power_w, soc0=1.0, v1_0=0.0,
                                 t_max=3 * 3600.0, max_step=5.0,
                                 v_cutoff_pack=None):
        """
        Simulate the pack under a constant *power* load (more realistic for
        an EPS bus than constant current): power_w > 0 = discharging into
        the load, power_w < 0 = being charged at that power.
        Current is solved implicitly at each step from P = V(soc,I)*I.
        """
        if v_cutoff_pack is None:
            v_cutoff_pack = self.ns * CELL_V_DISCHARGE_CUTOFF

        from scipy.optimize import brentq

        def solve_current(soc, v1):
            def f(I):
                return self.pack_voltage(soc, v1, I) * I - power_w
            try:
                return brentq(f, -20.0, 20.0, xtol=1e-9)
            except ValueError:
                return 0.0

        t, soc, v1 = 0.0, soc0, v1_0
        ts, socs, vts, currents = [t], [soc], [self.pack_voltage(soc, v1, 0)], [0.0]

        while t < t_max:
            I_pack = solve_current(soc, v1)
            cell_I = I_pack / self.np
            dsoc_dt, dv1_dt = self.cell.state_derivative(soc, v1, cell_I)
            soc = float(np.clip(soc + dsoc_dt * max_step, 0.0, 1.0))
            v1 = v1 + dv1_dt * max_step
            t += max_step
            vt = self.pack_voltage(soc, v1, I_pack)

            ts.append(t); socs.append(soc); vts.append(vt); currents.append(I_pack)

            if power_w > 0 and vt <= v_cutoff_pack:
                break
            if power_w < 0 and soc >= 1.0:
                break

        return {"t": np.array(ts), "soc": np.array(socs),
                "v_terminal": np.array(vts), "current": np.array(currents)}
