"""
mppt.py

Maximum Power Point Tracking (MPPT) controllers for the solar array model
in solar_cell.py.

Two classic algorithms are implemented:
  - Perturb & Observe (P&O): the workhorse of most commercial MPPT
    converters due to its simplicity. Perturbs the array operating voltage
    and observes the resulting power change to decide the next step
    direction.
  - Incremental Conductance (IncCond): compares dI/dV to -I/V (the
    condition for dP/dV = 0) to decide the step direction. Slightly more
    complex but tends to track faster under rapidly changing irradiance
    and settles with less steady-state oscillation for a given step size.

SCOPE NOTE: at this stage of the project there is no DC-DC converter model
yet (that belongs to the power bus / PDU, Session 4). Here the array
operating voltage is treated as directly and instantaneously settable by
the controller (i.e., an ideal converter with infinite bandwidth). This is
the standard way MPPT *algorithms* (as opposed to converter *circuits*) are
evaluated in the literature, and isolates tracking-algorithm performance
from converter dynamics, which will be added explicitly in Session 4.
"""

from dataclasses import dataclass, field
import numpy as np

from solar_cell import current_from_voltage


@dataclass
class MPPTResult:
    t: np.ndarray
    G: np.ndarray
    v_ref: np.ndarray
    i_meas: np.ndarray
    p_meas: np.ndarray
    v_mpp_true: np.ndarray
    p_mpp_true: np.ndarray
    tracking_efficiency: float


class PerturbObserveMPPT:
    """
    Classic fixed-step Perturb & Observe MPPT.

    step   : voltage perturbation per update [V]
    v_init : initial operating voltage guess [V]
    """

    def __init__(self, v_init: float, step: float = 0.01):
        self.v_ref = v_init
        self.step = step
        self._prev_v = v_init
        self._prev_p = None
        self._direction = 1

    def update(self, v_meas: float, i_meas: float) -> float:
        p_meas = v_meas * i_meas

        if self._prev_p is not None:
            dP = p_meas - self._prev_p
            dV = v_meas - self._prev_v
            if dP > 0:
                self._direction = 1 if dV >= 0 else -1
            elif dP < 0:
                self._direction = -1 if dV >= 0 else 1
            # dP == 0: keep previous direction (rare, flat spot)

        self._prev_v = v_meas
        self._prev_p = p_meas
        self.v_ref = v_meas + self._direction * self.step
        return self.v_ref


class IncrementalConductanceMPPT:
    """
    Incremental Conductance MPPT. Decides direction from the sign of
    (dI/dV + I/V), which is zero exactly at the MPP (since dP/dV =
    I + V*dI/dV = 0 there).

    step   : voltage perturbation per update [V]
    v_init : initial operating voltage guess [V]
    """

    def __init__(self, v_init: float, step: float = 0.01):
        self.v_ref = v_init
        self.step = step
        self._prev_v = v_init
        self._prev_i = None

    def update(self, v_meas: float, i_meas: float) -> float:
        if self._prev_i is None:
            self.v_ref = v_meas + self.step
            self._prev_v, self._prev_i = v_meas, i_meas
            return self.v_ref

        dV = v_meas - self._prev_v
        dI = i_meas - self._prev_i

        if abs(dV) < 1e-9:
            # Voltage did not move (converter saturated / repeated sample):
            # use dI alone as a proxy.
            direction = 0 if abs(dI) < 1e-9 else (1 if dI > 0 else -1)
        else:
            inc_cond = dI / dV
            neg_avg_cond = -i_meas / v_meas if v_meas > 1e-6 else 0.0
            # At the MPP: dI/dV == -I/V. Above MPP (higher V): dI/dV < -I/V.
            direction = 1 if inc_cond > neg_avg_cond else -1

        self._prev_v, self._prev_i = v_meas, i_meas
        self.v_ref = v_meas + direction * self.step
        return self.v_ref


def _true_mpp(cell, G, T):
    curve = cell.iv_curve(G=G, T=T, n_points=400)
    return curve["Vmp"], curve["Pmax"]


def simulate_mppt(cell, controller, G_profile, T=301.15, dt=1.0):
    """
    Drive `controller` against the solar cell model `cell` over an
    irradiance profile G_profile (array, one value per time step of
    length dt). At each step:
      1. Evaluate the array current at the controller's current v_ref.
      2. Feed (v_ref, i_meas) back to the controller to get the next v_ref.
      3. Compute the true MPP at this irradiance for comparison.
    Returns an MPPTResult with time histories and overall tracking
    efficiency (energy tracked / energy available at the true MPP).
    """
    n = len(G_profile)
    t = np.arange(n) * dt
    v_ref_hist = np.zeros(n)
    i_meas_hist = np.zeros(n)
    p_meas_hist = np.zeros(n)
    v_mpp_hist = np.zeros(n)
    p_mpp_hist = np.zeros(n)

    for k in range(n):
        G = G_profile[k]
        v_ref_hist[k] = controller.v_ref
        if G <= 0:
            i_meas = 0.0
        else:
            Iph, I0, Rsh, Vt = cell._translate(G, T)
            p = cell.params
            try:
                i_meas = current_from_voltage(controller.v_ref, Iph, I0, p.Rs, Rsh, Vt)
                i_meas = max(i_meas, 0.0)
            except Exception:
                i_meas = 0.0
        i_meas_hist[k] = i_meas
        p_meas_hist[k] = controller.v_ref * i_meas

        v_mpp, p_mpp = _true_mpp(cell, G, T)
        v_mpp_hist[k] = v_mpp
        p_mpp_hist[k] = p_mpp

        controller.update(controller.v_ref, i_meas)

    trapz_fn = getattr(np, "trapezoid", None) or np.trapz
    energy_tracked = trapz_fn(p_meas_hist, t)
    energy_available = trapz_fn(p_mpp_hist, t)
    eff = energy_tracked / energy_available if energy_available > 0 else 0.0

    return MPPTResult(t=t, G=np.array(G_profile), v_ref=v_ref_hist,
                       i_meas=i_meas_hist, p_meas=p_meas_hist,
                       v_mpp_true=v_mpp_hist, p_mpp_true=p_mpp_hist,
                       tracking_efficiency=eff)
