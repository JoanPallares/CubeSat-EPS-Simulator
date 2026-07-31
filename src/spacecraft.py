"""
spacecraft.py

A simple small-spacecraft body with solar panels mounted on 5 of its 6
box faces (the 6th, e.g. -Z, is reserved for a docking port/antenna/
radiator - it has no panel). This is the "5-panel small ship" from
Session 6, built to make the solar-power side of the simulation visually
intuitive: as the body spins, different faces catch the sun and their
individual contributions can be plotted alongside the total.

SCOPE NOTE: attitude here is a simple constant-rate spin about one body
axis (the Z axis), with that axis held at a fixed angle to the Sun
direction (`spin_tilt_deg`, conceptually analogous to a beta angle but
for the spin axis rather than the orbit plane). This is decoupled from
the orbit.py eclipse geometry - eclipse/sunlit timing still comes from
orbit.py, this module only decides *which faces* are illuminated and by
how much (cosine law) *when* the craft is sunlit. No 3D coupling between
orbital position and attitude is modeled (a real mission would combine an
orbit propagator and an attitude propagator in a shared inertial frame);
this is a deliberate simplification appropriate for this project's level
of fidelity, not an oversight.

Panels are fed into the existing single-diode SolarCell model from
Session 1 by scaling the irradiance each panel "sees":
  G_face(t) = G_orbit(t) * illumination_face(t)
which is physically consistent with the single-diode model's own
irradiance scaling (photocurrent proportional to G).
"""

from dataclasses import dataclass, field
from typing import Dict
import numpy as np

FACE_NAMES = ["+X", "-X", "+Y", "-Y", "+Z"]  # 5 panels; -Z has no panel


def face_illumination(t: float, spin_period_s: float, spin_tilt_deg: float) -> Dict[str, float]:
    """
    Illumination (cosine) factor in [0, 1] for each of the 5 panel faces at
    time t, for a body spinning about its Z axis with the given period,
    with the Z axis tilted `spin_tilt_deg` from the (fixed) Sun direction.
    Returns 0 for a face pointing away from the Sun (self-shadowed).
    """
    omega = 2 * np.pi / spin_period_s
    theta = omega * t
    tilt = np.radians(spin_tilt_deg)

    # Sun direction, fixed in this simplified inertial-like frame
    sun = np.array([np.sin(tilt), 0.0, np.cos(tilt)])

    # Body axes at time t (rotating about Z)
    body_x = np.array([np.cos(theta), np.sin(theta), 0.0])
    body_y = np.array([-np.sin(theta), np.cos(theta), 0.0])
    body_z = np.array([0.0, 0.0, 1.0])  # spin axis itself doesn't move

    normals = {
        "+X": body_x, "-X": -body_x,
        "+Y": body_y, "-Y": -body_y,
        "+Z": body_z,
    }
    return {face: max(0.0, float(np.dot(n, sun))) for face, n in normals.items()}


@dataclass
class SmallShip:
    """
    A small spacecraft with 5 body-mounted solar panels (one per face,
    identical Ns x Np cell strings), spinning about its Z axis.

    PERFORMANCE NOTE: a multi-year mission simulation evaluates panel power
    at hundreds of thousands of timesteps. Solving the full single-diode
    I-V curve (via root-finding) at every one of those timesteps is
    needlessly expensive - Pmax scales very close to linearly with
    irradiance G for this single-diode model (verified: the Pmax/G ratio
    stays within a few percent from G=100 to G=1367 W/m^2 at fixed
    temperature). So Pmax(G) is precomputed once at the reference
    irradiance and scaled linearly thereafter - a standard simplification
    in system-level (as opposed to device-level) PV simulation, and >1000x
    faster than solving the implicit diode equation at every step.
    """
    cell: object              # a solar_cell.SolarCell instance
    panel_ns: int = 2
    panel_np: int = 1
    spin_period_s: float = 600.0     # 10-minute spin, illustrative
    spin_tilt_deg: float = 45.0      # spin axis tilt vs. Sun direction
    _pmax_per_string_ref: float = field(default=None, init=False, repr=False)
    _g_ref: float = field(default=None, init=False, repr=False)

    def _ensure_reference_curve(self, temperature_k: float):
        if self._pmax_per_string_ref is None:
            from solar_cell import REF_G
            curve = self.cell.iv_curve(G=REF_G, T=temperature_k, n_points=60)
            self._pmax_per_string_ref = curve["Pmax"] * self.panel_ns * self.panel_np
            self._g_ref = REF_G

    def panel_powers(self, t: float, G_orbit: float, temperature_k: float,
                      degradation_factor: float = 1.0) -> Dict[str, float]:
        """Per-face generated power [W] at time t, given the orbit's
        instantaneous irradiance G_orbit (0 if eclipsed). Uses linear
        Pmax-vs-G scaling from a precomputed reference curve (see class
        docstring)."""
        if G_orbit <= 0:
            return {face: 0.0 for face in FACE_NAMES}
        self._ensure_reference_curve(temperature_k)
        illum = face_illumination(t, self.spin_period_s, self.spin_tilt_deg)
        powers = {}
        for face in FACE_NAMES:
            g_face = G_orbit * illum[face]
            powers[face] = (self._pmax_per_string_ref * (g_face / self._g_ref)
                             * degradation_factor) if g_face > 0 else 0.0
        return powers

    def total_power(self, t: float, G_orbit: float, temperature_k: float,
                     degradation_factor: float = 1.0) -> float:
        return sum(self.panel_powers(t, G_orbit, temperature_k, degradation_factor).values())
