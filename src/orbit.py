"""
orbit.py

Simplified LEO (Low Earth Orbit) model for CubeSat power budget analysis.

Assumptions (explicitly simplified, standard first-order model for
preliminary EPS sizing - see e.g. Wertz & Larson, "Space Mission Analysis
and Design" (SMAD), for the underlying geometry):

  - Circular orbit at a given altitude.
  - Cylindrical Earth shadow model (no penumbra / atmospheric refraction
    of sunlight around the Earth's limb): the spacecraft is either in full
    sunlight or full eclipse, no gradual transition.
  - Eclipse duration depends on orbital altitude and the beta angle (the
    angle between the orbit plane and the Earth-Sun line). Beta angle is
    treated as constant over the timescales simulated here (in reality it
    drifts slowly, over weeks, due to orbital precession and Earth's
    motion around the Sun - out of scope for this simplified model).
  - The solar array is assumed to be actively Sun-pointed by the ADCS
    whenever in sunlight, so it always sees the full solar constant
    (1367 W/m^2, AM0) with no cosine loss. This isolates the *orbital*
    power availability question from *attitude-dependent* array pointing,
    which would need a full attitude/pointing model to do properly.

None of these are exotic assumptions - they are the standard starting
point for a preliminary CubeSat EPS power budget, and each one is a
natural place to add fidelity in a later revision (partial eclipse/
penumbra, time-varying beta angle, fixed body-mounted panels with cosine
losses, etc.).
"""

from dataclasses import dataclass
import numpy as np

# --- Constants ---
R_EARTH_KM = 6378.137          # Earth mean equatorial radius [km]
MU_EARTH = 398600.4418         # Earth gravitational parameter [km^3/s^2]
SOLAR_CONSTANT = 1367.0        # AM0 solar irradiance [W/m^2]


def orbital_period_s(altitude_km: float) -> float:
    """Orbital period [s] of a circular orbit at the given altitude, via
    Kepler's third law: T = 2*pi*sqrt(a^3/mu)."""
    a = R_EARTH_KM + altitude_km
    return 2 * np.pi * np.sqrt(a ** 3 / MU_EARTH)


def eclipse_fraction(altitude_km: float, beta_deg: float) -> float:
    """
    Fraction of the orbital period spent in Earth's shadow, for a
    circular orbit at the given altitude and beta angle (deg), using the
    standard cylindrical-shadow formula:

        fe = (1/pi) * arccos( sqrt(h^2 + 2*Re*h) / ((Re+h) * cos(beta)) )

    Returns 0.0 if the beta angle is large enough that the orbit never
    enters shadow (a "beta angle escape" / permanently sunlit orbit).
    """
    h = altitude_km
    a = R_EARTH_KM + h
    beta = np.radians(beta_deg)
    denom = a * np.cos(beta)
    if denom <= 0:
        return 0.0
    arg = np.sqrt(h ** 2 + 2 * R_EARTH_KM * h) / denom
    if arg >= 1.0:
        return 0.0  # beta angle escape: continuous sunlight
    return float(np.arccos(arg) / np.pi)


@dataclass
class OrbitParams:
    altitude_km: float
    beta_deg: float
    period_s: float
    eclipse_frac: float
    eclipse_duration_s: float
    sunlit_duration_s: float


def define_orbit(altitude_km: float, beta_deg: float) -> OrbitParams:
    T = orbital_period_s(altitude_km)
    fe = eclipse_fraction(altitude_km, beta_deg)
    return OrbitParams(altitude_km=altitude_km, beta_deg=beta_deg, period_s=T,
                        eclipse_frac=fe, eclipse_duration_s=fe * T,
                        sunlit_duration_s=(1 - fe) * T)


def irradiance_profile(orbit: OrbitParams, n_orbits: float, dt: float,
                        t0_fraction: float = 0.0):
    """
    Generate a time-varying irradiance profile G(t) [W/m^2] over
    `n_orbits` orbital periods, sampled every `dt` seconds.

    The orbit is assumed to start at eclipse-entry + t0_fraction*period
    (t0_fraction in [0,1)) so a partial first sunlit/eclipse phase can be
    represented if desired; default 0.0 starts at the beginning of the
    sunlit phase.

    Returns (t, G, sun_flag) arrays.
    """
    T = orbit.period_s
    t_max = n_orbits * T
    n = int(t_max / dt)
    t = np.arange(n) * dt

    phase = ((t + t0_fraction * T) % T) / T
    sunlit_frac = 1 - orbit.eclipse_frac
    sun_flag = phase < sunlit_frac
    G = np.where(sun_flag, SOLAR_CONSTANT, 0.0)
    return t, G, sun_flag
