"""
aging.py

Long-duration degradation models for Session 6: battery aging (cycle +
calendar) and solar cell radiation degradation. These turn the fixed
Beginning-of-Life (BOL) component models from Sessions 1-2 into
time-evolving ones, so a multi-year mission lifetime can be estimated.

Every rate/coefficient below is taken from a real published source, not
invented, and is flagged with its source and the scope of applicability
(cell chemistry, orbit, temperature) it was measured under. Applying any
literature-derived rate to a *different* specific cell/orbit than it was
measured on is itself an approximation - the point of citing sources here
is so that approximation is visible and replaceable, not so it reads as
an exact spec.

--------------------------------------------------------------------------
BATTERY CYCLE AGING
--------------------------------------------------------------------------
Modeled as a per-cycle capacity-loss "stress function" of depth-of-discharge
(DoD), following the near-quadratic form reported for 18650 Li-ion cells:

    Phi(u) = CYCLE_STRESS_A * u ** CYCLE_STRESS_Z

where u is the DoD of that cycle (0-1) and Phi(u) is the fractional
capacity loss caused by one cycle at that depth.
Source: "Dynamic Valuation of Battery Lifetime" (arXiv:2011.08425), which
reports this stress function for 18650 Li(NiMnCo)O2 cells with a cycle
life of ~1000 cycles at 80% DoD to 80% SoH - consistent with
Phi(0.8) * 1000 ≈ 0.20 (a 20% capacity loss), which is exactly what the
formula gives, so it self-checks against the source's stated cycle life.

In this project, each orbit is naturally one charge/discharge cycle
(charge in sunlight, discharge in eclipse), so "DoD of that cycle" is
simply (max SoC - min SoC) reached during that orbit - no separate cycle-
counting logic is needed.

--------------------------------------------------------------------------
BATTERY CALENDAR AGING
--------------------------------------------------------------------------
Modeled as a constant fractional capacity loss per unit time, independent
of cycling:

    calendar_loss(days) = CALENDAR_FADE_RATE_PER_MONTH * (days / 30.437)

Source: Keil & Jossen et al., "Calendar Aging of Lithium-Ion Batteries:
I. Impact of the Graphite Anode on Capacity Fade" (J. Electrochem. Soc.,
IOPscience): ~0.2 percentage points of capacity fade per month at 25 C
(rising to ~0.5 pp/month at 50 C) for commercial 18650 cells. This project
uses the 25 C (room/typical battery-compartment temperature) figure and
does not model a separate thermal environment - a simplification flagged
here and in REPORT.md's Limitations section.

Cycle and calendar aging are combined additively (a standard first-order
approximation; real aging mechanisms interact non-linearly, but additive
superposition is the common starting point in the literature above).

--------------------------------------------------------------------------
SOLAR CELL RADIATION DEGRADATION
--------------------------------------------------------------------------
Modeled as a constant fractional power-degradation rate per year,
depending on LEO altitude (higher altitude = less atmospheric/radiation
exposure = slower degradation, for a given orbit inclination):

    rate_per_year(300 km) ≈ 6.0 %/year   (2 x the reported 3.0%/6-month)
    rate_per_year(700 km) ≈ 3.0 %/year   (2 x the reported 1.5%/6-month)
    (linearly interpolated/extrapolated between/beyond these altitudes)

Source: "Degradation Modeling and Telemetry-Based Analysis of Solar Cells
in LEO for Nano- and Pico-Satellites" (2025, MDPI Applied Sciences,
doi:10.3390/app15169208) - specifically for triple-junction (TJ) GaAs
cells on CubeSat/PocketQube-class platforms, matching this project's
AzurSpace 3G30A reference cell family. The paper reports 6-month power
loss figures; this project doubles them for an annual rate, treating the
degradation as approximately linear over the mission timescales simulated
here (a simplification - real degradation curves often flatten somewhat
over very long missions).
"""

from dataclasses import dataclass, field
import numpy as np

# --- Battery cycle aging (Dynamic Valuation of Battery Lifetime, arXiv:2011.08425) ---
CYCLE_STRESS_A = 3.14e-4
CYCLE_STRESS_Z = 2.03

# --- Battery calendar aging (Keil et al., J. Electrochem. Soc., via IOPscience) ---
CALENDAR_FADE_RATE_PER_MONTH = 0.002   # 0.2 percentage points/month at 25 C
DAYS_PER_MONTH = 30.437

# --- Solar cell (TJ GaAs) radiation degradation in LEO (MDPI Applied Sciences 2025) ---
SOLAR_DEG_ALT_LOW_KM = 300.0
SOLAR_DEG_ALT_HIGH_KM = 700.0
SOLAR_DEG_RATE_LOW = 0.06     # fraction/year at 300 km
SOLAR_DEG_RATE_HIGH = 0.03    # fraction/year at 700 km

# --- Standard industry end-of-life criterion for Li-ion capacity ---
EOL_CAPACITY_THRESHOLD = 0.80  # SoH fraction (80% of BOL capacity)


def cycle_capacity_loss(dod_fraction: float, n_cycles: float = 1.0) -> float:
    """Fractional capacity loss from `n_cycles` orbits/cycles at the given
    depth-of-discharge (0-1)."""
    dod = max(0.0, min(1.0, dod_fraction))
    return CYCLE_STRESS_A * (dod ** CYCLE_STRESS_Z) * n_cycles


def calendar_capacity_loss(days: float) -> float:
    """Fractional capacity loss from calendar aging over `days`, at the
    25 C reference rate."""
    return CALENDAR_FADE_RATE_PER_MONTH * (days / DAYS_PER_MONTH)


def solar_degradation_rate_per_year(altitude_km: float) -> float:
    """Linear interpolation (and extrapolation, clamped at 0) of the TJ GaAs
    LEO power-degradation rate between the two literature data points."""
    lo, hi = SOLAR_DEG_ALT_LOW_KM, SOLAR_DEG_ALT_HIGH_KM
    rate_lo, rate_hi = SOLAR_DEG_RATE_LOW, SOLAR_DEG_RATE_HIGH
    if altitude_km <= lo:
        return rate_lo
    if altitude_km >= hi:
        return max(rate_hi - (rate_lo - rate_hi) * (altitude_km - hi) / (hi - lo), 0.0)
    frac = (altitude_km - lo) / (hi - lo)
    return rate_lo + frac * (rate_hi - rate_lo)


@dataclass
class BatteryHealthState:
    """
    Tracks battery state-of-health (SoH) over a mission: capacity fade from
    cycle + calendar aging, and a simple derived internal-resistance growth.
    """
    soh: float = 1.0                 # fraction of BOL capacity remaining
    cumulative_cycle_loss: float = 0.0
    cumulative_calendar_loss: float = 0.0
    age_days: float = 0.0
    n_maintenance_events: int = 0

    def update(self, dod_fraction: float, n_cycles: float, days_elapsed: float):
        cyc_loss = cycle_capacity_loss(dod_fraction, n_cycles)
        cal_loss = calendar_capacity_loss(days_elapsed)
        self.cumulative_cycle_loss += cyc_loss
        self.cumulative_calendar_loss += cal_loss
        self.age_days += days_elapsed
        self.soh = max(0.0, 1.0 - self.cumulative_cycle_loss - self.cumulative_calendar_loss)

    def resistance_scale_factor(self) -> float:
        """
        Simple engineering approximation: internal resistance grows
        inversely with SoH (a fresh battery -> scale 1.0; a battery at 80%
        SoH -> ~1.25x the BOL resistance). This is NOT from the same
        literature source as the capacity-fade numbers above - it is a
        qualitative coupling (resistance growth accompanies capacity fade
        in essentially all published aging studies) without a specific
        universal quantitative law, and is flagged as such.
        """
        return 1.0 / max(self.soh, 0.05)

    def replace_battery(self):
        """Simulates a maintenance event: battery pack physically replaced
        or refurbished. Resets aging state; does NOT affect the solar array."""
        self.soh = 1.0
        self.cumulative_cycle_loss = 0.0
        self.cumulative_calendar_loss = 0.0
        self.n_maintenance_events += 1


@dataclass
class SolarArrayHealthState:
    """Tracks solar array power degradation from radiation exposure over a
    mission, at a fixed altitude-dependent annual rate."""
    altitude_km: float
    age_days: float = 0.0

    def power_factor(self) -> float:
        """Fraction of BOL power still available, given elapsed mission time."""
        years = self.age_days / 365.25
        rate = solar_degradation_rate_per_year(self.altitude_km)
        return max(0.0, 1.0 - rate * years)

    def advance(self, days_elapsed: float):
        self.age_days += days_elapsed
