"""
solar_cell.py

Single-diode electrical model of a photovoltaic cell/assembly, calibrated
against a real space-grade solar cell datasheet (AzurSpace 3G30A, triple-
junction GaAs, BOL - Beginning Of Life).

Model (5-parameter single-diode equivalent circuit):

    I = Iph - I0 * (exp((V + I*Rs) / Vt) - 1) - (V + I*Rs) / Rsh

where:
    Iph : photogenerated current [A]
    I0  : diode reverse saturation current [A]
    Rs  : series resistance [ohm]
    Rsh : shunt (parallel) resistance [ohm]
    Vt  : thermal voltage of the modified diode, Vt = n * k * T / q [V]
    n   : diode ideality factor (lumped, effective value for the assembly)

Because a multi-junction cell is physically three diodes in series, this
single-diode model is a *lumped equivalent circuit*, not a physical model of
each subcell. This is standard practice for system-level (EPS) simulation
where the goal is accurate terminal I-V behaviour, not subcell physics.

Reference datasheet values (AzurSpace 3G30A, BOL, AM0 1367 W/m^2, T = 28 C):
    Voc = 2.690 V
    Isc = 0.5196 A
    Vmp = 2.409 V
    Imp = 0.5029 A
    dVoc/dT = -6.2 mV/C
    dIsc/dT = +0.36 mA/C
Source: AZUR SPACE Solar Power GmbH datasheet 0003401-01-01_DB_3G30A.
"""

from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq, least_squares

# --- Physical constants ---
Q = 1.602176634e-19     # electron charge [C]
K_B = 1.380649e-23       # Boltzmann constant [J/K]

# --- Reference (datasheet) operating point, AzurSpace 3G30A, BOL ---
REF_VOC = 2.690          # [V]
REF_ISC = 0.5196         # [A]
REF_VMP = 2.409          # [V]
REF_IMP = 0.5029         # [A]
REF_G = 1367.0           # [W/m^2] AM0
REF_T = 28.0 + 273.15    # [K]
DVOC_DT = -6.2e-3        # [V/K]
DISC_DT = 0.36e-3        # [A/K]


@dataclass
class SingleDiodeParams:
    """Fitted single-diode parameters at reference conditions (STC/BOL)."""
    n: float      # ideality factor [-]
    Rs: float     # series resistance [ohm]
    Rsh: float    # shunt resistance [ohm]
    Iph_ref: float  # photocurrent at reference G, T [A]
    I0_ref: float   # saturation current at reference T [A]


def thermal_voltage(n: float, T: float) -> float:
    """Modified thermal voltage Vt = n*k*T/q for a single cell (Ns=1)."""
    return n * K_B * T / Q


def _iph_i0_from_two_points(Isc, Voc, Rs, Rsh, Vt):
    """
    Solve the linear 2x2 system obtained by imposing the model to pass
    exactly through the short-circuit point (0, Isc) and the open-circuit
    point (Voc, 0). Returns (Iph, I0).
    """
    a11, a12 = 1.0, -np.expm1(Isc * Rs / Vt)
    a21, a22 = 1.0, -np.expm1(Voc / Vt)
    b1 = Isc + Isc * Rs / Rsh
    b2 = Voc / Rsh
    A = np.array([[a11, a12], [a21, a22]])
    b = np.array([b1, b2])
    Iph, I0 = np.linalg.solve(A, b)
    return Iph, I0


def current_from_voltage(V, Iph, I0, Rs, Rsh, Vt, I_bracket=(-2.0, 5.0)):
    """
    Solve the implicit single-diode equation for I at a given V using a
    bracketed root finder (robust, no initial-guess sensitivity).

        f(I) = Iph - I0*(exp((V+I*Rs)/Vt) - 1) - (V+I*Rs)/Rsh - I = 0

    Works for scalar V; vectorized via numpy.vectorize in higher-level calls.
    """
    def f(I):
        return Iph - I0 * np.expm1((V + I * Rs) / Vt) - (V + I * Rs) / Rsh - I
    lo, hi = I_bracket
    return brentq(f, lo, hi, xtol=1e-12, rtol=1e-12, maxiter=200)


_current_from_voltage_vec = np.vectorize(current_from_voltage, excluded=["Iph", "I0", "Rs", "Rsh", "Vt", "I_bracket"])


def fit_datasheet_params(Isc=REF_ISC, Voc=REF_VOC, Vmp=REF_VMP, Imp=REF_IMP,
                          T=REF_T, n0=3.0, Rs0=0.05, Rsh0=500.0):
    """
    Extract (n, Rs, Rsh, Iph, I0) from four datasheet points (Isc, Voc, Vmp,
    Imp) using the classic translation method:

      1. Given a trial (n, Rs, Rsh), Iph and I0 are obtained analytically by
         forcing the model to pass through (0, Isc) and (Voc, 0).
      2. (n, Rs, Rsh) are then adjusted with a nonlinear least-squares solver
         so that the model also reproduces the maximum power point (Vmp, Imp)
         and satisfies dP/dV = 0 there (true MPP condition).

    This is the same procedure engineers use to fit single-diode models to
    manufacturer datasheets (c.f. Villalva et al., 2009, "Comprehensive
    Approach to Modeling and Simulation of Photovoltaic Arrays").
    """
    Pmp_target = Vmp * Imp

    def residuals(x):
        n, Rs, Rsh = x
        Vt = thermal_voltage(n, T)
        try:
            Iph, I0 = _iph_i0_from_two_points(Isc, Voc, Rs, Rsh, Vt)
        except np.linalg.LinAlgError:
            return [1e3, 1e3]

        # residual 1: model current at Vmp should equal Imp
        I_model = current_from_voltage(Vmp, Iph, I0, Rs, Rsh, Vt)
        res_I = I_model - Imp

        # residual 2: dP/dV at Vmp should be zero (true MPP), via central
        # finite difference on the model I(V) curve
        dV = 1e-4
        I_plus = current_from_voltage(Vmp + dV, Iph, I0, Rs, Rsh, Vt)
        I_minus = current_from_voltage(Vmp - dV, Iph, I0, Rs, Rsh, Vt)
        P_plus = (Vmp + dV) * I_plus
        P_minus = (Vmp - dV) * I_minus
        dPdV = (P_plus - P_minus) / (2 * dV)

        return [res_I / Imp, dPdV / Pmp_target]

    sol = least_squares(residuals, x0=[n0, Rs0, Rsh0],
                         bounds=([1.0, 1e-4, 1.0], [6.0, 5.0, 1e5]),
                         xtol=1e-14, ftol=1e-14)

    n, Rs, Rsh = sol.x
    Vt = thermal_voltage(n, T)
    Iph, I0 = _iph_i0_from_two_points(Isc, Voc, Rs, Rsh, Vt)

    return SingleDiodeParams(n=n, Rs=Rs, Rsh=Rsh, Iph_ref=Iph, I0_ref=I0), sol


class SolarCell:
    """
    Single solar cell (or lumped assembly) with a single-diode electrical
    model, referenced to given irradiance/temperature conditions and
    translated to arbitrary (G, T) via standard PV translation equations.
    """

    def __init__(self, params: SingleDiodeParams, G_ref=REF_G, T_ref=REF_T,
                 dIsc_dT=DISC_DT, Eg=1.42 * Q):
        self.params = params
        self.G_ref = G_ref
        self.T_ref = T_ref
        self.dIsc_dT = dIsc_dT
        self.Eg = Eg  # effective bandgap energy [J] (GaAs top junction, dominant)

    def _translate(self, G, T):
        """Translate Iph, I0, Rsh to operating conditions (G, T)."""
        p = self.params
        # Photocurrent scales ~linearly with irradiance, plus a linear
        # temperature correction from the datasheet's dIsc/dT.
        Iph = (p.Iph_ref + self.dIsc_dT * (T - self.T_ref)) * (G / self.G_ref)

        # Saturation current: strong exponential temperature dependence
        # (De Soto et al. 2006 / standard diode temperature scaling).
        I0 = p.I0_ref * (T / self.T_ref) ** 3 * np.exp(
            (self.Eg / (p.n * K_B)) * (1.0 / self.T_ref - 1.0 / T)
        )

        # Shunt resistance often modeled as inversely proportional to G
        # (De Soto et al., 2006); kept constant if G == G_ref.
        Rsh = p.Rsh * (self.G_ref / G) if G > 0 else 1e12

        Vt = thermal_voltage(p.n, T)
        return Iph, I0, Rsh, Vt

    def iv_curve(self, G, T, n_points=300, v_max_factor=1.02):
        """
        Compute the I-V and P-V curve at given irradiance G [W/m^2] and
        temperature T [K]. Returns dict with V, I, P arrays and key metrics
        (Isc, Voc, Vmp, Imp, Pmax, Fill Factor).
        """
        if G <= 0:
            V = np.linspace(0, 0.01, n_points)
            return {"V": V, "I": np.zeros_like(V), "P": np.zeros_like(V),
                    "Isc": 0.0, "Voc": 0.0, "Vmp": 0.0, "Imp": 0.0,
                    "Pmax": 0.0, "FF": 0.0, "G": G, "T": T}

        p = self.params
        Iph, I0, Rsh, Vt = self._translate(G, T)

        # Open-circuit voltage: solve Iph - I0*(exp(V/Vt)-1) - V/Rsh = 0
        def f_voc(V):
            return Iph - I0 * np.expm1(V / Vt) - V / Rsh
        Voc = brentq(f_voc, 1e-6, 6.0, xtol=1e-12)

        V = np.linspace(0, Voc * v_max_factor, n_points)
        I = _current_from_voltage_vec(V, Iph, I0, p.Rs, Rsh, Vt)
        I = np.clip(I, 0, None)
        P = V * I

        Isc = current_from_voltage(0.0, Iph, I0, p.Rs, Rsh, Vt)
        idx_mp = np.argmax(P)
        Vmp, Imp, Pmax = V[idx_mp], I[idx_mp], P[idx_mp]
        FF = Pmax / (Voc * Isc) if Voc * Isc > 0 else 0.0

        return {"V": V, "I": I, "P": P, "Isc": Isc, "Voc": Voc,
                "Vmp": Vmp, "Imp": Imp, "Pmax": Pmax, "FF": FF,
                "G": G, "T": T}
