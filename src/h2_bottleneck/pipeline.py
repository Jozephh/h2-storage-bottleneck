"""Export pipeline PL150 (nodes 1 <-> 2): general flow equation, SI units. Assumptions: docs/decisions.md A18-A21, D5."""
import math
from dataclasses import dataclass

from scipy.optimize import brentq

from h2_bottleneck import props

# API RP 14E: v_e [ft/s] = C / sqrt(rho [lb/ft3]). In SI, v_e [m/s] = C * C_SI / sqrt(rho [kg/m3]).
_FT = 0.3048
_LB_FT3_PER_KG_M3 = 0.062427961
C_EROSIONAL = 100.0                                   # continuous service (Menon, n.d.)
C_SI = _FT / math.sqrt(_LB_FT3_PER_KG_M3)             # ~1.2199, so v_e ~ 122 / sqrt(rho) m/s


# ---- Friction factor --------------------------------------------------------
def friction_factor(Re, rel_rough):
    """Darcy friction factor. Swamee and Jain (1976), explicit form of Colebrook-White:
    f = 0.25 / [log10(eps/(3.7 D) + 5.74 / Re^0.9)]^2, within 2% of Colebrook for
    1e4 <= Re <= 1e8 and 1e-6 <= eps/D <= 1e-3 (tested). Laminar (Re <= 2000): 64/Re."""
    if Re <= 0:
        return 0.0
    if Re <= 2000:
        return 64.0 / Re
    return 0.25 / math.log10(rel_rough / 3.7 + 5.74 / Re**0.9) ** 2


def average_pressure(p_up, p_down):
    """Menon (n.d.) eq. 2.25: mean pressure along an isothermal gas pipe (Pa, absolute)."""
    return 2.0 / 3.0 * (p_up + p_down - p_up * p_down / (p_up + p_down))


def pressure_squared_drop(mdot, f, ZRT, L, D):
    """General flow equation (2): p_up^2 - p_down^2 (Pa^2) for mass flow mdot (kg/s),
    Darcy friction factor f, Z*R_s*T (J/kg = Pa.m3/kg), length L (m), inner diameter D (m)."""
    A = math.pi * D**2 / 4
    return f * mdot**2 * ZRT * L / (D * A**2)


# ---- Pipe -------------------------------------------------------------------
@dataclass(frozen=True)
class Pipe:
    L: float      # length, m
    D: float      # inner diameter, m
    eps: float    # absolute roughness, m
    T: float      # flowing (seabed) temperature, K, isothermal (A18)
    maop: float   # maximum allowable operating pressure for the gas carried, Pa (A20)

    def __post_init__(self):
        if not (self.L > 0 and self.D > 0 and self.eps >= 0 and self.T > 0 and self.maop > 0):
            raise ValueError(f"invalid pipe: {self}")

    @property
    def area(self):
        return math.pi * self.D**2 / 4

    @classmethod
    def from_inputs(cls, x):
        """PL150 from inputs.load(): inner diameter = outside diameter - 2 x wall thickness."""
        return cls(L=x["pipeline_length"],
                   D=x["pipeline_diameter"] - 2 * x["pipeline_wall_thickness"],
                   eps=x["pipe_roughness"], T=x["pipeline_temperature"], maop=x["pipeline_maop"])


# ---- Solution ---------------------------------------------------------------
def _state(p_up, p_down, mdot, pipe, gas):
    """Average pressure, Reynolds number, friction factor and p_up^2 - p_down^2 at the averages."""
    p_bar = average_pressure(p_up, p_down)
    rho_bar, mu_bar = props.rho(p_bar, pipe.T, gas), props.mu(p_bar, pipe.T, gas)
    Re = 4 * mdot / (math.pi * pipe.D * mu_bar)
    f = friction_factor(Re, pipe.eps / pipe.D)
    return p_bar, Re, f, pressure_squared_drop(mdot, f, p_bar / rho_bar, pipe.L, pipe.D)


def _velocity_check(p_down, mdot, pipe, gas):
    """Velocity at the downstream (lowest-pressure, fastest) end against the erosional velocity."""
    rho = props.rho(p_down, pipe.T, gas)
    v = mdot / (rho * pipe.area)
    v_e = C_EROSIONAL * C_SI / math.sqrt(rho)
    return v, v_e


def _result(p_up, p_down, q, pipe, gas, p_bar, Re, f):
    mdot = props.rho_sc(gas) * abs(q)
    v, v_e = _velocity_check(p_down, mdot, pipe, gas)
    return dict(p_up=p_up, p_down=p_down, p_avg=p_bar, Re=Re, f=f,
                v_max=v, v_erosional=v_e, erosional_ok=v <= v_e,
                over_maop=max(p_up, p_down) > pipe.maop)


def _nan_result(p_up, p_down):
    return dict(p_up=p_up, p_down=p_down, p_avg=math.nan, Re=math.nan, f=math.nan,
                v_max=math.nan, v_erosional=math.nan, erosional_ok=False, over_maop=False)


def _solve(p_known, q, pipe, gas, known_is_upstream, tol=1e-9, max_iter=100):
    """Iterate (2)-(3) from the known end. Returns (p_other, p_bar, Re, f); p_other is NaN if the
    pipe cannot carry the rate (downstream pressure would fall to zero)."""
    mdot = props.rho_sc(gas) * abs(q)
    if mdot == 0.0:
        return p_known, p_known, 0.0, 0.0
    p_other = p_known
    for _ in range(max_iter):
        p_up, p_down = (p_known, p_other) if known_is_upstream else (p_other, p_known)
        p_bar, Re, f, dp2 = _state(p_up, p_down, mdot, pipe, gas)
        p2 = p_known**2 - dp2 if known_is_upstream else p_known**2 + dp2
        if p2 <= 0:
            return math.nan, math.nan, math.nan, math.nan
        new = math.sqrt(p2)
        if abs(new - p_other) < tol * new:
            return new, p_bar, Re, f
        p_other = new
    raise RuntimeError(f"pipeline did not converge in {max_iter} iterations (q = {q} Sm3/s)")


def outlet_pressure(p_in, q, pipe, gas):
    """Downstream pressure (Pa) for upstream pressure p_in (Pa) and rate |q| (Sm3/s).

    Returns dict(p_up, p_down, p_avg, Re, f, v_max, v_erosional, erosional_ok, over_maop);
    p_down is NaN if the pipe cannot carry this rate from p_in.
    """
    p_out, p_bar, Re, f = _solve(p_in, q, pipe, gas, known_is_upstream=True)
    if math.isnan(p_out):
        return _nan_result(p_in, p_out)
    return _result(p_in, p_out, q, pipe, gas, p_bar, Re, f)


def inlet_pressure(p_out, q, pipe, gas):
    """Upstream pressure (Pa) needed to deliver rate |q| (Sm3/s) at downstream pressure p_out (Pa).
    Same dict as outlet_pressure."""
    p_in, p_bar, Re, f = _solve(p_out, q, pipe, gas, known_is_upstream=False)
    return _result(p_in, p_out, q, pipe, gas, p_bar, Re, f)


def capacity(p_in, p_out, pipe, gas, q_hi=50.0):
    """Rate (Sm3/s) the pipe carries between fixed end pressures p_in > p_out (Pa)."""
    if p_in <= p_out:
        return 0.0

    def g(q):
        p = outlet_pressure(p_in, q, pipe, gas)["p_down"]
        return (p if not math.isnan(p) else 0.0) - p_out

    while g(q_hi) > 0:                                   # widen the bracket until the drop is too large
        q_hi *= 2
        if q_hi > 1e6:
            raise RuntimeError("capacity bracket failed")
    return brentq(g, 0.0, q_hi, xtol=1e-6, rtol=1e-10)


# ---- Allowable pressure for hydrogen (constraint K3; decision A20) -----------
def b31_12_design_pressure(S, t, D_o, F, H_f, E=1.0, T=1.0):
    """ASME B31.12-2014 para. PL-3.7.1: P = (2 S t / D) F E T H_f.
    S specified minimum yield strength (Pa), t wall thickness (m), D_o outside diameter (m);
    F design factor (Option A 0.50; Option B 0.72), E joint factor (1.0 for API 5L),
    T temperature derating (1.0 at <= 250 degF), H_f material performance factor (Table IX-5A)."""
    return 2 * S * t / D_o * F * E * T * H_f


def hydrogen_maop(p_natural_gas, H_f, F_h2=0.50, F_ng=0.72, cap=None):
    """Allowable pressure after conversion to hydrogen, scaled from the natural-gas rating by the
    design factors (B31.12 Option A for a converted line, para. PL-3.21) and capped where a code
    sets a ceiling (e.g. 2,220 psi under PL-3.21; 137.9 barg under IGEM/TD/1 Supp. 2)."""
    p = p_natural_gas * F_h2 * H_f / F_ng
    return min(p, cap) if cap is not None else p