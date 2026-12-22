"""Tests for h2_bottleneck.pipeline (general flow equation, Menon, n.d.; Swamee and Jain, 1976)."""
import math

import pytest

from h2_bottleneck import inputs, props
from h2_bottleneck import pipeline as pl

GASES = ("Hydrogen", "Methane")
PSI = 6894.757            # Pa per psi
INCH, MILE = 0.0254, 1609.344
R, M_AIR = 8.314462618, 28.9647e-3


@pytest.fixture
def pipe():
    """PL150-like line: 29 km, 36 in OD x 0.75 in wall, 18 um roughness, 10 degC."""
    return pl.Pipe(L=29e3, D=34.5 * INCH, eps=18e-6, T=283.15, maop=138.9e5)


# ---- Friction factor --------------------------------------------------------
def _colebrook(Re, rr):
    f = 0.02
    for _ in range(100):
        f = (-2 * math.log10(rr / 3.7 + 2.51 / (Re * math.sqrt(f)))) ** -2
    return f


@pytest.mark.parametrize("Re", [1e4, 1e5, 1e6, 1e7, 1e8])
@pytest.mark.parametrize("rr", [1e-6, 1e-5, 1e-4, 1e-3])
def test_swamee_jain_matches_colebrook(Re, rr):
    assert pl.friction_factor(Re, rr) == pytest.approx(_colebrook(Re, rr), rel=0.02)


def test_friction_laminar_and_zero():
    assert pl.friction_factor(1000.0, 1e-4) == pytest.approx(0.064)
    assert pl.friction_factor(0.0, 1e-4) == 0.0


# ---- General flow equation against a worked example (P1) ---------------------
def test_menon_example_7():
    """Menon (n.d.), Example 7: 10 mi of NPS 20 (0.375 in wall), G = 0.6, Z = 0.85, 1000 to 800 psig,
    70 degF, f = 0.02, base 60 degF and 14.7 psia. Both forms of the equation give 366.9 MMSCFD
    (the printed 381 is an arithmetic slip; validation_log P1)."""
    D, L = (20 - 2 * 0.375) * INCH, 10 * MILE
    p1, p2 = (1000 + 14.7) * PSI, (800 + 14.7) * PSI
    M = 0.6 * M_AIR
    ZRT = 0.85 * R / M * (70 - 32) / 1.8 + 0.85 * R / M * 273.15
    unit = pl.pressure_squared_drop(1.0, 0.02, ZRT, L, D)                 # p1^2 - p2^2 at 1 kg/s
    mdot = math.sqrt((p1**2 - p2**2) / unit)
    rho_base = 14.7 * PSI * M / (R * ((60 - 32) / 1.8 + 273.15))          # ideal gas at base conditions
    q_scfd = mdot / rho_base * 86400 / 0.028316847
    assert q_scfd / 1e6 == pytest.approx(366.9, rel=0.003)


@pytest.mark.parametrize("gas,q", [("Methane", 44.8e6 / 86400), ("Hydrogen", 21.1e6 / 86400)])
def test_hand_calculation_topic8(pipe, gas, q):
    """P4: B41OD Topic 8 method (Haaland friction with log10, incompressible dp at the average pressure,
    one correction) agrees with the code within 2 %. Notebook 05 section 1 shows the numbers."""
    mdot, A = props.rho_sc(gas) * q, math.pi * pipe.D**2 / 4
    p_avg = pipe.maop
    for _ in range(2):
        rho, mu = props.rho(p_avg, pipe.T, gas), props.mu(p_avg, pipe.T, gas)
        u = mdot / (rho * A)
        Re = rho * u * pipe.D / mu
        f = (-1.8 * math.log10(6.9 / Re + (pipe.eps / pipe.D / 3.7) ** 1.11)) ** -2
        dp = f * pipe.L / pipe.D * rho * u**2 / 2
        p_avg = pipe.maop - dp / 2
    dp_code = pipe.maop - pl.outlet_pressure(pipe.maop, q, pipe, gas)["p_down"]
    assert dp == pytest.approx(dp_code, rel=0.02)


def test_average_pressure():
    assert pl.average_pressure(100e5, 100e5) == pytest.approx(100e5)
    p = pl.average_pressure(100e5, 50e5)
    assert 75e5 < p < 100e5                                               # above the arithmetic mean


# ---- Solution behaviour --------------------------------------------------------
@pytest.mark.parametrize("gas", GASES)
def test_zero_flow_no_drop(pipe, gas):
    assert pl.outlet_pressure(120e5, 0.0, pipe, gas)["p_down"] == pytest.approx(120e5)


@pytest.mark.parametrize("gas", GASES)
def test_outlet_then_inlet_returns_start(pipe, gas):
    for q in (50.0, 200.0):                                               # Sm3/s, ~4-17 million Sm3/d
        p_out = pl.outlet_pressure(120e5, q, pipe, gas)["p_down"]
        assert pl.inlet_pressure(p_out, q, pipe, gas)["p_up"] == pytest.approx(120e5, rel=1e-6)


@pytest.mark.parametrize("gas", GASES)
def test_drop_grows_with_rate(pipe, gas):
    p = [pl.outlet_pressure(120e5, q, pipe, gas)["p_down"] for q in (50.0, 100.0, 200.0)]
    assert p[0] > p[1] > p[2]


def test_cannot_carry_returns_nan():
    thin = pl.Pipe(L=29e3, D=0.1, eps=18e-6, T=283.15, maop=138.9e5)
    assert math.isnan(pl.outlet_pressure(20e5, 500.0, thin, "Hydrogen")["p_down"])


def test_ideal_gas_limit():
    """Low-pressure H2 (Z ~ 1): hand calculation of eq. (2) with ideal-gas Z R_s T."""
    pipe = pl.Pipe(L=10e3, D=0.3, eps=18e-6, T=288.15, maop=100e5)
    q = 5.0
    r = pl.outlet_pressure(5e5, q, pipe, "Hydrogen")
    mdot = props.rho_sc("Hydrogen") * q
    ideal = pl.pressure_squared_drop(mdot, r["f"], R / 2.01588e-3 * 288.15, pipe.L, pipe.D)
    assert 5e5**2 - r["p_down"] ** 2 == pytest.approx(ideal, rel=0.01)


@pytest.mark.parametrize("gas", GASES)
def test_capacity_inverts_outlet(pipe, gas):
    q = 150.0
    p_out = pl.outlet_pressure(120e5, q, pipe, gas)["p_down"]
    assert pl.capacity(120e5, p_out, pipe, gas) == pytest.approx(q, rel=1e-5)


def test_hydrogen_energy_capacity_close_to_methane(pipe):
    """Same end pressures: H2 carries 80-90 % of the energy of CH4 (Fleer et al., 2025; about 88 %,
    Khan et al., 2021). Expected about 0.78 at these pressures
    (HHV basis). Wide band here; the value is recorded in the validation log (P2)."""
    hhv = {"Hydrogen": 39.4, "Methane": 15.4}                               # kWh/kg (inputs.csv)
    e = {g: pl.capacity(120e5, 90e5, pipe, g) * props.rho_sc(g) * hhv[g] for g in GASES}
    assert 0.7 < e["Hydrogen"] / e["Methane"] < 1.0


def test_velocity_and_maop_flags(pipe):
    r = pl.outlet_pressure(150e5, 50.0, pipe, "Hydrogen")
    assert r["over_maop"]                                                 # 150 bar > 138.9 bar
    assert r["v_erosional"] == pytest.approx(122.0 / math.sqrt(props.rho(r["p_down"], pipe.T, "Hydrogen")), rel=0.01)


# ---- Allowable pressure (A20) --------------------------------------------------
def test_b31_12_ratio_to_natural_gas():
    """Option A (F = 0.50) against natural gas (F = 0.72): 54-69 % for H_f 0.776-1.0."""
    assert pl.hydrogen_maop(1.0, 0.776) == pytest.approx(0.539, abs=0.001)
    assert pl.hydrogen_maop(1.0, 1.0) == pytest.approx(0.694, abs=0.001)
    assert pl.hydrogen_maop(300e5, 1.0, cap=153e5) == 153e5


def test_b31_12_design_formula():
    # P = 2 S t / D x F E T H_f: X52 (358.5 MPa), 0.75 in wall, 36 in OD, Option A, H_f = 1
    p = pl.b31_12_design_pressure(358.5e6, 0.75 * INCH, 36 * INCH, F=0.50, H_f=1.0)
    assert p == pytest.approx(2 * 358.5e6 * 0.75 / 36 * 0.5)


def test_from_inputs():
    pipe = pl.Pipe.from_inputs(inputs.load())
    assert pipe.L == pytest.approx(29e3)
    assert pipe.D == pytest.approx((36 - 1.5) * INCH)
    assert pipe.maop / 1e5 == pytest.approx(138.9)
    assert pipe.T == pytest.approx(283.15)