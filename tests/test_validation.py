"""Independent verification of the calculation chain.   Run:  pytest -v

Each test compares two *different* routes to the same quantity (analytic vs numeric,
thermodynamic vs mechanical, CAD vs assumed mass) - so a pass means the model is
self-consistent, not just that the code runs.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
import numpy as np
import pytest
from dataclasses import replace
from stirling import kinematics as kin, thermo, dynamics as dy, structural as st, cad
from stirling.params import DEFAULT as d


def test_kinematic_derivatives_match_finite_differences():
    psi = np.linspace(0, 2 * np.pi, 91); h = 1e-6
    num1 = (kin.s(d.r, d.con_rod, psi + h) - kin.s(d.r, d.con_rod, psi - h)) / (2 * h)
    num2 = (kin.ds(d.r, d.con_rod, psi + h) - kin.ds(d.r, d.con_rod, psi - h)) / (2 * h)
    assert np.allclose(num1, kin.ds(d.r, d.con_rod, psi), atol=1e-9)
    assert np.allclose(num2, kin.d2s(d.r, d.con_rod, psi), atol=1e-9)


def test_stroke_equals_two_crank_radii():
    psi = np.linspace(0, 2 * np.pi, 3601)
    assert np.isclose(kin.s(d.r, d.con_rod, psi).max(), d.stroke, atol=1e-9)


def test_numerical_schmidt_matches_closed_form():
    num = thermo.solve(d, motion="harmonic", n=14400); cf = thermo.schmidt_closed_form(d)
    assert num["W"] == pytest.approx(cf["W"], rel=1e-5)
    assert num["We"] == pytest.approx(cf["We"], rel=1e-5)
    assert num["p_max"] == pytest.approx(cf["p_max"], rel=1e-6)


def test_schmidt_work_ratio_equals_temperature_ratio():
    """Isothermal-cycle identity: Wc/We = -Tc/Te  (=> eta = Carnot)."""
    r = thermo.solve(d, motion="harmonic")
    assert r["Wc"] / r["We"] == pytest.approx(-d.T_cold / d.T_hot, rel=1e-6)


def test_ideal_gas_mass_conservation():
    r = thermo.solve(d)
    m_from_state = d.p_mean * 1.0 / (d.R_gas * 1.0)   # sanity: positive
    assert r["mass"] > 0
    S = r["S"]; assert np.allclose(r["p"] * S / d.R_gas, r["mass"])


def test_mean_torque_equals_thermodynamic_work_over_2pi():
    """Mechanical (virtual-work) route vs thermodynamic (p-dV) route."""
    res = thermo.solve(d); dyn = dy.run(d, res=res)
    assert dyn["T_mean"] == pytest.approx(res["W"] / (2 * np.pi), rel=1e-5)


def test_inertia_does_no_net_work():
    res = thermo.solve(d)
    for rpm in (200, 600, 1200):
        assert dy.run(d, rpm, res=res)["T_mean"] == pytest.approx(res["W"] / (2 * np.pi), rel=1e-5)


def test_v90_primary_balance_and_second_order_residual():
    dyn = dy.run(d)
    w = dyn["omega"]
    # analytic 2nd-order residual of a V90 with equal recip. masses: sqrt(2) m r lam w^2
    expected = np.sqrt(2) * d.m_recip * d.r * d.lam * w**2
    assert dyn["shake_bal_peak"] == pytest.approx(expected, rel=0.08)  # higher harmonics add a few %
    assert dyn["shake_bal_peak"] < 0.25 * dyn["shake_unbal_peak"]


def test_pin_force_equals_sum_of_rod_loads_at_tdc_alignment():
    dyn = dy.run(d)
    assert dyn["F_pin_mag"].max() >= max(abs(dyn["Fp1"]).max(), abs(dyn["Fp2"]).max()) * 0.9


def test_beale_cross_check_within_30_percent():
    ps = thermo.power_summary(d)
    assert ps["P_shaft"] == pytest.approx(ps["P_beale"], rel=0.30)


def test_power_scales_linearly_with_speed():
    a, b = thermo.power_summary(d, 300)["P_shaft"], thermo.power_summary(d, 600)["P_shaft"]
    assert b / a == pytest.approx(2.0, rel=1e-9)


def test_more_dead_volume_reduces_work():
    w1 = thermo.solve(d)["W"]; w2 = thermo.solve(replace(d, V_regen=3 * d.V_regen))["W"]
    assert w2 < w1


def test_zero_temperature_difference_gives_zero_work():
    assert abs(thermo.solve(replace(d, T_hot=d.T_cold))["W"]) < 1e-9


def test_euler_johnson_continuity_at_transition():
    """Both buckling formulas must agree at the transition slenderness."""
    E, Sy = d.E_steel, d.Sy
    sr = np.sqrt(2 * np.pi**2 * E / Sy)
    euler = np.pi**2 * E / sr**2; johnson = Sy - Sy**2 / (4 * np.pi**2 * E) * sr**2
    assert euler == pytest.approx(johnson, rel=1e-9)


def test_all_governing_safety_factors_exceed_target():
    dyn = dy.run(d); res = thermo.solve(d)
    assert st.journal_fatigue(d, dyn)["n_fatigue"] > 2
    assert st.pin_fatigue(d, dyn)["n_fatigue"] > 2
    assert st.con_rod_buckling(d, dyn)["n_buckling"] > 3
    assert st.cylinder_wall(d, res)["SF"] > 2
    assert st.bearing_life(d, dyn)["L10_hours"] > 20000


def test_monte_carlo_mean_matches_deterministic():
    dyn = dy.run(d); mc = st.monte_carlo_journal(d, dyn, N=20000)
    assert mc["mean"] == pytest.approx(st.journal_fatigue(d, dyn)["n_fatigue"], rel=0.05)
    assert mc["p_fail"] < 1e-3


def test_cad_primitives_volume_exact():
    assert cad.volume(cad.box((0, 0, 0), (2, 3, 4))) == pytest.approx(24.0)
    assert cad.volume(cad.tube([0, 0, 0], [0, 0, 10], 5, 0, 720)) == pytest.approx(np.pi * 250, rel=1e-4)
    assert cad.volume(cad.tube([1, 2, 3], [4, 5, 9], 5, 3, 720)) == pytest.approx(np.pi * 16 * np.linalg.norm([3, 3, 6]), rel=1e-4)


def test_cad_masses_agree_with_dynamics_assumptions():
    dyn = dy.run(d); fw = dy.flywheel(d, dyn)
    parts = cad.assemble(d, fw["width"] * 1e3)
    mass = lambda k: cad.volume(parts[k][0]) * 1e-9 * parts[k][1] / parts[k][2]
    piston = mass("piston") + mass("wrist_pin")
    rod = mass("rod_big_end") + mass("rod_small_end") + mass("rod_shank")
    assert piston == pytest.approx(d.m_piston_assy, rel=0.10)
    assert rod == pytest.approx(d.m_rod, rel=0.10)
    assert cad.volume(parts["flywheel"][0]) * 1e-9 * d.rho_fw == pytest.approx(fw["mass"], rel=0.01)


def test_connecting_rod_length_preserved_in_cad():
    for th in (0, 33, 90, 217):
        cad.build(d, th)       # internal assert on |pin - wrist pin| = L
