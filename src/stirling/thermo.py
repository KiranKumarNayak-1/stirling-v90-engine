"""Schmidt (isothermal) analysis of the alpha-type Stirling cycle.

Two independent implementations are provided and cross-checked in the test-suite:
  1. numerical : integrates  W = oint p dV  over a fine crank-angle grid
                 (can use exact slider-crank motion  -> motion='exact')
  2. closed form: Schmidt's analytic solution for sinusoidal volumes
                 (valid for motion='harmonic')

Volumes (theta measured from expansion-piston TDC, compression piston lags by alpha):
    Ve = Vcle + Vswe/2 (1 - cos theta)
    Vc = Vclc + Vswc/2 (1 - cos(theta - alpha))
"""
from dataclasses import replace
import numpy as np
from . import kinematics as kin
from .params import Design, DEFAULT


def volumes(d: Design, theta, motion="exact"):
    A = d.A_piston
    if motion == "exact":
        Ve = d.V_clear_e + A * kin.s(d.r, d.con_rod, theta)
        Vc = d.V_clear_c + A * kin.s(d.r, d.con_rod, theta - d.alpha)
    else:
        Ve = d.V_clear_e + A * kin.s_harmonic(d.r, theta)
        Vc = d.V_clear_c + A * kin.s_harmonic(d.r, theta - d.alpha)
    return Ve, Vc


def solve(d: Design = DEFAULT, n=7200, motion="exact"):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    Ve, Vc = volumes(d, th, motion)
    S = (Vc / d.T_cold + d.V_cooler / d.T_cold + d.V_regen / d.T_regen
         + d.V_heater / d.T_hot + Ve / d.T_hot)
    inv = 1.0 / S
    mR = d.p_mean / np.mean(inv)            # m*R fixed by the *cycle-mean* pressure
    p = mR * inv
    mass = mR / d.R_gas

    def loop_work(V, pr):
        Vn, pn = np.roll(V, -1), np.roll(pr, -1)
        return float(np.sum(0.5 * (pr + pn) * (Vn - V)))

    We, Wc = loop_work(Ve, p), loop_work(Vc, p)
    return dict(theta=th, Ve=Ve, Vc=Vc, p=p, mass=mass, We=We, Wc=Wc, W=We + Wc,
                p_max=float(p.max()), p_min=float(p.min()), S=S)


def schmidt_closed_form(d: Design = DEFAULT):
    """Analytic Schmidt work per cycle (harmonic motion).  Returns dict."""
    A = d.A_piston
    Vswe = Vswc = d.V_swept
    Tc, Te, Tr = d.T_cold, d.T_hot, d.T_regen
    S0 = (d.V_clear_c / Tc + Vswc / (2 * Tc) + d.V_cooler / Tc + d.V_regen / Tr
          + d.V_heater / Te + d.V_clear_e / Te + Vswe / (2 * Te))
    c1 = -Vswe / (2 * Te) - Vswc / (2 * Tc) * np.cos(d.alpha)
    c2 = -Vswc / (2 * Tc) * np.sin(d.alpha)
    B, phi = np.hypot(c1, c2), np.arctan2(c2, c1)
    delta = B / S0
    k = np.sqrt(1 - delta**2) - 1
    We = np.pi * Vswe * d.p_mean * np.sin(phi) / delta * k
    Wc = np.pi * Vswc * d.p_mean * np.sin(phi - d.alpha) / delta * k
    return dict(delta=delta, phi=phi, We=We, Wc=Wc, W=We + Wc,
                p_max=d.p_mean * (1 + delta) / np.sqrt(1 - delta**2),
                p_min=d.p_mean * (1 - delta) / np.sqrt(1 - delta**2))


def power_summary(d: Design = DEFAULT, rpm=None, res=None):
    """Schmidt power, realistic shaft power and Beale cross-check."""
    rpm = d.rpm if rpm is None else rpm
    res = res or solve(d)
    f = rpm / 60
    P_schmidt = res["W"] * f
    P_shaft = P_schmidt * d.derate * d.eta_mech
    # Beale: P[W] = Bn * p[bar] * f[Hz] * Vswe[cm^3]
    P_beale = d.beale_number * (d.p_mean / 1e5) * f * (d.V_swept * 1e6)
    carnot = 1 - d.T_cold / d.T_hot
    return dict(f=f, P_schmidt=P_schmidt, P_shaft=P_shaft, P_beale=P_beale,
                eta_carnot=carnot, Q_in_ideal=res["We"] * f,
                T_shaft=P_shaft / (2 * np.pi * f))


def sweep_phase_deadvolume(d: Design = DEFAULT, phases=None, dv_scale=None):
    """Cycle work [J] over phase angle and regenerator dead-volume scale."""
    phases = np.arange(40, 151, 5) if phases is None else phases
    dv_scale = np.linspace(0.2, 3.0, 15) if dv_scale is None else dv_scale
    W = np.zeros((len(dv_scale), len(phases)))
    for i, k in enumerate(dv_scale):
        for j, a in enumerate(phases):
            dd = replace(d, phase_deg=float(a), V_regen=d.V_regen * k)
            W[i, j] = solve(dd, n=1440)["W"]
    return phases, dv_scale, W
