"""Slider-crank dynamics of the V90 engine: forces, torque, shaking force, flywheel.

Frame: crank axis = z.  Cylinder 1 axis = +y (expansion), cylinder 2 axis =
(sin a, cos a) (compression, a = V-angle = phase angle).  theta = crank angle from
cylinder-1 TDC, pin position = r (sin theta, cos theta).

Sign convention: F_p = force the rod transmits along the cylinder axis TOWARD the crank
    F_p = (p - p_crankcase) A - m_recip * d2s/dt2
Pressurised crankcase (= p_mean) is assumed, as is common in alpha Stirling engines.
Torque = F_p * ds/dpsi  (virtual work) - verified against thermodynamic work in tests.
"""
import numpy as np
from . import kinematics as kin
from . import thermo
from .params import Design, DEFAULT


def run(d: Design = DEFAULT, rpm=None, n=7200, res=None):
    rpm = d.rpm if rpm is None else rpm
    w = 2 * np.pi * rpm / 60
    res = res or thermo.solve(d, n=n)
    th, p = res["theta"], res["p"]
    r, L, A = d.r, d.con_rod, d.A_piston
    psi = [th, th - d.alpha]
    axis = [np.array([0.0, 1.0]), np.array([np.sin(d.alpha), np.cos(d.alpha)])]
    perp = [np.array([1.0, 0.0]), np.array([np.cos(d.alpha), -np.sin(d.alpha)])]

    F_gas = (p - d.p_mean) * A                       # same pressure in both spaces
    out = dict(theta=th, p=p, rpm=rpm, omega=w)
    T_tot = np.zeros_like(th)
    pin = np.zeros((len(th), 2))
    shake_recip = np.zeros((len(th), 2))
    rod_comp = []
    for k in range(2):
        a_acc = w**2 * kin.d2s(r, L, psi[k])         # d2s/dt^2
        F_inertia = -d.m_recip * a_acc
        Fp = F_gas + F_inertia
        T_k = Fp * kin.ds(r, L, psi[k])
        phi = kin.rod_angle(r, L, psi[k])
        # pin force in cylinder-local frame (x_loc = lateral, y_loc = along axis outward)
        loc_x, loc_y = Fp * np.tan(phi), -Fp
        pin += np.outer(loc_x, perp[k]) + np.outer(loc_y, axis[k])
        shake_recip += np.outer(d.m_recip * a_acc, axis[k])   # frame force = +m*s''*u
        rod_comp.append(Fp / np.cos(phi))
        out[f"Fp{k+1}"], out[f"T{k+1}"] = Fp, T_k
        out[f"Fgas{k+1}"] = F_gas
        out[f"Finertia{k+1}"] = F_inertia
        out[f"Frod{k+1}"] = Fp / np.cos(phi)
        T_tot += T_k

    # rotating masses at the crank pin (big-end share of both rods + crank effective)
    m_rot = 2 * d.m_rot_rod + d.m_crank_eff
    u_pin = np.stack([np.sin(th), np.cos(th)], axis=1)
    pin_rot = 2 * d.m_rot_rod * d.r * w**2 * u_pin     # rod big-end centrifugal on the pin
    F_pin_tot = pin + pin_rot                           # load transmitted to the crank pin
    # counterweight: cancel primary (recip + rotating) completely
    m_cw = (m_rot + d.m_recip) * d.r / d.r_cw
    shake_rot = m_rot * d.r * w**2 * u_pin
    shake_cw = -m_cw * d.r_cw * w**2 * u_pin
    shake_unbal = shake_recip + shake_rot
    shake_bal = shake_unbal + shake_cw

    Tm = float(T_tot.mean())
    dE_cum = np.cumsum(T_tot - Tm) * (th[1] - th[0])
    dE = float(dE_cum.max() - dE_cum.min())
    out.update(T=T_tot, T_mean=Tm, T_max=float(T_tot.max()), T_min=float(T_tot.min()),
               F_pin=F_pin_tot, F_pin_mag=np.hypot(*F_pin_tot.T),
               shake_unbalanced=shake_unbal, shake_balanced=shake_bal,
               m_cw=m_cw, dE=dE, dE_curve=dE_cum - dE_cum.min())
    out["rod_comp_max"] = float(max(c.max() for c in rod_comp))
    out["shake_unbal_peak"] = float(np.hypot(*shake_unbal.T).max())
    out["shake_bal_peak"] = float(np.hypot(*shake_bal.T).max())
    return out


def flywheel(d: Design, dyn):
    """Size a solid grey-iron disc and check burst margin."""
    w = dyn["omega"]
    I_req = dyn["dE"] / (d.Cs * w**2)
    Ro, Ri = d.fw_D_out / 2, d.d_main / 2
    b = 2 * I_req / (d.rho_fw * np.pi * (Ro**4 - Ri**4))
    mass = d.rho_fw * np.pi * (Ro**2 - Ri**2) * b
    nu = 0.26
    w_os = w * d.overspeed
    sigma = (3 + nu) / 8 * d.rho_fw * w_os**2 * Ro**2
    return dict(I_req=I_req, width=b, mass=mass, tip_speed=w_os * Ro, sigma_os=sigma,
                SF_burst=d.Su_fw / sigma, dE=dyn["dE"])


def speed_sweep(d: Design = DEFAULT, rpms=None):
    rpms = np.linspace(*d.rpm_range, 11) if rpms is None else rpms
    res = thermo.solve(d)
    rows = []
    for rpm in rpms:
        dyn = run(d, rpm, res=res)
        ps = thermo.power_summary(d, rpm, res)
        rows.append(dict(rpm=float(rpm), P_shaft=ps["P_shaft"], P_schmidt=ps["P_schmidt"],
                         T_peak=dyn["T_max"], F_pin_max=float(dyn["F_pin_mag"].max()),
                         shake_unbal=dyn["shake_unbal_peak"],
                         shake_bal=dyn["shake_bal_peak"]))
    return rows
