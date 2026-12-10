"""Structural checks: crank-pin & journal fatigue (Goodman), rod buckling (Johnson/Euler),
bearing life (ISO 281 basic rating), cylinder pressure boundary, Monte-Carlo reliability."""
import numpy as np
from .params import Design, DEFAULT


def _marin(d: Design, dia):
    Se_prime = 0.5 * d.Sut
    kb = 1.24 * (dia * 1e3) ** -0.107            # Shigley, 2.79-51 mm
    return d.surface_ka * kb * d.reliability_kc * Se_prime


def journal_fatigue(d: Design, dyn, dia=None):
    """Main journal under bending (fully reversed, rotating) + fluctuating torque.
    Modified-Goodman, distortion-energy combination (Shigley eq. 7-5)."""
    dia = d.d_main if dia is None else dia
    F = dyn["F_pin_mag"].max()
    M = 0.5 * F * d.a_bearing_to_web            # worst-case bearing reaction F/2
    Tmax, Tmin = dyn["T_max"], dyn["T_min"]
    Tm, Ta = 0.5 * (Tmax + Tmin), 0.5 * (Tmax - Tmin)
    Se = _marin(d, dia)
    c = 16 / (np.pi * dia**3)
    inv_n = c * (np.sqrt(4 * (d.Kf * M)**2 + 3 * (d.Kfs * Ta)**2) / Se
                 + np.sqrt(3 * (d.Kfs * Tm)**2) / d.Sut)
    # yield (first-cycle, Langer) check with maximum combined stress
    sig = 32 * d.Kf * M / (np.pi * dia**3)
    tau = 16 * d.Kfs * max(abs(Tmax), abs(Tmin)) / (np.pi * dia**3)
    vm = np.sqrt(sig**2 + 3 * tau**2)
    return dict(M=M, Tm=Tm, Ta=Ta, Se=Se, n_fatigue=1 / inv_n, n_yield=d.Sy / vm,
                sigma_vm_max=vm)


def pin_fatigue(d: Design, dyn, dia=None):
    """Crank pin as a simply-supported beam between the webs; load swings 0 -> Fmax."""
    dia = d.d_pin if dia is None else dia
    F = dyn["F_pin_mag"].max()
    M = F * d.l_pin / 4
    sig_max = 32 * d.Kf * M / (np.pi * dia**3)
    sa = sm = 0.5 * sig_max
    Se = _marin(d, dia)
    n = 1 / (sa / Se + sm / d.Sut)
    return dict(M=M, sigma_max=sig_max, Se=Se, n_fatigue=n, n_yield=d.Sy / sig_max)


def con_rod_buckling(d: Design, dyn, dia=None):
    dia = d.rod_d_mid if dia is None else dia
    A, I = np.pi * dia**2 / 4, np.pi * dia**4 / 64
    k = np.sqrt(I / A)
    sr = d.rod_K_end * d.con_rod / k
    sr_crit = np.sqrt(2 * np.pi**2 * d.E_steel / d.Sy)       # Johnson/Euler transition (C=1)
    if sr > sr_crit:
        Pcr, mode = np.pi**2 * d.E_steel * I / (d.rod_K_end * d.con_rod)**2, "Euler"
    else:
        Pcr = A * (d.Sy - (d.Sy**2 / (4 * np.pi**2 * d.E_steel)) * sr**2)
        mode = "Johnson"
    Fmax = dyn["rod_comp_max"]
    return dict(slenderness=sr, transition=sr_crit, mode=mode, Pcr=Pcr, F_max=Fmax,
                n_buckling=Pcr / Fmax, sigma_comp=Fmax / A)


def bearing_life(d: Design, dyn):
    R = 0.5 * dyn["F_pin_mag"]                     # mid-span crank -> equal reactions
    P_eq = float(np.mean(R**3) ** (1 / 3))         # cubic-mean load over one revolution
    L10 = (d.C_bearing / P_eq) ** 3                # million revolutions
    hours = L10 * 1e6 / (60 * dyn["rpm"])
    return dict(P_eq=P_eq, P_peak=float(R.max()), L10_Mrev=L10, L10_hours=hours)


def cylinder_wall(d: Design, res):
    ri = d.bore / 2
    ro = ri + d.wall_t
    dp = res["p_max"] * d.p_test_factor - 1.0e5      # proof pressure, gauge
    hoop_thin = dp * ri / d.wall_t
    hoop_lame = dp * (ro**2 + ri**2) / (ro**2 - ri**2)
    return dict(dp=dp, hoop_thin=hoop_thin, hoop_lame=hoop_lame,
                SF=d.S_allow_hot / hoop_lame)


def monte_carlo_journal(d: Design, dyn, N=50_000, seed=7):
    """Propagate scatter in strength, load and geometry through the Goodman journal check."""
    rng = np.random.default_rng(seed)
    base = journal_fatigue(d, dyn)
    Se = base["Se"] * rng.lognormal(0, 0.08, N)
    Sut = d.Sut * rng.normal(1, 0.04, N)
    load = rng.normal(1, 0.10, N)                  # pressure / charge variation
    Kf = d.Kf * rng.normal(1, 0.05, N)
    dia = d.d_main + rng.normal(0, 0.02e-3, N)     # +-0.02 mm 1-sigma
    c = 16 / (np.pi * dia**3)
    M, Ta, Tm = base["M"] * load, base["Ta"] * load, base["Tm"] * load
    inv_n = c * (np.sqrt(4 * (Kf * M)**2 + 3 * (d.Kfs * Ta)**2) / Se
                 + np.sqrt(3 * (d.Kfs * Tm)**2) / Sut)
    n = 1 / inv_n
    return dict(n=n, mean=float(n.mean()), std=float(n.std()),
                p_fail=float(np.mean(n < 1.0)), p5=float(np.percentile(n, 5)))
