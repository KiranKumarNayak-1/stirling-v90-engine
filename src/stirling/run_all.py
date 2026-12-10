"""Reproduce every number, figure, CAD file and the animation:  python -m stirling.run_all"""
import json, sys
from pathlib import Path
import numpy as np
from . import thermo, dynamics as dy, structural as st, cad, plots
from .params import DEFAULT as d

ROOT = Path(__file__).resolve().parents[2]
RES, FIG = ROOT / "results", ROOT / "results" / "figures"


def main(fast=False):
    FIG.mkdir(parents=True, exist_ok=True)
    res = thermo.solve(d); cf = thermo.schmidt_closed_form(d)
    dyn = dy.run(d, res=res); fw = dy.flywheel(d, dyn)
    ps = thermo.power_summary(d, res=res)
    jr, pn = st.journal_fatigue(d, dyn), st.pin_fatigue(d, dyn)
    rod, brg, cyl = st.con_rod_buckling(d, dyn), st.bearing_life(d, dyn), st.cylinder_wall(d, res)
    mc = st.monte_carlo_journal(d, dyn)
    rows = dy.speed_sweep(d)
    sf = {"Main journal (fatigue)": jr["n_fatigue"], "Main journal (yield)": jr["n_yield"], "Crank pin (fatigue)": pn["n_fatigue"],
          "Con-rod (buckling)": rod["n_buckling"], "Cylinder wall (hoop)": cyl["SF"], "Flywheel (burst)": fw["SF_burst"]}

    f = lambda x: float(x)
    summary = dict(
        thermo=dict(W_cycle_J=f(res["W"]), W_exp_J=f(res["We"]), W_comp_J=f(res["Wc"]), p_max_bar=f(res["p_max"] / 1e5),
                    p_min_bar=f(res["p_min"] / 1e5), gas_mass_g=f(res["mass"] * 1e3), closed_form_W_harmonic_J=f(cf["W"]),
                    carnot_eff=ps["eta_carnot"]),
        power={k: f(v) for k, v in ps.items()},
        dynamics=dict(T_mean=f(dyn["T_mean"]), T_max=f(dyn["T_max"]), T_min=f(dyn["T_min"]), F_pin_max_N=f(dyn["F_pin_mag"].max()),
                      rod_comp_max_N=f(dyn["rod_comp_max"]), shake_unbalanced_N=f(dyn["shake_unbal_peak"]),
                      shake_balanced_N=f(dyn["shake_bal_peak"]), counterweight_mass_kg=f(dyn["m_cw"]), dE_J=f(dyn["dE"])),
        flywheel={k: f(v) for k, v in fw.items()},
        journal={k: f(v) for k, v in jr.items()}, pin={k: f(v) for k, v in pn.items()},
        rod={k: (v if isinstance(v, str) else f(v)) for k, v in rod.items()},
        bearing={k: f(v) for k, v in brg.items()}, cylinder={k: f(v) for k, v in cyl.items()},
        monte_carlo=dict(mean_n=mc["mean"], std_n=mc["std"], p5_n=mc["p5"], p_fail=mc["p_fail"]),
        safety_factors={k: f(v) for k, v in sf.items()})
    (RES / "summary.json").write_text(json.dumps(summary, indent=2))
    with open(RES / "speed_sweep.csv", "w") as fh:
        fh.write("rpm,P_shaft_W,P_schmidt_W,T_peak_Nm,F_pin_max_N,shake_unbal_N,shake_bal_N\n")
        for r in rows:
            fh.write(f"{r['rpm']:.0f},{r['P_shaft']:.1f},{r['P_schmidt']:.1f},{r['T_peak']:.2f},{r['F_pin_max']:.0f},{r['shake_unbal']:.1f},{r['shake_bal']:.1f}\n")

    plots.fig_thermo(res, FIG / "01_thermo.png"); plots.fig_forces(dyn, FIG / "02_forces.png")
    plots.fig_torque(dyn, fw, FIG / "03_torque_flywheel.png"); plots.fig_shaking(dyn, FIG / "04_balancing.png")
    plots.fig_speed(rows, d, FIG / "05_speed_sweep.png"); plots.fig_mc(mc, FIG / "07_monte_carlo.png")
    plots.fig_safety(sf, FIG / "08_safety_factors.png")
    ph, dv, W = thermo.sweep_phase_deadvolume(d); plots.fig_heatmap(ph, dv, W, d, FIG / "06_design_space.png")
    i, j = np.unravel_index(W.argmax(), W.shape)
    row = int(np.argmin(abs(dv - 1.0))); jp = int(np.argmax(W[row]))
    summary["phase_only"] = dict(best_phase_deg=float(ph[jp]), W_best=float(W[row, jp]), W_at_90=float(W[row, int(np.argmin(abs(ph - 90)))]))
    summary["design_space"] = dict(best_phase_deg=float(ph[j]), best_dead_volume_scale=float(dv[i]), best_W=float(W[i, j]), design_W=float(res["W"]))
    report, merged = cad.export(d, fw["width"] * 1e3, ROOT / "cad")
    (RES / "cad_mass_check.json").write_text(json.dumps(report, indent=2))
    plots.render_assembly(merged, FIG / "00_assembly_render.png", cam=(0.5, 0.45, -0.75))
    if not fast:
        plots.animate(d, res, dyn, FIG / "engine_animation.gif")
    (RES / "summary.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    s = main(fast="--fast" in sys.argv)
    print(json.dumps(s, indent=2))
