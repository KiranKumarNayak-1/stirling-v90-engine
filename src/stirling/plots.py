import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from . import kinematics as kin

plt.rcParams.update({"figure.dpi": 130, "font.size": 9, "axes.grid": True, "grid.alpha": .3,
                     "axes.spines.top": False, "axes.spines.right": False})
deg = np.degrees


def fig_thermo(res, out):
    th = deg(res["theta"])
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    ax[0].plot(th, res["Ve"] * 1e6, label="Expansion $V_e$"); ax[0].plot(th, res["Vc"] * 1e6, label="Compression $V_c$")
    ax[0].plot(th, (res["Ve"] + res["Vc"]) * 1e6, "k--", lw=1, label="$V_e+V_c$")
    ax[0].set(xlabel="Crank angle [deg]", ylabel="Volume [cm³]", title="Working-space volumes"); ax[0].legend(fontsize=7)
    ax[1].plot(th, res["p"] / 1e5, "C3"); ax[1].set(xlabel="Crank angle [deg]", ylabel="Pressure [bar]", title="Cycle pressure (Schmidt)")
    V = res["Ve"] + res["Vc"]
    ax[2].plot(res["Ve"] * 1e6, res["p"] / 1e5, label="expansion"); ax[2].plot(res["Vc"] * 1e6, res["p"] / 1e5, label="compression")
    ax[2].set(xlabel="Volume [cm³]", ylabel="Pressure [bar]", title=f"p–V loops: W = {res['W']:.1f} J/cycle"); ax[2].legend(fontsize=7)
    for a in ax: a.set_xlim(*(a.get_xlim() if a is ax[2] else (0, 360)))
    fig.tight_layout(); fig.savefig(out); plt.close(fig)


def fig_forces(dyn, out):
    th = deg(dyn["theta"]); fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    ax[0].plot(th, dyn["Fgas1"], label="gas (net of crankcase)"); ax[0].plot(th, dyn["Finertia1"], label="inertia")
    ax[0].plot(th, dyn["Fp1"], "k", label="axial piston load $F_p$")
    ax[0].set(xlabel="Crank angle [deg]", ylabel="Force [N]", title="Expansion cylinder forces"); ax[0].legend(fontsize=7)
    ax[1].plot(th, dyn["F_pin_mag"], "C2"); ax[1].set(xlabel="Crank angle [deg]", ylabel="|F| [N]",
        title=f"Resultant crank-pin load (max {dyn['F_pin_mag'].max():.0f} N)")
    for a in ax: a.set_xlim(0, 360)
    fig.tight_layout(); fig.savefig(out); plt.close(fig)


def fig_torque(dyn, fw, out):
    th = deg(dyn["theta"]); fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    ax[0].plot(th, dyn["T"], label="instantaneous"); ax[0].axhline(dyn["T_mean"], color="r", ls="--", label=f"mean = {dyn['T_mean']:.2f} N·m")
    ax[0].set(xlabel="Crank angle [deg]", ylabel="Torque [N·m]", title="Engine torque (2 cylinders)"); ax[0].legend(fontsize=7)
    ax[1].plot(th, dyn["dE_curve"], "C1"); ax[1].set(xlabel="Crank angle [deg]", ylabel="Energy above minimum [J]",
        title=f"Flywheel energy swing ΔE = {dyn['dE']:.1f} J → {fw['mass']:.1f} kg wheel")
    for a in ax: a.set_xlim(0, 360)
    fig.tight_layout(); fig.savefig(out); plt.close(fig)


def fig_shaking(dyn, out):
    fig, ax = plt.subplots(1, 2, figsize=(9, 4))
    for key, c, lab in (("shake_unbalanced", "C3", "no counterweight"), ("shake_balanced", "C0", "with counterweight")):
        s = dyn[key]; ax[0].plot(s[:, 0], s[:, 1], c, label=lab)
    ax[0].set_aspect("equal"); ax[0].set(xlabel="$F_x$ [N]", ylabel="$F_y$ [N]", title="Shaking-force locus"); ax[0].legend(fontsize=7)
    th = deg(dyn["theta"])
    ax[1].plot(th, np.hypot(*dyn["shake_unbalanced"].T), "C3"); ax[1].plot(th, np.hypot(*dyn["shake_balanced"].T), "C0")
    ax[1].set(xlabel="Crank angle [deg]", ylabel="|F_shake| [N]", title="Magnitude"); ax[1].set_xlim(0, 360)
    fig.tight_layout(); fig.savefig(out); plt.close(fig)


def fig_speed(rows, d, out):
    rpm = [r["rpm"] for r in rows]; fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    ax[0].plot(rpm, [r["P_schmidt"] for r in rows], "C7--", label="Schmidt (ideal)")
    ax[0].plot(rpm, [r["P_shaft"] for r in rows], "C0", label=f"shaft (×{d.derate}×{d.eta_mech})")
    ax[0].plot(rpm, [d.beale_number * d.p_mean / 1e5 * r / 60 * d.V_swept * 1e6 for r in rpm], "C2:", label="Beale estimate")
    ax[0].set(xlabel="Speed [rpm]", ylabel="Power [W]", title="Power vs speed"); ax[0].legend(fontsize=7)
    ax[1].plot(rpm, [r["shake_unbal"] for r in rows], "C3", label="unbalanced"); ax[1].plot(rpm, [r["shake_bal"] for r in rows], "C0", label="balanced")
    ax[1].set(xlabel="Speed [rpm]", ylabel="Peak shaking force [N]", title="Vibration vs speed"); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(out); plt.close(fig)


def fig_heatmap(ph, dv, W, d, out):
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    im = ax.pcolormesh(ph, dv * d.V_regen * 1e6, W, shading="auto", cmap="viridis")
    fig.colorbar(im, label="Cycle work [J]")
    i, j = np.unravel_index(W.argmax(), W.shape)
    ax.plot(ph[j], dv[i] * d.V_regen * 1e6, "r*", ms=12, label=f"max {W[i,j]:.1f} J @ {ph[j]}°")
    ax.plot(d.phase_deg, d.V_regen * 1e6, "wo", mfc="none", ms=9, label="design point")
    ax.set(xlabel="Phase angle α [deg]", ylabel="Regenerator dead volume [cm³]", title="Design-space exploration"); ax.grid(False); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(out); plt.close(fig)


def fig_mc(mc, out):
    fig, ax = plt.subplots(figsize=(6, 3.6)); ax.hist(mc["n"], bins=80, color="C0", alpha=.8)
    ax.axvline(1, color="r", ls="--", label="n = 1 (failure)"); ax.axvline(mc["p5"], color="k", ls=":", label=f"5th pct = {mc['p5']:.2f}")
    ax.set(xlabel="Fatigue safety factor n", ylabel="Count", title=f"Monte-Carlo ({len(mc['n']):,} samples): P(fail) = {mc['p_fail']:.1e}"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(out); plt.close(fig)


def fig_safety(sf, out):
    names = list(sf); vals = [sf[k] for k in names]
    fig, ax = plt.subplots(figsize=(7, 3.4)); b = ax.barh(names, vals, color=["C3" if v < 3 else "C0" for v in vals])
    ax.set_xscale("log"); ax.axvline(1, color="k", lw=1); ax.axvline(2, color="C1", ls="--", lw=1, label="n = 2 target")
    for r, v in zip(b, vals): ax.text(v * 1.08, r.get_y() + r.get_height() / 2, f"{v:.1f}", va="center", fontsize=8)
    ax.set(xlabel="Safety factor (log scale)", title="Safety factors - lowest = governing"); ax.legend(fontsize=7); ax.invert_yaxis()
    fig.tight_layout(); fig.savefig(out); plt.close(fig)


def _subdivide(tr, maxedge=30.0, it=5):
    for _ in range(it):
        e = np.stack([np.linalg.norm(tr[:, 1] - tr[:, 0], axis=1), np.linalg.norm(tr[:, 2] - tr[:, 1], axis=1),
                      np.linalg.norm(tr[:, 0] - tr[:, 2], axis=1)], 1).max(1)
        big = e > maxedge
        if not big.any(): break
        t = tr[big]; a, b, c = t[:, 0], t[:, 1], t[:, 2]; ab, bc, ca = (a + b) / 2, (b + c) / 2, (c + a) / 2
        new = np.concatenate([np.stack(x, 1) for x in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))])
        tr = np.concatenate([tr[~big], new])
    return tr


def render_assembly(merged, out, cam=(0.55, 0.38, -0.75), size=(2200, 1500), hide=("end_plate_front",)):
    """Tiny software renderer: back-face culling + global painter's sort + Lambert shading."""
    from matplotlib.collections import PolyCollection
    cols = {"cylinder": "#9aa5b1", "cylinder_head": "#c0392b", "piston": "#e5e7eb", "flywheel": "#4b5563", "counterweight": "#111827",
            "cooling_fin": "#60a5fa", "regenerator_can": "#f59e0b", "base_plate": "#d1d5db", "end_plate_rear": "#cbd5e1", "end_plate_front": "#cbd5e1",
            "heater_pipe": "#ef4444", "transfer_pipe": "#f97316", "cooler_pipe": "#3b82f6", "bearing": "#6b7280",
            "crank_pin": "#1f2937", "crank_web": "#374151", "main_journal_L": "#6b7280", "main_journal_R": "#6b7280",
            "rod_big_end": "#16a34a", "rod_small_end": "#16a34a", "rod_shank": "#22c55e", "wrist_pin": "#111827"}
    c = np.array(cam, float); c /= np.linalg.norm(c); f = -c
    right = np.cross(f, [0, 1, 0]); right /= np.linalg.norm(right); up = np.cross(right, f)
    light = c * 0.6 + up * 0.5 + right * -0.3; light /= np.linalg.norm(light)
    polys, depth, colors = [], [], []
    for name, (tr, _, _) in merged.items():
        if name in hide: continue
        tr = _subdivide(tr)
        n = np.cross(tr[:, 1] - tr[:, 0], tr[:, 2] - tr[:, 0]); n /= (np.linalg.norm(n, axis=1, keepdims=True) + 1e-12)
        vis = (n @ f) < 0
        base = np.array(matplotlib.colors.to_rgb(cols.get(name, "#8b9aa8")))
        sh = 0.35 + 0.65 * np.clip(n @ light, 0, 1)
        t = tr[vis]; xy = np.stack([t @ right, t @ up], axis=2)          # (m,3,2)
        polys.append(xy); depth.append((t @ f).mean(axis=1)); colors.append(np.clip(base[None] * sh[vis][:, None], 0, 1))
    P, D, C = np.concatenate(polys), np.concatenate(depth), np.concatenate(colors)
    o = np.argsort(-D)                       # far first
    fig = plt.figure(figsize=(size[0] / 200, size[1] / 200), dpi=200); ax = fig.add_axes([0, 0, 1, 1])
    ax.add_collection(PolyCollection(P[o], facecolors=C[o], edgecolors=C[o], linewidths=0.25))
    ax.set_xlim(P[..., 0].min() - 10, P[..., 0].max() + 10); ax.set_ylim(P[..., 1].min() - 10, P[..., 1].max() + 10)
    ax.set_aspect("equal"); ax.axis("off"); fig.savefig(out, facecolor="white"); plt.close(fig)


def animate(d, res, dyn, out, frames=90):
    r, L, al = d.r * 1e3, d.con_rod * 1e3, d.alpha
    fig = plt.figure(figsize=(12, 4.2)); gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1, 1])
    a0 = fig.add_subplot(gs[0]); a1 = fig.add_subplot(gs[1]); a2 = fig.add_subplot(gs[2])
    a0.set_aspect("equal"); a0.set_xlim(-60, 190); a0.set_ylim(-60, 190); a0.axis("off"); a0.set_title("V90 mechanism (crank axis at origin)")
    a1.plot(res["Ve"] * 1e6, res["p"] / 1e5, "C0", lw=.8, alpha=.5); a1.plot(res["Vc"] * 1e6, res["p"] / 1e5, "C1", lw=.8, alpha=.5)
    a1.set(xlabel="Volume [cm³]", ylabel="p [bar]", title="p–V (blue: exp., orange: comp.)")
    a2.plot(np.degrees(dyn["theta"]), dyn["T"], "C2"); a2.set(xlabel="Crank angle [deg]", ylabel="Torque [N·m]", title="Torque"); a2.set_xlim(0, 360)
    idx = np.linspace(0, len(res["theta"]) - 1, frames).astype(int)
    pe, = a1.plot([], [], "o", c="C0"); pc, = a1.plot([], [], "o", c="C1"); pt, = a2.plot([], [], "ro")
    for k in range(2):
        a0.plot([0, [0, 1][k] * 180 * 1 if False else 0], [0, 0], alpha=0)
    cyl = [np.array([0, 1.0]), np.array([np.sin(al), np.cos(al)])]
    bodies = []
    for k in range(2):
        n = np.array([cyl[k][1], -cyl[k][0]]) * d.bore * 500
        s0, s1 = cyl[k] * 62, cyl[k] * (r + L + 15 + 5)
        a0.plot(*zip(s0 + n, s1 + n), "k", lw=1.2); a0.plot(*zip(s0 - n, s1 - n), "k", lw=1.2)
    crank, = a0.plot([], [], "k-", lw=3); rods = [a0.plot([], [], "C%d-" % c, lw=2.5)[0] for c in (0, 1)]
    pist = [a0.plot([], [], "C%d-" % c, lw=7, solid_capstyle="butt")[0] for c in (0, 1)]
    def upd(f):
        i = idx[f]; th = res["theta"][i]; pin = r * np.array([np.sin(th), np.cos(th)])
        crank.set_data([0, pin[0]], [0, pin[1]])
        for k in range(2):
            psi = th - (0 if k == 0 else al); y = r * np.cos(psi) + np.sqrt(L**2 - (r * np.sin(psi))**2); wp = cyl[k] * y
            rods[k].set_data([pin[0], wp[0]], [pin[1], wp[1]])
            nn = np.array([cyl[k][1], -cyl[k][0]]) * d.bore * 500
            c = cyl[k] * (y + 15); pist[k].set_data([c[0] - nn[0] * .98, c[0] + nn[0] * .98], [c[1] - nn[1] * .98, c[1] + nn[1] * .98])
        pe.set_data([res["Ve"][i] * 1e6], [res["p"][i] / 1e5]); pc.set_data([res["Vc"][i] * 1e6], [res["p"][i] / 1e5])
        pt.set_data([np.degrees(th)], [dyn["T"][i]]); return []
    FuncAnimation(fig, upd, frames=frames, blit=False).save(out, writer=PillowWriter(fps=24)); plt.close(fig)
