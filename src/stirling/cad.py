"""Parametric 3-D model -> binary STL (millimetres), written without any CAD kernel.

Every dimension comes from `params.Design`, so changing bore/stroke/rod length re-generates
a consistent model.  Meshes are watertight; volumes are computed with the divergence theorem
and compared with the masses assumed in the dynamics model (see results/cad_mass_check.json).
GitHub renders the .stl files directly in the browser.
"""
import numpy as np
from pathlib import Path
from . import kinematics as kin
from .params import Design, DEFAULT

MM = 1e3


# ---------------------------------------------------------------- mesh primitives
def _basis(w):
    w = np.asarray(w, float); w = w / np.linalg.norm(w)
    a = np.array([1.0, 0, 0]) if abs(w[0]) < 0.9 else np.array([0, 1.0, 0])
    u = np.cross(w, a); u /= np.linalg.norm(u)
    v = np.cross(w, u)
    return u, v, w


def tube(p0, p1, ro, ri=0.0, n=48):
    """Hollow (ri>0) or solid cylinder from p0 to p1, outward-facing normals."""
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    h = np.linalg.norm(p1 - p0)
    u, v, w = _basis(p1 - p0)
    a = np.linspace(0, 2 * np.pi, n, endpoint=False)
    ring = lambda r, z: p0 + z * w + r * (np.outer(np.cos(a), u) + np.outer(np.sin(a), v))
    tris = []
    def side(r, z0, z1, flip):
        b, t = ring(r, z0), ring(r, z1)
        b2, t2 = np.roll(b, -1, 0), np.roll(t, -1, 0)
        for i in range(n):
            q = [(b[i], b2[i], t2[i]), (b[i], t2[i], t[i])]
            tris.extend([(x[0], x[2], x[1]) if flip else x for x in q])
    def cap(z, up):
        o = ring(ro, z); o2 = np.roll(o, -1, 0)
        if ri > 0:
            ii = ring(ri, z); ii2 = np.roll(ii, -1, 0)
            for i in range(n):
                q = [(o[i], o2[i], ii2[i]), (o[i], ii2[i], ii[i])]
                tris.extend(q if up else [(x[0], x[2], x[1]) for x in q])
        else:
            c = p0 + z * w
            for i in range(n):
                q = (c, o[i], o2[i])
                tris.append(q if up else (q[0], q[2], q[1]))
    side(ro, 0, h, False)
    if ri > 0:
        side(ri, 0, h, True)
    cap(h, True); cap(0, False)
    return np.array(tris)


def prism(poly, z0, z1):
    """Extrude a convex CCW polygon (k,2) along z."""
    poly = np.asarray(poly, float); k = len(poly); c = poly.mean(0)
    B = np.c_[poly, np.full(k, z0)]; T = np.c_[poly, np.full(k, z1)]
    cb, ct = np.array([*c, z0]), np.array([*c, z1])
    tris = []
    for i in range(k):
        j = (i + 1) % k
        tris += [(B[i], B[j], T[j]), (B[i], T[j], T[i]), (ct, T[i], T[j]), (cb, B[j], B[i])]
    return np.array(tris)


def box(c, size):
    cx, cy, cz = c; sx, sy, sz = (s / 2 for s in size)
    rect = [(cx - sx, cy - sy), (cx + sx, cy - sy), (cx + sx, cy + sy), (cx - sx, cy + sy)]
    return prism(rect, cz - sz, cz + sz)


def sector(R, a0, a1, z0, z1, m=24):
    ang = np.linspace(a0, a1, m)
    poly = np.vstack([[0, 0], np.c_[R * np.cos(ang), R * np.sin(ang)]])
    return prism(poly, z0, z1)


def volume(tris):
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    return float(np.sum(np.einsum("ij,ij->i", a, np.cross(b, c))) / 6.0)


def write_stl(path, tris, name="part"):
    tris = np.asarray(tris, np.float32)
    nrm = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    ln = np.linalg.norm(nrm, axis=1, keepdims=True); ln[ln == 0] = 1
    dt = np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
    arr = np.zeros(len(tris), dt); arr["n"] = nrm / ln; arr["v"] = tris
    with open(path, "wb") as f:
        f.write(name.encode()[:79].ljust(80, b" ")); f.write(np.uint32(len(tris)).tobytes())
        f.write(arr.tobytes())


# ---------------------------------------------------------------- engine assembly
def build(d: Design = DEFAULT, theta_deg=50.0, n=48):
    """Return dict part_name -> (triangles[mm], density kg/m3, count)."""
    th = np.radians(theta_deg)
    r, L, al = d.r * MM, d.con_rod * MM, d.alpha
    Rb = d.bore * MM / 2
    zc = [10.0, -10.0]                                       # cylinder planes (z)
    axis = [np.array([0, 1.0]), np.array([np.sin(al), np.cos(al)])]
    perp = [np.array([1.0, 0.0]), np.array([np.cos(al), -np.sin(al)])]  # lateral (unused, kept for clarity)
    psi = [th, th - al]
    pin_xy = r * np.array([np.sin(th), np.cos(th)])
    P3 = lambda xy, z: np.array([xy[0], xy[1], z])

    parts = {}
    def add(name, tris, rho):
        parts.setdefault(name, [[], rho])[0].append(tris)

    # crank-axis components -------------------------------------------------
    rj, rp = d.d_main * MM / 2, d.d_pin * MM / 2
    add("crank_pin", tube(P3(pin_xy, -18), P3(pin_xy, 18), rp, 0, n), 7850)
    for s in (-1, 1):
        add("crank_web", tube([0, 0, s * 26 - 4], [0, 0, s * 26 + 4], 30, 0, n), 7850)
    add("main_journal_L", tube([0, 0, -92], [0, 0, -30], rj, 0, n), 7850)
    add("main_journal_R", tube([0, 0, 30], [0, 0, 106], rj, 0, n), 7850)
    # counterweights: pie sectors opposite to the pin, thickness from  m_cw * r_cw
    m_cw = (2 * d.m_rot_rod + d.m_crank_eff + d.m_recip) * d.r / d.r_cw
    R_cw, half = 80.0, np.radians(60)
    r_cg = 2 * R_cw * np.sin(half) / (3 * half)                          # mm
    area = 0.5 * R_cw**2 * 2 * half                                      # mm^2
    t_cw = (m_cw * d.r_cw * MM) / (2 * 7850e-9 * area * r_cg)            # mm  (kg*mm = rho*A*t*cg)
    ang_pin = np.arctan2(pin_xy[1], pin_xy[0])                           # pin direction in xy
    a0 = ang_pin + np.pi - half
    for s in (-1, 1):
        zc0 = s * 26 + s * 4
        add("counterweight", sector(R_cw, a0, a0 + 2 * half, min(zc0, zc0 + s * t_cw), max(zc0, zc0 + s * t_cw)), 7850)

    # cylinders, pistons, rods ---------------------------------------------
    y_tdc_crown = r + L + 15.0
    head_face = y_tdc_crown + d.V_clear_e / d.A_piston * MM
    ang_cyl = [0.0, al]
    for k in range(2):
        a = axis[k]; z = zc[k]
        ak = P3(a, 0)
        pos = lambda dist: P3(a * dist, z)
        wall = d.wall_t * MM
        add("cylinder", tube(pos(62), pos(head_face), Rb + wall, Rb, n), 8000)
        add("cylinder_head", tube(pos(head_face), pos(head_face + (14 if k == 0 else 8)), Rb + wall, 0, n), 8000)
        ypin = r * np.cos(psi[k]) + np.sqrt(L**2 - (r * np.sin(psi[k]))**2)   # wrist-pin distance
        add("piston", tube(pos(ypin - 15), pos(ypin + 15), Rb - 0.3, 0, n), 2700)
        add("wrist_pin", tube(P3(a * ypin, z - 12), P3(a * ypin, z + 12), 5, 0, n), 7850)
        # connecting rod
        wp = a * ypin
        dirv = (wp - pin_xy); dirv /= np.linalg.norm(dirv)
        assert abs(np.linalg.norm(wp - pin_xy) - L) < 1e-6
        be = P3(pin_xy, z); se = P3(wp, z)
        add("rod_big_end", tube(be + [0, 0, -6], be + [0, 0, 6], rp + 6, rp + 0.2, n), 7850)
        add("rod_small_end", tube(se + [0, 0, -6], se + [0, 0, 6], 9, 5.2, n), 7850)
        sh0, sh1 = be + P3(dirv, 0) * (rp + 5), se - P3(dirv, 0) * 8
        add("rod_shank", tube(sh0, sh1, d.rod_d_mid * MM / 2, 0, n), 7850)
    # cooling fins on the compression cylinder
    a = axis[1]
    for i in range(12):
        dist = 80 + i * 4.8
        add("cooling_fin", tube(P3(a * dist, zc[1]), P3(a * (dist + 1.5), zc[1]), 47, Rb + d.wall_t * MM, n), 2700)
    # regenerator loop (heater -> regenerator -> cooler) -------------------
    e1 = P3(axis[0] * (head_face + 14), zc[0]); c1 = P3(axis[0] * 200, zc[0])
    c2 = P3(axis[1] * 200, zc[1]);                e2 = P3(axis[1] * (head_face + 8), zc[1])
    add("heater_pipe", tube(e1, c1, 10, 7.5, n), 8000)
    add("transfer_pipe", tube(c1, c2, 10, 7.5, n), 8000)
    add("cooler_pipe", tube(c2, e2, 10, 7.5, n), 8000)
    dvec = c2 - c1
    add("regenerator_can", tube(c1 + 0.36 * dvec, c1 + 0.64 * dvec, 17, 0, n), 8000)
    # end plates, bearings, base --------------------------------------------
    for s in (-1, 1):
        add("end_plate_front" if s < 0 else "end_plate_rear", tube([0, 0, s * 78 - 4], [0, 0, s * 78 + 4], 90, 14, n), 2700)
        add("bearing", tube([0, 0, s * 66 - 7.5], [0, 0, s * 66 + 7.5], 26, rj, n), 7850)
    add("base_plate", box((80, -95, 0), (380, 10, 164)), 2700)
    # flywheel (width from dynamics, injected by caller via d.__dict__ not possible -> arg)
    return parts


def flywheel_mesh(d: Design, width_mm, n=96):
    return tube([0, 0, 90], [0, 0, 90 + width_mm], d.fw_D_out * MM / 2, d.d_main * MM / 2, n)


def assemble(d: Design, fw_width_mm, theta_deg=50.0, n=48):
    parts = build(d, theta_deg, n)
    parts["flywheel"] = [[flywheel_mesh(d, fw_width_mm)], d.rho_fw]
    merged = {k: (np.concatenate(v[0]), v[1], len(v[0])) for k, v in parts.items()}
    return merged


def export(d: Design, fw_width_mm, outdir, theta_deg=50.0):
    outdir = Path(outdir); (outdir / "parts").mkdir(parents=True, exist_ok=True)
    merged = assemble(d, fw_width_mm, theta_deg)
    allt, report = [], {}
    for name, (tr, rho, cnt) in merged.items():
        write_stl(outdir / "parts" / f"{name}.stl", tr, name)
        vol = volume(tr) * 1e-9                         # mm^3 -> m^3
        report[name] = dict(count=cnt, volume_cm3=vol * 1e6, mass_kg=vol * rho, triangles=len(tr))
        allt.append(tr)
    full = np.concatenate(allt)
    write_stl(outdir / "stirling_v90_assembly.stl", full, "stirling_v90")
    report["_total"] = dict(mass_kg=sum(v["mass_kg"] for v in report.values()),
                            triangles=int(len(full)))
    return report, merged
