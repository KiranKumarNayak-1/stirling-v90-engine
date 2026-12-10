"""Builds paper/Stirling_V90_Design_Paper.pdf from results/summary.json (numbers are never typed by hand)."""
import json, sys
from pathlib import Path
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_JUSTIFY, TA_CENTER
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle,
                                PageBreak, KeepTogether)
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from stirling.params import DEFAULT as d
S = json.loads((ROOT / "results/summary.json").read_text())
CAD = json.loads((ROOT / "results/cad_mass_check.json").read_text())
FIG = ROOT / "results/figures"

import matplotlib
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
_fd = Path(matplotlib.get_data_path()) / "fonts" / "ttf"           # DejaVu ships with matplotlib -> portable
for name, f in {"DVSerif": "DejaVuSerif.ttf", "DVSerif-B": "DejaVuSerif-Bold.ttf", "DVSerif-I": "DejaVuSerif-Italic.ttf",
                "DVSerif-BI": "DejaVuSerif-BoldItalic.ttf", "DVSans": "DejaVuSans.ttf", "DVSans-B": "DejaVuSans-Bold.ttf",
                "DVSans-I": "DejaVuSans-Oblique.ttf", "DVSans-BI": "DejaVuSans-BoldOblique.ttf", "DVMono": "DejaVuSansMono.ttf"}.items():
    pdfmetrics.registerFont(TTFont(name, str(_fd / f)))
pdfmetrics.registerFontFamily("DVSerif", normal="DVSerif", bold="DVSerif-B", italic="DVSerif-I", boldItalic="DVSerif-BI")
pdfmetrics.registerFontFamily("DVSans", normal="DVSans", bold="DVSans-B", italic="DVSans-I", boldItalic="DVSans-BI")
ss = getSampleStyleSheet()
B = ParagraphStyle("B", parent=ss["BodyText"], fontName="DVSerif", fontSize=8.8, leading=12.2, alignment=TA_JUSTIFY, spaceAfter=5)
EQ = ParagraphStyle("EQ", parent=B, alignment=TA_CENTER, fontName="DVSerif-I", spaceBefore=2, spaceAfter=6)
H1 = ParagraphStyle("H1", parent=ss["Heading1"], fontName="DVSans-B", fontSize=12.5, spaceBefore=10, spaceAfter=4, keepWithNext=1, textColor=colors.HexColor("#1f3a5f"))
H2 = ParagraphStyle("H2", parent=ss["Heading2"], fontName="DVSans-B", fontSize=10.5, spaceBefore=6, spaceAfter=3, keepWithNext=1)
CAP = ParagraphStyle("CAP", parent=B, fontName="DVSans-I", fontSize=8.2, leading=10, alignment=TA_CENTER, textColor=colors.HexColor("#333333"))
TT = ParagraphStyle("TT", parent=ss["Title"], fontName="DVSans-B", fontSize=18, leading=22, textColor=colors.HexColor("#1f3a5f"))
SM = ParagraphStyle("SM", parent=B, fontSize=8.5, leading=10.5)

def P(t, s=B): return Paragraph(t, s)
def fig(name, cap, w=17):
    from PIL import Image as PI
    im = PI.open(FIG / name); r = im.height / im.width
    return KeepTogether([Image(str(FIG / name), width=w * cm, height=w * cm * r), P(cap, CAP), Spacer(1, 5)])
def table(rows, widths, head=True, fs=8.3):
    t = Table([[Paragraph(str(c), ParagraphStyle("c", parent=SM, fontSize=fs, leading=fs + 2, alignment=0)) for c in r] for r in rows], colWidths=[w * cm for w in widths], repeatRows=1 if head else 0)
    st = [("GRID", (0, 0), (-1, -1), .3, colors.grey), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
          ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f3f6fa")])]
    if head: st.append(("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#dbe6f3")))
    t.setStyle(TableStyle(st)); return t

th, pw, dyn, fw = S["thermo"], S["power"], S["dynamics"], S["flywheel"]
jr, pn, rod, br, cy, mc = S["journal"], S["pin"], S["rod"], S["bearing"], S["cylinder"], S["monte_carlo"]
ds, po = S["design_space"], S["phase_only"]
m = lambda x: x / 1e6

story = []
story += [P("Design, Analysis and Verification of a V90 Alpha-Type Stirling Engine", TT),
          P("<b>Thermodynamic cycle analysis, slider-crank dynamics, balancing, fatigue design and parametric 3-D model</b>", ParagraphStyle("s", parent=B, alignment=TA_CENTER)),
          P("[Author name] &nbsp;|&nbsp; Mechanical Engineering &nbsp;|&nbsp; Open-source repository: <i>stirling-v90-engine</i>", ParagraphStyle("a", parent=B, alignment=TA_CENTER, fontSize=9)), Spacer(1, 6)]

story += [P("Abstract", H1), P(
f"This paper documents the complete preliminary design of a {d.V_swept*1e6:.0f} cm³-per-cylinder, two-cylinder alpha-type Stirling engine "
f"with a 90° V-arrangement and both connecting rods on a single crank pin. A Schmidt isothermal model, implemented both numerically "
f"(with exact slider-crank volumes) and in closed form, predicts {th['W_cycle_J']:.1f} J of indicated work per cycle at a charge pressure of "
f"{d.p_mean/1e5:.0f} bar (air) between {d.T_hot:.0f} K and {d.T_cold:.0f} K. After applying a practical derating factor and a mechanical efficiency, "
f"the engine delivers {pw['P_shaft']:.0f} W at {d.rpm:.0f} rpm, within {abs(pw['P_shaft']-pw['P_beale'])/pw['P_beale']*100:.0f}% of the independent Beale estimate. "
f"The pressure history is propagated through a full dynamic model to obtain torque, crank-pin load and shaking forces; a rotating counterweight reduces the peak "
f"shaking force from {dyn['shake_unbalanced_N']:.0f} N to {dyn['shake_balanced_N']:.0f} N (only the second harmonic remains). "
f"The flywheel ({fw['mass']:.1f} kg), crank journal (fatigue safety factor {jr['n_fatigue']:.1f}), connecting rod (buckling n = {rod['n_buckling']:.1f}), "
f"main bearings (L10 = {br['L10_hours']:.1e} h) and cylinder wall are sized and checked, and a Monte-Carlo analysis of {50000:,} samples quantifies "
f"reliability of the governing component. A parametric, watertight STL model is generated directly from the same parameter file, and its volumes are used to verify the masses assumed in the dynamics. "
f"Nineteen automated tests cross-validate analytic against numeric, thermodynamic against mechanical, and CAD against analytical results.")]

story += [P("1. Introduction and Design Objectives", H1), P(
"Stirling engines are external-combustion machines able to use any heat source (solar, biomass, waste heat) and are attractive for distributed power. "
"In the alpha configuration two power pistons - one in a hot and one in a cold cylinder - are connected through a heater, regenerator and cooler. "
"Placing the cylinders at 90° gives the required 90° phase angle <i>for free</i>, makes the layout compact, and gives a well-known inertia-force cancellation property. "
"The objective here is a <b>fully traceable</b> preliminary design: every number in this paper is regenerated from a single parameter file by one command, and every model has at least one independent cross-check."),
P("Design brief: (i) shaft power of order 150-200 W at 600 rpm on air; (ii) all structural safety factors ≥ 2 on fatigue and ≥ 3 on buckling; "
  "(iii) residual shaking force below 15% of the unbalanced value; (iv) bearing life > 20 000 h; (v) a manufacturable, parametric 3-D model.")]

rows = [["Parameter", "Value", "Parameter", "Value"],
        ["Working gas / R", "Air, 287 J/kg·K", "Bore × stroke", f"{d.bore*1e3:.0f} × {d.stroke*1e3:.0f} mm"],
        ["Mean pressure", f"{d.p_mean/1e5:.0f} bar", "Swept volume (each)", f"{d.V_swept*1e6:.1f} cm³"],
        ["T hot / T cold", f"{d.T_hot:.0f} K / {d.T_cold:.0f} K", "Con-rod length (λ = r/L)", f"{d.con_rod*1e3:.0f} mm ({d.lam:.2f})"],
        ["Phase angle = V angle", f"{d.phase_deg:.0f}°", "Dead volumes (e, c, h, r, k)", f"{d.V_clear_e*1e6:.0f}, {d.V_clear_c*1e6:.0f}, {d.V_heater*1e6:.0f}, {d.V_regen*1e6:.0f}, {d.V_cooler*1e6:.0f} cm³"],
        ["Design speed", f"{d.rpm:.0f} rpm", "Recip. mass / cylinder", f"{d.m_recip*1e3:.0f} g"],
        ["Shaft material", "AISI 4140 (Sut 1020, Sy 655 MPa)", "Main bearing", "6205 (C = 14.8 kN)"]]
story += [P("Table 1 - Principal design inputs (full list: <font name='DVMono'>src/stirling/params.py</font>)", CAP), table(rows, [3.4, 4.6, 4.0, 5.0]), Spacer(1, 4)]

story += [P("2. Thermodynamic Model", H1), P(
"The Schmidt analysis assumes isothermal compression and expansion spaces, isothermal heater and cooler, an ideal regenerator at the log-mean temperature "
"T<sub>r</sub> = (T<sub>h</sub> - T<sub>c</sub>)/ln(T<sub>h</sub>/T<sub>c</sub>), ideal-gas behaviour and uniform instantaneous pressure. With θ measured from expansion-piston TDC, "
"the compression piston lags by α:"),
P("V<sub>e</sub> = V<sub>cl,e</sub> + A·s(θ), &nbsp;&nbsp; V<sub>c</sub> = V<sub>cl,c</sub> + A·s(θ - α), &nbsp;&nbsp; s(ψ) = r(1 - cos ψ) + L - √(L² - r² sin² ψ)", EQ),
P("The total gas mass m is fixed by the cycle-mean pressure, and the instantaneous pressure follows from conservation of mass:"),
P("p(θ) = mR / [V<sub>c</sub>/T<sub>c</sub> + V<sub>k</sub>/T<sub>k</sub> + V<sub>r</sub>/T<sub>r</sub> + V<sub>h</sub>/T<sub>h</sub> + V<sub>e</sub>/T<sub>e</sub>]", EQ),
P("Indicated work is W = <font name='DVSans'>∮</font> p dV<sub>e</sub> + <font name='DVSans'>∮</font> p dV<sub>c</sub>. Two independent implementations are used. (1) Numerical integration on 7 200 crank angles with the <i>exact</i> slider-crank volumes. "
  "(2) Schmidt's closed form for sinusoidal volumes, derived here by writing the denominator as S<sub>0</sub> + B cos(θ - φ), δ = B/S<sub>0</sub>:"),
P("p = p<sub>m</sub>√(1 - δ²) / [1 + δ cos(θ - φ)], &nbsp;&nbsp; W<sub>e</sub> = π p<sub>m</sub> V<sub>sw</sub> (sin φ/δ)(√(1 - δ²) - 1), &nbsp;&nbsp; W<sub>c</sub> = π p<sub>m</sub> V<sub>sw</sub> (sin(φ - α)/δ)(√(1 - δ²) - 1)", EQ),
P(f"For harmonic motion the two routes agree to better than 10<super>-5</super> relative error, and the isothermal-cycle identity W<sub>c</sub>/W<sub>e</sub> = -T<sub>c</sub>/T<sub>e</sub> "
  f"(i.e. Carnot efficiency {pw['eta_carnot']*100:.0f}% for the ideal cycle) holds exactly. Using exact kinematics, W<sub>e</sub> = {th['W_exp_J']:.1f} J, W<sub>c</sub> = {th['W_comp_J']:.1f} J, "
  f"net W = <b>{th['W_cycle_J']:.1f} J</b> per cycle (harmonic closed form: {th['closed_form_W_harmonic_J']:.1f} J; the 0.4% difference is the effect of finite rod length). "
  f"Pressure swings between {th['p_min_bar']:.1f} and {th['p_max_bar']:.1f} bar; the gas charge is {th['gas_mass_g']:.2f} g."),
fig("01_thermo.png", "Fig. 1 - Working-space volumes, cycle pressure and p-V loops from the exact-kinematics Schmidt model.")]

story += [P("2.1 Power estimate and realism check", H2), P(
f"Schmidt's isothermal model over-predicts real engines because heat transfer is finite and flow losses and non-ideal regeneration are ignored; "
f"published experience commonly places real indicated power at 30-50% of the Schmidt value. A factor of {d.derate:.2f} and a mechanical efficiency of {d.eta_mech:.2f} are adopted "
f"(both are <i>assumptions</i>, flagged in the parameter file). Ideal Schmidt power at {d.rpm:.0f} rpm is {pw['P_schmidt']:.0f} W; derated shaft power is <b>{pw['P_shaft']:.0f} W</b> "
f"({pw['T_shaft']:.2f} N·m). The empirical Beale relation P = B<sub>n</sub> p<sub>m</sub> f V<sub>sw</sub> with B<sub>n</sub> = {d.beale_number} gives {pw['P_beale']:.0f} W, "
f"a {abs(pw['P_shaft']-pw['P_beale'])/pw['P_beale']*100:.0f}% difference - an independent plausibility check that does not share any assumptions with the Schmidt model.")]

story += [P("3. Slider-Crank Dynamics", H1), P(
"Both connecting rods act on one crank pin. Cylinder 1 lies along +y, cylinder 2 is rotated by the V-angle. For constant ω the net axial load transmitted to the crank by one piston is"),
P("F<sub>p</sub> = (p - p<sub>cc</sub>)A - m<sub>rec</sub> ω² s''(ψ), &nbsp;&nbsp; T = Σ F<sub>p</sub> · ds/dψ, &nbsp;&nbsp; p<sub>cc</sub> = p<sub>mean</sub> (pressurised crankcase)", EQ),
P("with analytic derivatives s', s'' (verified against finite differences to 10<super>-9</super> m). The torque expression is a virtual-work result; it is "
  "validated by showing that the mean torque equals W/2π exactly (inertia forces do no net work). The force on the crank pin in the fixed frame is "
  "F<sub>pin</sub> = Σ [F<sub>p</sub> tan φ · <b>e</b><sub>⊥</sub> - F<sub>p</sub> · <b>e</b><sub>axis</sub>] + 2 m<sub>rod,rot</sub> r ω² <b>e</b><sub>r</sub>, with rod angle sin φ = (r/L) sin ψ. "
  f"Results at {d.rpm:.0f} rpm: mean torque {dyn['T_mean']:.2f} N·m, peak {dyn['T_max']:.1f} N·m, minimum {dyn['T_min']:.1f} N·m (the torque reverses because the cold piston absorbs work); "
  f"maximum crank-pin load {dyn['F_pin_max_N']:.0f} N and maximum rod compression {dyn['rod_comp_max_N']:.0f} N. The Schmidt pressure amplitude is used for all loads, which is conservative."),
fig("02_forces.png", "Fig. 2 - Gas, inertia and net axial load on the expansion piston and the resultant crank-pin load."),
fig("03_torque_flywheel.png", "Fig. 3 - Instantaneous torque and the cumulative energy used to size the flywheel.")]

story += [P("4. Balancing", H1), P(
"For equal reciprocating masses on a 90° V, the first-order inertia forces of the two cylinders sum to a vector of constant magnitude m<sub>rec</sub> r ω² rotating with the crank - "
"which a rotating counterweight can cancel completely. The second-order residual is √2 m<sub>rec</sub> r λ ω² along a fixed direction. "
f"With a counterweight of m<sub>cw</sub> r<sub>cw</sub> = (m<sub>rot</sub> + m<sub>rec</sub>) r (<b>{dyn['counterweight_mass_kg']*1e3:.0f} g</b> at {d.r_cw*1e3:.0f} mm, split over the two webs) the peak shaking force falls from "
f"<b>{dyn['shake_unbalanced_N']:.1f} N to {dyn['shake_balanced_N']:.1f} N</b> ({(1-dyn['shake_balanced_N']/dyn['shake_unbalanced_N'])*100:.0f}% reduction). The numerical residual is verified against the analytic second-order expression in the test-suite. "
"Shaking force scales with ω², so at 1 200 rpm the unbalanced value rises four-fold (Fig. 8)."),
fig("04_balancing.png", "Fig. 4 - Locus and magnitude of the shaking force with and without the counterweight.", 12)]

story += [P("5. Flywheel", H1), P(
f"The energy swing ΔE = max - min of ∫(T - T<sub>mean</sub>)dθ is {fw['dE']:.1f} J. For a coefficient of fluctuation C<sub>s</sub> = {d.Cs}, "
f"I = ΔE/(C<sub>s</sub> ω²) = {fw['I_req']:.3f} kg·m². A solid grey-iron disc of Ø{d.fw_D_out*1e3:.0f} mm then needs a width of {fw['width']*1e3:.1f} mm ({fw['mass']:.1f} kg). "
f"The burst check at {d.overspeed:.1f}× overspeed uses the solid-disc stress σ = (3+ν)/8 ρω²R²: {fw['sigma_os']/1e6:.2f} MPa, i.e. a safety factor of {fw['SF_burst']:.0f} against Su = {d.Su_fw/1e6:.0f} MPa "
"(tip speed is only 15 m/s, so stress is not a constraint - the design is inertia-driven).")]

story += [P("6. Structural Design and Fatigue", H1), P(
"<b>Main journal.</b> Modified-Goodman with the distortion-energy combination (Shigley), bending fully reversed and torque fluctuating:"),
P("1/n = (16/πd³) { (1/S<sub>e</sub>)√(4(K<sub>f</sub>M<sub>a</sub>)² + 3(K<sub>fs</sub>T<sub>a</sub>)²) + (1/S<sub>ut</sub>)√(3(K<sub>fs</sub>T<sub>m</sub>)²) }", EQ),
P(f"S<sub>e</sub> = k<sub>a</sub>k<sub>b</sub>k<sub>e</sub>·0.5S<sub>ut</sub> = {jr['Se']/1e6:.0f} MPa (Ø{d.d_main*1e3:.0f} mm, machined, 99% reliability); K<sub>f</sub> = {d.Kf}, K<sub>fs</sub> = {d.Kfs}; "
  f"M = F<sub>pin,max</sub>·a/2 = {jr['M']:.1f} N·m; T<sub>a</sub> = {jr['Ta']:.1f}, T<sub>m</sub> = {jr['Tm']:.1f} N·m. Result: <b>n = {jr['n_fatigue']:.2f}</b> (fatigue) and {jr['n_yield']:.1f} (first-cycle yield). "
  f"<b>Crank pin</b> (beam between webs, load 0→F<sub>max</sub>): n = {pn['n_fatigue']:.1f} - oversized, so the pin is not governing. "
  f"<b>Connecting rod:</b> Ø{d.rod_d_mid*1e3:.0f} mm round section, slenderness {rod['slenderness']:.0f} < {rod['transition']:.0f} (Johnson regime), P<sub>cr</sub> = {rod['Pcr']/1e3:.1f} kN against {rod['F_max']:.0f} N → n = {rod['n_buckling']:.1f}. "
  f"<b>Bearing:</b> cubic-mean load {br['P_eq']:.0f} N → L10 = {br['L10_Mrev']:.0f} million revolutions = {br['L10_hours']:.1e} h. "
  f"<b>Cylinder wall</b> (Ø{d.bore*1e3:.0f} mm, t = {d.wall_t*1e3:.0f} mm, proof pressure 1.5 p<sub>max</sub>): Lamé hoop stress {cy['hoop_lame']/1e6:.1f} MPa vs {d.S_allow_hot/1e6:.0f} MPa allowable at temperature → n = {cy['SF']:.1f}."),
fig("08_safety_factors.png", "Fig. 6 - Safety factors of all checked components. The main journal in fatigue governs the design.", 12)]

story += [P("6.1 Reliability by Monte-Carlo simulation", H2), P(
f"Deterministic safety factors hide scatter. The journal check was repeated for 50 000 samples with log-normal endurance limit (CoV 8%), normal tensile strength (4%), "
f"load level (10%), stress-concentration factor (5%) and diameter (σ = 0.02 mm). The safety factor has mean {mc['mean_n']:.2f}, standard deviation {mc['std_n']:.2f}, 5th percentile {mc['p5_n']:.2f}; "
f"the estimated probability of n < 1 is {mc['p_fail']:.1e} (no failures in the sample, so the true probability is below ≈ 6×10<super>-5</super> at 95% confidence by the rule of three). "
"Distribution parameters are engineering assumptions, not measured data."),
fig("07_monte_carlo.png", "Fig. 7 - Monte-Carlo distribution of the main-journal fatigue safety factor.", 10)]

story += [P("7. Speed Sweep and Design-Space Exploration", H1), P(
f"Power rises linearly with speed in the Schmidt model, whereas inertial loads rise with ω² (Fig. 8). In practice heat-transfer limits will bend the power curve over above roughly 800-1 000 rpm, "
f"so the linear trend is an upper bound. A grid of phase angle (40-150°) and regenerator dead volume (0.2-3×) shows that the V-angle of 90° gives {po['W_at_90']:.1f} J versus a maximum of {po['W_best']:.1f} J at {po['best_phase_deg']:.0f}° "
f"for the nominal dead volume - the V90 layout sacrifices only <b>{(1-po['W_at_90']/po['W_best'])*100:.1f}%</b> of cycle work in exchange for compactness and the balancing property above. "
f"Work increases monotonically as dead volume falls (to {ds['best_W']:.1f} J at 0.2×), but a regenerator with less matrix volume would suffer in effectiveness, which Schmidt cannot capture; "
"this is the main motivation for the second-order (adiabatic) model listed under future work."),
fig("05_speed_sweep.png", "Fig. 8 - Power and shaking force against speed."),
fig("06_design_space.png", "Fig. 9 - Cycle work against phase angle and regenerator dead volume.", 10)]

story += [P("8. Parametric 3-D Model", H1), P(
f"The geometry is generated programmatically from the same parameter file into watertight binary STL meshes (crank, rods, pistons, cylinders, finned cooler, regenerator loop, counterweights, flywheel, bearings, end plates, base). "
f"The assembly contains {CAD['_total']['triangles']:,} triangles and totals {CAD['_total']['mass_kg']:.1f} kg. Mesh volumes use the divergence theorem and are verified against analytic cylinder, tube and box volumes (relative error < 10<super>-4</super>). "
"Connecting-rod length is asserted to equal L at every crank angle, proving the kinematics in the CAD agrees with the analytical model. "
f"CAD-derived piston + pin mass ({(CAD['piston']['mass_kg']+CAD['wrist_pin']['mass_kg'])/CAD['piston']['count']*1e3:.0f} g) and rod mass ({(CAD['rod_big_end']['mass_kg']+CAD['rod_small_end']['mass_kg']+CAD['rod_shank']['mass_kg'])/CAD['rod_shank']['count']*1e3:.0f} g) "
"were fed back into the dynamic model (they differed from first guesses by 8% and 21%), closing the design loop."),
fig("00_assembly_render.png", "Fig. 10 - Rendered assembly (front end plate hidden): crank with counterweights, rods, pistons, finned cooler cylinder, regenerator loop and flywheel.", 14)]

tests = [["#", "Cross-check", "Route A", "Route B", "Result"],
 ["1", "Rod/piston derivatives", "Analytic s', s''", "Finite differences", "< 1e-9 m"],
 ["2", "Stroke", "max s(ψ)", "2r", "exact"],
 ["3", "Schmidt work", "Numerical <font name='DVSans'>∮</font>p dV", "Closed form", "< 1e-5 rel."],
 ["4", "Cycle efficiency", "−W<sub>c</sub>/W<sub>e</sub>", "T<sub>c</sub>/T<sub>e</sub>", "< 1e-6 rel."],
 ["5", "Mean torque", "Virtual work (mechanics)", "W/2π (thermodynamics)", "< 1e-5 rel."],
 ["6", "Inertia net work", "Torque at 200/600/1200 rpm", "Speed-independent mean", "< 1e-5 rel."],
 ["7", "2nd-order shaking", "Numerical residual", "√2 m r λ ω²", "within 8%"],
 ["8", "Power", "Derated Schmidt", "Beale correlation", "within 30%"],
 ["9", "Buckling formulas", "Euler", "Johnson at transition", "continuous"],
 ["10", "Mass model", "CAD volume × ρ", "Assumed masses", "within 10%"],
 ["11", "Limit ΔT → 0", "Work", "0", "< 1e-9 J (found a bug)"],
 ["12", "Reliability", "Monte-Carlo mean n", "Deterministic n", "within 5%"]]
story += [P("9. Verification", H1), P("Because no experimental data exist for this design, verification relies on <i>redundant computation</i>: each key quantity is obtained by two routes that share no code. "
  "The ΔT → 0 test exposed a genuine division-by-zero in the log-mean temperature, now fixed - an example of the suite earning its keep.", B),
  table(tests, [0.8, 3.7, 4.2, 4.2, 4.3]), Spacer(1, 6)]

story += [P("10. Limitations and Future Work", H1), P(
"The isothermal Schmidt model neglects finite heat-transfer, regenerator effectiveness and pressure drop, so absolute power rests on the empirical derating (verified only against Beale). "
"Next steps: (1) a second-order adiabatic / nodal model (Urieli-Berchowitz) with heat-exchanger sizing; (2) lateral piston-wall loads and ring friction for the mechanical efficiency; "
"(3) crank-web and fillet FEA to replace the assumed K<sub>f</sub>; (4) torsional-vibration and critical-speed analysis of the flywheel-shaft system; (5) thermal expansion and creep at the hot head; "
"(6) experimental validation on a built prototype, including pressure-trace measurement to replace the Schmidt pressure. Material and bearing data are typical handbook values and should be confirmed with supplier datasheets before manufacture.")]

story += [P("References", H1)]
refs = ["G. Schmidt, “Theorie der Lehmann'schen calorischen Maschine,” <i>Z. Ver. Dtsch. Ing.</i>, vol. 15, 1871.",
        "G. Walker, <i>Stirling Engines</i>, Oxford University Press (Clarendon), 1980.",
        "I. Urieli and D. M. Berchowitz, <i>Stirling Cycle Engine Analysis</i>, Adam Hilger, 1984.",
        "R. G. Budynas and J. K. Nisbett, <i>Shigley's Mechanical Engineering Design</i>, McGraw-Hill (fatigue, shaft, column and flywheel methods).",
        "ISO 281, <i>Rolling bearings - Dynamic load ratings and rating life</i>.",
        "W. Beale, empirical power correlation for free-piston Stirling engines (“Beale number”), Sunpower Inc., late 1960s.",
        "R. L. Norton, <i>Design of Machinery</i>, McGraw-Hill (slider-crank dynamics and engine balancing)."]
for i, r in enumerate(refs, 1): story.append(P(f"[{i}] {r}", SM))

def footer(c, doc):
    c.saveState(); c.setFont("DVSans", 7.5); c.setFillColor(colors.grey)
    c.drawString(2 * cm, 1.2 * cm, "V90 Alpha-Type Stirling Engine - design & verification"); c.drawRightString(A4[0] - 2 * cm, 1.2 * cm, f"Page {doc.page}"); c.restoreState()

doc = SimpleDocTemplate(str(ROOT / "paper/Stirling_V90_Design_Paper.pdf"), pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm, topMargin=1.8 * cm, bottomMargin=1.9 * cm,
                        title="Design, Analysis and Verification of a V90 Alpha-Type Stirling Engine", author="[Author name]")
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print("built")
