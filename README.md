# V90 Alpha-Type Stirling Engine — Design, Analysis & Verification

![assembly](results/figures/00_assembly_render.png)

A complete, **fully reproducible** mechanical-engineering design project: thermodynamic cycle analysis → slider-crank dynamics → balancing → flywheel → fatigue / buckling / bearing design → Monte-Carlo reliability → parametric 3-D CAD → technical paper.
Every number is regenerated from **one parameter file** (`src/stirling/params.py`) by one command, and every key result is checked by **two independent routes** (19 automated tests).

📄 **Paper:** [`paper/Stirling_V90_Design_Paper.pdf`](paper/Stirling_V90_Design_Paper.pdf) &nbsp;|&nbsp; 🧊 **3-D model:** [`cad/stirling_v90_assembly.stl`](cad/stirling_v90_assembly.stl) (GitHub previews it in-browser) &nbsp;|&nbsp; 🎞️ **Animation:** [`results/figures/engine_animation.gif`](results/figures/engine_animation.gif)

![animation](results/figures/engine_animation.gif)

## Headline results (default design: 60 × 50 mm, air, 8 bar, 800 K / 320 K, 600 rpm)

| Quantity | Value |
|---|---|
| Indicated work per cycle (Schmidt, exact kinematics) | **55.9 J** (closed form, harmonic: 56.1 J) |
| Pressure range | 4.6 – 14.2 bar |
| Shaft power (derated ×0.40, η_mech 0.85) | **190 W** (3.02 N·m) — Beale cross-check: 170 W |
| Peak / min torque | 38.2 / -16.0 N·m (mean 8.90) |
| Max crank-pin load | 2078 N |
| Shaking force, no balance → counterweight | 75.7 N → **11.0 N** |
| Flywheel (Cs = 0.08) | Ø320 mm × 12.8 mm, 7.4 kg |
| Main journal Ø25 mm — fatigue safety factor (governing) | **4.57** |
| Con-rod buckling safety factor | 14.5 |
| Bearing 6205 L10 life | 3.1e+05 h |
| Monte-Carlo (50 000 samples) P(journal fails) | 0.0e+00 (5th-percentile n = 3.71) |
| Cost of using V90 instead of optimum phase (80°) | only 1.3 % cycle work |

![safety](results/figures/08_safety_factors.png)

## Quick start

```bash
git clone <your-repo-url> && cd stirling-v90-engine
pip install -r requirements.txt
python -m pytest -v                 # 19 verification tests
cd src && python -m stirling.run_all   # regenerates results/, figures, STL files, GIF
cd .. && python paper/build_paper.py   # rebuilds the PDF paper from results/summary.json
```

Change any design input (bore, stroke, temperatures, masses, materials…) in `src/stirling/params.py` and re-run — results, CAD and paper all update together.

## Repository layout

```
src/stirling/
  params.py       single source of truth for all inputs (units + comments)
  kinematics.py   exact slider-crank s, s', s'' (analytic)
  thermo.py       Schmidt cycle: numerical (exact kinematics) + closed form + sweeps
  dynamics.py     forces, torque, crank-pin load, shaking force, balancing, flywheel
  structural.py   Goodman fatigue, Johnson/Euler buckling, bearing life, hoop stress, Monte-Carlo
  cad.py          watertight STL generator (no CAD kernel needed) + mass check
  plots.py        figures, software 3-D renderer, animation
  run_all.py      reproduces everything
tests/            19 cross-validation tests
cad/              assembly STL + one STL per part
results/          summary.json, speed_sweep.csv, cad_mass_check.json, figures/
paper/            PDF paper + build script
```

## How the model is verified (no experiment needed)

| Check | Route A | Route B |
|---|---|---|
| Cycle work | numerical ∮p dV | Schmidt closed-form formula |
| Cycle efficiency | −Wc/We | Tc/Te (Carnot identity) |
| Mean torque | virtual work (mechanics) | W/2π (thermodynamics) |
| Slider-crank derivatives | analytic | finite differences |
| 2nd-order shaking force | numerical residual | √2·m·r·λ·ω² |
| Power | derated Schmidt | Beale correlation |
| Masses in dynamics | assumed | CAD volume × density |
| Edge case ΔT → 0 | work | 0 (this test found a real bug, now fixed) |

## Assumptions & honest limitations

* Schmidt is an **isothermal ideal** model. Absolute power relies on a 0.40 derating factor (typical literature range 0.3–0.5) — verified only against the empirical Beale correlation, not a prototype.
* Material strengths, bearing capacity (6205: 14.8 kN), stress-concentration factors and Monte-Carlo scatter are **typical handbook / engineering-judgement values** — confirm with your supplier before manufacture.
* Loads use the Schmidt pressure amplitude (conservative). Lateral piston forces, ring friction, crank-web FEA, torsional vibration and hot-head creep are listed as future work in the paper.

## Ideas to extend (good for your own contributions)
1. Add a second-order adiabatic (nodal) model with heat-exchanger sizing.
2. FEA of crank web / fillet in FreeCAD or CalculiX to replace the assumed Kf.
3. Torsional-vibration & critical-speed analysis.
4. Build a prototype and compare the measured p-V diagram with the model.

## License
MIT — see `LICENSE`. References are listed at the end of the paper.
