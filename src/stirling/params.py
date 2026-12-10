"""Single source of truth for every design input (SI units unless noted).

Change a value here and every calculation, plot, CAD file and test follows.
Material and bearing data are typical handbook values - verify against your supplier.
"""
from dataclasses import dataclass, field
import math


@dataclass(frozen=True)
class Design:
    # ---- working gas (air) ---------------------------------------------------
    R_gas: float = 287.0          # J/(kg K)
    p_mean: float = 8.0e5         # Pa  mean cycle pressure (charge pressure)
    # ---- temperatures --------------------------------------------------------
    T_hot: float = 800.0          # K   expansion space / heater gas temperature
    T_cold: float = 320.0         # K   compression space / cooler gas temperature
    # ---- geometry ------------------------------------------------------------
    bore: float = 0.060           # m   both pistons
    stroke: float = 0.050         # m   both pistons (crank radius = stroke/2)
    con_rod: float = 0.100        # m   centre-to-centre
    phase_deg: float = 90.0       # deg  V-angle = phase angle alpha
    # dead volumes (m^3)
    V_clear_e: float = 10e-6      # expansion clearance
    V_clear_c: float = 10e-6      # compression clearance
    V_heater: float = 12e-6
    V_regen: float = 25e-6
    V_cooler: float = 12e-6
    # ---- masses --------------------------------------------------------------
    m_piston_assy: float = 0.240  # kg piston + wrist pin (CAD-derived: 0.224 + 0.015)
    m_rod: float = 0.105          # kg connecting rod (CAD-derived: 0.103)
    rod_cg_frac: float = 1/3      # CG distance from big end / L  (-> 2/3 of rod mass reciprocates)
    m_crank_eff: float = 0.30     # kg crank-pin + web mass referred to crank radius
    r_cw: float = 0.045           # m  counterweight CG radius
    # ---- operating -----------------------------------------------------------
    rpm: float = 600.0
    rpm_range: tuple = (200.0, 1200.0)
    derate: float = 0.40          # real power / Schmidt power (typical 0.3-0.5, literature)
    eta_mech: float = 0.85        # mechanical efficiency
    beale_number: float = 0.015   # classic Beale constant (SI-mixed units, see thermo.py)
    # ---- flywheel ------------------------------------------------------------
    Cs: float = 0.08              # coefficient of speed fluctuation (max-min)/mean
    fw_D_out: float = 0.320       # m
    rho_fw: float = 7200.0        # kg/m3 grey cast iron
    Su_fw: float = 250e6          # Pa
    overspeed: float = 1.5
    # ---- shaft / crank (AISI 4140 normalised) -------------------------------
    Sut: float = 1020e6
    Sy: float = 655e6
    d_main: float = 0.025         # m  main journal diameter
    d_pin: float = 0.028          # m  crank-pin diameter
    l_pin: float = 0.036          # m  crank-pin length (two rods side by side)
    a_bearing_to_web: float = 0.040  # m  lever arm: bearing centre -> crank web
    Kf: float = 2.0               # fatigue stress-conc. factor, bending (fillet/keyway)
    Kfs: float = 1.6              # ... torsion
    reliability_kc: float = 0.814 # 99 % (Shigley k_e)
    surface_ka: float = 0.78      # machined (Shigley, Sut~1 GPa: a=4.51,b=-0.265 -> ~0.78)
    # ---- con-rod section (round, steel) --------------------------------------
    rod_d_mid: float = 0.008      # m   diameter at buckling-critical mid-section
    rod_K_end: float = 1.0        # pinned-pinned
    E_steel: float = 207e9
    # ---- main bearing (SKF 6205: d25 D52 B15, C = 14.8 kN) -------------------
    C_bearing: float = 14.8e3     # N dynamic capacity
    # ---- cylinder pressure boundary (316L, hot end) ---------------------------
    wall_t: float = 0.003         # m
    S_allow_hot: float = 100e6    # Pa  allowable stress at ~800 K (assumption)
    p_test_factor: float = 1.5

    # derived ---------------------------------------------------------------
    @property
    def r(self): return self.stroke / 2
    @property
    def lam(self): return self.r / self.con_rod
    @property
    def A_piston(self): return math.pi * self.bore**2 / 4
    @property
    def V_swept(self): return self.A_piston * self.stroke
    @property
    def alpha(self): return math.radians(self.phase_deg)
    @property
    def omega(self): return 2 * math.pi * self.rpm / 60
    @property
    def m_recip(self):
        return self.m_piston_assy + (1 - self.rod_cg_frac) * self.m_rod
    @property
    def m_rot_rod(self):
        return self.rod_cg_frac * self.m_rod
    @property
    def T_regen(self):  # log-mean regenerator temperature
        if abs(self.T_hot - self.T_cold) < 1e-9:      # limit of the log-mean as dT -> 0
            return self.T_hot
        return (self.T_hot - self.T_cold) / math.log(self.T_hot / self.T_cold)


DEFAULT = Design()
