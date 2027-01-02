#!/usr/bin/env python3
"""
bimodal_ntp_mc.py -- one-file Monte Carlo framework for a bimodal nuclear
thermal / nuclear electric (NTP/NEP) cislunar shuttle (version 2.1).

Version 2.1 (journal revision) changes only names and outputs; every number of version 2 is unchanged:
  * the fleet metric 'leo_per_t' is the 10-year TRANSPORTATION MASS OVERHEAD per delivered tonne (fleet dry
    mass + propellant + replaced engines/cores, cargo excluded); 'total_per_t' = overhead + 1 adds the
    delivered cargo itself, i.e. total LEO mass per delivered tonne;
  * companion scripts: architecture_envelope.py (paired fleet difference, selection envelope, chemical
    comparator variants), lowthrust_check.py (propagated low-thrust return), benchmark_nasa_cislunar.py
    (external benchmark against Harnack et al., NETS 2023).

Version 2 changes relative to version 1:
  * Delta-v budgets are computed from trajectories (patched-conic translunar
    transfer for a sampled transfer time; Edelbaum low-thrust return with a
    sampled plane change) instead of being sampled directly.
  * Boil-off is applied over the whole exposure of the stored return
    propellant (transfer + parking + electric spiral), not the parking time alone.
  * The 1,500 t non-closure limit applies to initial mass in LEO (IMLEO), for
    every architecture, as stated in the manuscript.
  * A fleet-level transportation model compares the architectures under one
    annual delivery requirement, including core and engine replacement.

Structure follows the 'analytics + Monte Carlo cross-check + one-call figure
suite' pattern: closed-form results (rocket equation, Kepler belt-crossing
time, Way-Wigner decay heat, delta-method variance propagation) sit beside
a vectorised Monte Carlo of the same mission closure.

Usage:  python bimodal_ntp_mc.py            # full run, figures + results.json
        python bimodal_ntp_mc.py --n 20000  # quick run
        (version 1, with sampled delta-v priors, is kept in reference_v1/ and reproduces its results exactly)

All input distributions are NOTIONAL conceptual-design priors, documented in
PRIORS below; they are not qualified material or flight data.
Dependencies: numpy, scipy, matplotlib.
"""
import argparse, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import rankdata

G0, MU, RE = 9.80665, 398600.4418, 6378.137   # m/s2, km3/s2, km
SEED = 20261023
F_TH, PE_KW, ETA_NOZ = 440e3, 2000.0, 0.95
CLOSE_MAX = 1.5e6                               # kg; IMLEO above this = single-stage round trip does not close
MU_M, R_M, A_MOON = 4902.800066, 1737.4, 384400.0   # km3/s2, km, km
H_LLO = 100.0
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")

# ----------------------------------------------------------------- sampling
def tnorm(r, n, mu, sd, lo, hi):
    x = r.normal(mu, sd, n); bad = (x < lo) | (x > hi)
    while bad.any():
        x[bad] = r.normal(mu, sd, bad.sum()); bad = (x < lo) | (x > hi)
    return x

# name: (kind, params, unit/description)
PRIORS = {
 "isp_th":   ("tn",  (880, 25, 800, 950),        "thermal Isp [s]"),
 "isp_el":   ("tri", (2000, 3500, 5000),         "electric Isp [s]"),
 "eta_el":   ("tn",  (0.50, 0.07, 0.30, 0.70),   "thruster efficiency [-]"),
 "eta_cv":   ("tn",  (0.25, 0.03, 0.15, 0.35),   "power-conversion efficiency [-]"),
 "alpha_pcs":("ln",  (8.0, 0.35),                "PCS+radiator specific mass [kg/kWe]"),
 "alpha_thr":("ln",  (1.5, 0.30),                "thruster+PPU specific mass [kg/kWe]"),
 "twr":      ("tn",  (3.0, 0.5, 1.8, 4.5),       "engine thrust/weight [-]"),
 "m_shield": ("tn",  (3500, 600, 2000, 5500),    "shield+reflector extras [kg]"),
 "m_bim":    ("tn",  (4000, 800, 2000, 6500),    "bimodal loops/valves/controls [kg]"),
 "m_struct": ("tn",  (6000, 800, 4000, 8500),    "truss/avionics/RCS [kg]"),
 "k_tank":   ("tn",  (0.20, 0.03, 0.12, 0.30),   "LH2 tank+MLI+ZBO fraction [-]"),
 "f_res":    ("tri", (0.01, 0.02, 0.04),         "unusable residual fraction [-]"),
 "r_bo":     ("ln",  (0.004, 0.6),               "ZBO residual loss [fraction/30 d]"),
 "t_park":   ("tri", (14, 45, 180),              "lunar-orbit parking [d]"),
 "t_tr":     ("tri", (3.0, 3.5, 4.5),            "translunar transfer time [d]"),
 "loss":     ("tri", (0.01, 0.04, 0.10),         "finite-burn loss factor [-]"),
 "dv_tcm":   ("tri", (20, 50, 100),              "midcourse + LOI targeting allowance [m/s]"),
 "di_ret":   ("tri", (0.0, 5.0, 15.0),           "plane change on low-thrust return [deg]"),
 "f_lt":     ("tri", (1.00, 1.03, 1.08),         "low-thrust steering/third-body factor [-]"),
 "m_pay_out":("tn",  (40000, 3000, 32000, 48000),"outbound payload [kg]"),
 "m_pay_ret":("tri", (0, 5000, 15000),           "return payload [kg]"),
 "isp_c":    ("tn",  (450, 8, 420, 470),         "chemical Isp [s]"),
 "k_tank_c": ("tn",  (0.12, 0.02, 0.07, 0.20),   "chemical tank fraction [-]"),
 "m_eng_c":  ("tn",  (3000, 300, 2000, 4500),    "chemical engines [kg]"),
 "dh_cool":  ("tn",  (14e6, 2e6, 8e6, 20e6),     "H2 cooldown enthalpy sink [J/kg]"),
 "t_turn":   ("tn",  (30., 8., 10., 60.),        "turnaround in LEO per round trip [d]"),
 "n_core":   ("tri", (3, 7, 13),                 "round trips per nuclear core (model-supported at 95 %) [-]"),
 "n_chem":   ("tri", (10, 25, 50),               "round trips per chemical engine set [-]"),
}

def _draw(r, n, kind, a):
    if kind == "tn":  return tnorm(r, n, *a)
    if kind == "tri": return r.triangular(a[0], a[1], a[2], n)
    return a[0] * np.exp(a[1] * r.standard_normal(n))

def sample(n, seed=SEED):
    r = np.random.default_rng(seed); p = {}
    for k, (kind, a, _) in PRIORS.items():
        p[k] = _draw(r, n, kind, a)
    derive_dv(p)
    return p

# ------------------------------------------------------------ trajectories
def _transfer_table(r0=RE + 800.0, rM=A_MOON, rl=R_M + H_LLO):
    """Patched-conic translunar ellipse (perigee r0, coplanar), arrival at lunar distance at or before apogee.
    Returns transfer time [d], TLI dv and LOI dv into a circular LLO [m/s] on a grid of apogee radii."""
    vM = np.sqrt((MU + MU_M) / rM); rows = []
    for ra in np.r_[np.linspace(rM, 3 * rM, 400), np.linspace(3.05 * rM, 60 * rM, 400)]:
        a = 0.5 * (r0 + ra)
        t = kepler_time(rM, r0, ra) if ra > rM * (1 + 1e-12) else np.pi * np.sqrt(a ** 3 / MU)
        vp = np.sqrt(MU * (2 / r0 - 1 / a)); v = np.sqrt(MU * (2 / rM - 1 / a))
        h = r0 * vp; cg = min(1.0, h / (rM * v))
        vinf = np.sqrt(v ** 2 + vM ** 2 - 2 * v * vM * cg)
        loi = np.sqrt(vinf ** 2 + 2 * MU_M / rl) - np.sqrt(MU_M / rl)
        rows.append((t / 86400, (vp - np.sqrt(MU / r0)) * 1e3, loi * 1e3))
    T = np.array(rows); o = np.argsort(T[:, 0]); return T[o]

_TT = []
def transfer_table():
    if not _TT: _TT.append(_transfer_table())
    return _TT[0]

def edelbaum(v0, v1, di_deg):
    return np.sqrt(v0 ** 2 + v1 ** 2 - 2 * v0 * v1 * np.cos(np.pi / 2 * np.radians(di_deg)))

V_LLO = np.sqrt(MU_M / (R_M + H_LLO)); V_LEO = np.sqrt(MU / (RE + 800.0)); V_MOONORB = np.sqrt(MU / A_MOON)

def derive_dv(p):
    """Impulsive TLI and LOI from the patched-conic table; low-thrust LLO->LEO return = lunar escape spiral
    (about the LLO circular speed) + Edelbaum transfer from lunar distance to LEO with plane change [m/s]."""
    TT = transfer_table()
    p["dv_tli"] = np.interp(p["t_tr"], TT[:, 0], TT[:, 1])
    p["dv_loi"] = np.interp(p["t_tr"], TT[:, 0], TT[:, 2]) + p["dv_tcm"]
    p["dv_sp"] = p["f_lt"] * (V_LLO + edelbaum(V_MOONORB, V_LEO, p["di_ret"])) * 1e3
    return p

# ----------------------------------------------------------- closed forms
def decay_energy(P0, T, t1=10.0, t2=600.0):
    """Way-Wigner decay heat P/P0 = 0.0622[t^-0.2-(t+T)^-0.2], integrated t1..t2 [J]."""
    I = lambda t: 1.25 * (t ** 0.8 - (t + T) ** 0.8)
    return 0.0622 * P0 * (I(t2) - I(t1))

def decay_frac(t, T): return 0.0622 * (t ** -0.2 - (t + T) ** -0.2)

def kepler_time(r, rp, ra, mu=MU):
    a = 0.5 * (rp + ra); e = (ra - rp) / (ra + rp)
    E = np.arccos((1 - r / a) / e)
    return np.sqrt(a ** 3 / mu) * (E - e * np.sin(E))

R_LEO, R_BELT0, R_BELT1 = RE + 800.0, RE + 1000.0, RE + 40000.0
DV_BELT = (np.sqrt(MU / R_BELT0) - np.sqrt(MU / R_BELT1)) * 1e3   # m/s spent inside belts
T_DIRECT_BELT_H = (kepler_time(R_BELT1, R_LEO, 4.0e5) - kepler_time(R_BELT0, R_LEO, 4.0e5)) / 3600

# ------------------------------------------------------- mission closures
def _fixed_point(f, n, tol=0.5, it=400, cap=1e9):
    x = np.full(n, 1e5)
    for _ in range(it):
        xn = np.minimum(f(x), cap)
        if np.max(np.abs(xn - x)) < tol: return xn
        x = xn
    return x

def boil(p, days):
    """Fraction of stored hydrogen lost over an exposure of `days` at the ZBO residual rate."""
    return 1 - np.exp(-p["r_bo"] * days / 30)

def closure_bimodal(p, F=F_TH, Pe=PE_KW):
    n = np.size(p["isp_th"]); vt = G0 * p["isp_th"]; ve = G0 * p["isp_el"]
    dvt = p["dv_tli"] * (1 + p["loss"])
    RL, RT = np.exp(p["dv_loi"] / vt), np.exp(dvt / vt)
    Re_ = np.exp(p["dv_sp"] / ve) - 1
    tsp_per_kg = ve ** 2 / (2 * p["eta_el"] * Pe * 1e3) / 86400      # spiral days per kg of electric propellant burned
    t_tr = p.get("t_tr", 3.0)
    P0 = F * vt / (2 * ETA_NOZ)
    mcool = 2 * decay_energy(P0, 1200.0) / p["dh_cool"]
    mfix = F / (G0 * p["twr"]) + p["m_shield"] + p["m_bim"] + p["m_struct"] \
           + (p["alpha_pcs"] + p["alpha_thr"]) * Pe
    def fb_of(me_b):       # stored electric propellant: exposed outbound, while parked and, on average, half the spiral
        return boil(p, t_tr + p["t_park"] + 0.5 * me_b * tsp_per_kg)
    def step(M):
        md = mfix + (p["k_tank"] + p["f_res"]) * M
        me_b = (md + p["m_pay_ret"]) * Re_
        me = me_b / (1 - fb_of(me_b))
        M2 = md + p["m_pay_out"] + me
        return M2 * RL * RT - M2 + me + mcool
    M = _fixed_point(step, n)
    md = mfix + (p["k_tank"] + p["f_res"]) * M
    mend = md + p["m_pay_ret"]; me_b = mend * Re_; fb = fb_of(me_b); me = me_b / (1 - fb)
    M2 = md + p["m_pay_out"] + me; M1 = M2 * RL; M0 = M1 * RT
    mdot = F / vt
    Fe = 2 * p["eta_el"] * Pe * 1e3 / ve
    t_sp = me_b / (Fe / ve)
    Pth_max = P0; Pth_el = Pe * 1e3 / p["eta_cv"]
    return dict(imleo=M0 + mcool, m_dry=md, m_lh2=M, m_e=me, m_th=M0 - M2, f_boil=fb, m_eng=F / (G0 * p["twr"]),
                t_tli=(M0 - M1) / mdot, t_loi=(M1 - M2) / mdot,
                t_spiral_d=t_sp / 86400, t_belt_d=t_sp / 86400 * DV_BELT / p["dv_sp"],
                F_e=Fe, turndown=Pth_el / Pth_max, Pth_el=Pth_el, P0=P0,
                vol_lh2=M / 70.8, m_pcs=(p["alpha_pcs"] + p["alpha_thr"]) * Pe)

def _exposure(p):
    """Days the return propellant of an impulsive (thermal or chemical) shuttle is stored before its last burn."""
    return p.get("t_tr", 3.0) + p["t_park"] + p.get("t_tr", 3.0)

def closure_chem(p):
    n = np.size(p["isp_c"]); v = G0 * p["isp_c"]
    dv_out = p["dv_loi"] + p["dv_tli"] * (1 + p["loss"]); dv_ret = dv_out
    fb = boil(p, _exposure(p))
    mfix = p["m_eng_c"] + p["m_struct"]
    def step(M):
        md = mfix + (p["k_tank_c"] + p["f_res"]) * M
        st = (md + p["m_pay_ret"]) * (np.exp(dv_ret / v) - 1) / (1 - fb)
        M2 = md + p["m_pay_out"] + st
        return M2 * np.exp(dv_out / v) - md - p["m_pay_out"]
    M = _fixed_point(step, n); md = mfix + (p["k_tank_c"] + p["f_res"]) * M
    im_raw = md + p["m_pay_out"] + M
    conv = np.abs(step(M) - M) < 1.0                     # diverging samples (no fixed point) are non-closing
    bad = ~(conv & (im_raw < CLOSE_MAX))                 # version 1 compared the propellant mass, not IMLEO, with the limit
    im = np.where(bad, np.nan, im_raw)
    return dict(imleo=im, m_dry=np.where(bad, np.nan, md), m_prop=np.where(bad, np.nan, M), closed=~bad, m_eng=p["m_eng_c"])

def closure_chem_oneway(p):
    """Expendable one-way chemical TLI+LOI (no return of the stage)."""
    v = G0 * p["isp_c"]; dv_out = p["dv_loi"] + p["dv_tli"] * (1 + p["loss"])
    mfix = p["m_eng_c"] + p["m_struct"]
    def step(M):
        md = mfix + (p["k_tank_c"] + p["f_res"]) * M
        M2 = md + p["m_pay_out"]
        return M2 * (np.exp(dv_out / v) - 1)
    M = _fixed_point(step, np.size(p["isp_c"])); md = mfix + (p["k_tank_c"] + p["f_res"]) * M
    return dict(imleo=md + p["m_pay_out"] + M, m_dry=md, m_prop=M)

def closure_ntp(p, F=F_TH):
    n = np.size(p["isp_th"]); vt = G0 * p["isp_th"]
    dv_out = p["dv_loi"] + p["dv_tli"] * (1 + p["loss"]); dv_ret = dv_out
    fb = boil(p, _exposure(p))
    P0 = F * vt / (2 * ETA_NOZ); mcool = 4 * decay_energy(P0, 1200.0) / p["dh_cool"]
    mfix = F / (G0 * p["twr"]) + p["m_shield"] + p["m_struct"]
    def step(M):
        md = mfix + (p["k_tank"] + p["f_res"]) * M
        st = (md + p["m_pay_ret"]) * (np.exp(dv_ret / vt) - 1) / (1 - fb)
        M2 = md + p["m_pay_out"] + st
        return M2 * np.exp(dv_out / vt) - md - p["m_pay_out"] + mcool
    M = _fixed_point(step, n); md = mfix + (p["k_tank"] + p["f_res"]) * M
    im = md + p["m_pay_out"] + M
    return dict(imleo=im, m_dry=md, m_lh2=M, closed=im < CLOSE_MAX, m_eng=F / (G0 * p["twr"]), P0=P0)

# ------------------------------------------------------------- fleet model
def fleet(p, A, Cn, Bc, Q, years=10.0, t_unload=2.0):
    """Fleet-level comparison for an annual delivery requirement Q [t/yr of outbound payload to LLO].
    Every architecture flies the same mission (outbound payload, return payload, parking time); per sample:
      trips/yr = Q / m_pay_out;  cycle = outbound transfer + parking + return + turnaround;
      fleet = ceil(trips/yr * cycle / 365);  recurring LEO mass/yr = trips * propellant + engine/core replacements;
      10-yr LEO mass = fleet * (IMLEO - propellant - payload) + 10 * recurring.
    leo_per_t = 10-yr LEO mass / 10-yr delivered cargo = transportation mass overhead (cargo excluded);
    total_per_t = leo_per_t + 1 (total LEO mass per delivered tonne, cargo included).
    Non-closing chemical samples are NaN."""
    trips = Q * 1e3 / p["m_pay_out"]; t_tr = p.get("t_tr", 3.0); out = {}
    for nm, d, t_ret, prop, n_eng in (("bimodal", A, A["t_spiral_d"], A["m_lh2"], p["n_core"]),
                                      ("ntp_only", Cn, t_tr, Cn["m_lh2"], p["n_core"]),
                                      ("chemical", Bc, t_tr, Bc["m_prop"], p["n_chem"])):
        cyc = t_tr + np.maximum(p["t_park"], t_unload) + t_ret + p["t_turn"]
        nveh = np.ceil(trips * cyc / 365.0)
        repl = trips / n_eng * d["m_eng"]
        annual = trips * prop + repl
        total = nveh * (d["imleo"] - prop - p["m_pay_out"]) + years * annual
        ok = np.isfinite(d["imleo"]) if nm == "chemical" else np.ones_like(trips, bool)
        out[nm] = dict(cycle_d=cyc, fleet=np.where(ok, nveh, np.nan), annual_t=np.where(ok, annual, np.nan),
                       leo_per_t=np.where(ok, total / (Q * 1e3 * years), np.nan),
                       total_per_t=np.where(ok, total / (Q * 1e3 * years) + 1.0, np.nan),
                       engines_per_yr=trips / n_eng, closed=ok)
    return out

# -------------------------------------------------------------- statistics
def q(x, f=1e-3): return [float(np.nanpercentile(x, k) * f) for k in (5, 50, 95)]
def spearman(x, y): return float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])

def delta_method(p, fn=lambda d: closure_bimodal(d)["imleo"]):
    keys = [k for k in PRIORS if PRIORS[k][2] and k not in ("isp_c", "k_tank_c", "m_eng_c", "t_turn", "n_core", "n_chem")]
    p0 = {k: np.array([np.mean(v)]) for k, v in p.items() if k in PRIORS}
    var, grads = 0.0, {}
    for k in keys:
        h = 1e-3 * abs(p0[k][0]); up, dn = dict(p0), dict(p0)
        up[k] = p0[k] + h; dn[k] = p0[k] - h
        g = float((fn(up) - fn(dn))[0] / (2 * h)); grads[k] = g
        var += (g * np.std(p[k])) ** 2
    return float(np.sqrt(var)), float(fn(p0)[0]), grads

# ------------------------------------------------------------ reliability
def reliability(t_hot_min, cap_med, n_max=40, seed=SEED + 1, nf_med=120.0, nf_s=0.7, cap_s=0.5):
    r = np.random.default_rng(seed); n = t_hot_min.size
    nf = nf_med * np.exp(nf_s * r.standard_normal(n))
    cap = cap_med * np.exp(cap_s * r.standard_normal(n))
    d_trip = (2 + 0.25 ** 2.0) / nf
    ns = np.arange(1, n_max + 1)
    R = np.array([np.mean((k * d_trip < 1) & (k * t_hot_min < cap)) for k in ns])
    hot_first = float(np.mean(cap / t_hot_min < 1 / d_trip))
    return ns, R, hot_first

def certified(ns, R, lvl): 
    ok = ns[R >= lvl]; return int(ok.max()) if ok.size else 0

# ----------------------------------------------------------------- figures
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.linewidth": 0.8,
                     "figure.dpi": 150, "savefig.dpi": 300})
C = {"A": "#1b4f8a", "B": "#b5651d", "C": "#2e7d4f", "g": "#555555"}

def fig_schematic(path):
    fig, ax = plt.subplots(figsize=(6.8, 3.4)); ax.axis("off"); ax.set_xlim(0, 10.4); ax.set_ylim(0, 6)
    def box(x, y, w, h, t, fc="#eef2f7"):
        ax.add_patch(plt.Rectangle((x, y), w, h, fc=fc, ec="k", lw=0.8)); ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=7.2)
    box(3.75, 4.6, 2.9, 1.0, "Bimodal HALEU\nreactor core", "#f6e3c8")
    box(0.1, 2.45, 3.6, 1.3, "Thermal mode\nLH$_2$ through core channels\n$I_{sp}\\approx$ 850–900 s", "#fbe9e7")
    box(6.7, 2.45, 3.6, 1.3, "Electric mode\nBrayton/Rankine converter\n+ radiators, $P_e\\approx$ MW$_e$", "#e3f0fa")
    box(0.1, 0.3, 3.6, 1.2, "Crewed sprints\nTLI and LOI (minute-scale burns)", "#fbe9e7")
    box(6.7, 0.3, 3.6, 1.2, "MPD or ion thrusters\n$I_{sp}\\approx$ 2000–5000 s\nuncrewed spiral to LEO", "#e3f0fa")
    for a_, b_ in [((4.6, 4.6), (1.9, 3.75)), ((5.8, 4.6), (8.5, 3.75)), ((1.9, 2.45), (1.9, 1.5)), ((8.5, 2.45), (8.5, 1.5))]:
        ax.annotate("", xy=b_, xytext=a_, arrowprops=dict(arrowstyle="->", lw=1))
    ax.text(5.2, 2.55, "mode switch\n(power turndown\n$\\sim$0.1–1% of\nthermal rating)", ha="center", fontsize=7, color=C["g"])
    fig.savefig(path, bbox_inches="tight"); plt.close(fig)

def run(N):
    os.makedirs(OUT, exist_ok=True); res = {"N": N, "seed": SEED}
    p = sample(N); A, B, Cn = closure_bimodal(p), closure_chem(p), closure_ntp(p)
    res["design"] = dict(F_th_kN=F_TH / 1e3, Pe_MW=PE_KW / 1e3, P_th_MW=float(np.median(A["P0"]) / 1e6))
    for nm, d in (("bimodal", A), ("chemical", B), ("ntp_only", Cn)):
        res[nm] = dict(imleo_t=q(d["imleo"]), mean_t=float(np.nanmean(d["imleo"]) / 1e3), sd_t=float(np.nanstd(d["imleo"]) / 1e3),
                       dry_t=q(d["m_dry"]))
    Bo = closure_chem_oneway(p); res["chem_oneway"] = dict(imleo_t=q(Bo["imleo"]), prop_t=q(Bo["m_prop"]))
    res["chem_closure_prob"] = float(B["closed"].mean())
    res["recurring_prop_t"] = dict(bimodal=q(A["m_lh2"]), ntp_only=q(Cn["m_lh2"]), chem=q(B["m_prop"]))
    dprop = Cn["m_lh2"] - A["m_lh2"]; ddry = A["m_dry"] - Cn["m_dry"]
    res["P_prop_bimodal_lt_ntp"] = float(np.mean(dprop > 0))
    nstar = np.where(dprop > 0, ddry / np.where(dprop > 0, dprop, 1), np.inf)
    res["breakeven_trips"] = dict(q=[float(np.percentile(nstar[np.isfinite(nstar)], k)) for k in (5, 50, 95)],
                                  P_finite=float(np.mean(np.isfinite(nstar) & (nstar > 0))),
                                  P_le10=float(np.mean(nstar <= 10)), P_le5=float(np.mean(nstar <= 5)), P_le20=float(np.mean(nstar <= 20)))
    res["P_bimodal_lt_chem"] = float(np.mean(np.where(B["closed"], A["imleo"] < B["imleo"], True)))
    res["P_bimodal_lt_ntp"] = float(np.mean(A["imleo"] < Cn["imleo"]))
    res["P_ntp_lt_chem"] = float(np.mean(np.where(B["closed"], Cn["imleo"] < B["imleo"], True)))
    res["bimodal_detail"] = dict(m_lh2_t=q(A["m_lh2"]), m_e_t=q(A["m_e"]), m_th_t=q(A["m_th"]), m_pcs_t=q(A["m_pcs"]),
        vol_lh2_m3=q(A["vol_lh2"], 1.0), t_tli_min=q(A["t_tli"], 1 / 60), t_loi_min=q(A["t_loi"], 1 / 60),
        t_spiral_d=q(A["t_spiral_d"], 1.0), t_belt_d=q(A["t_belt_d"], 1.0), F_e_N=q(A["F_e"], 1.0),
        turndown_pct=q(A["turndown"], 100.0), P_burn20=float(np.mean(A["t_tli"] <= 1200)),
        F_req_20min_kN=q(A["m_th"] * 0 + (A["imleo"] - A["imleo"] / np.exp(p["dv_tli"] * (1 + p["loss"]) / (G0 * p["isp_th"]))) * G0 * p["isp_th"] / 1200, 1e-3))
    res["belt"] = dict(direct_h=float(T_DIRECT_BELT_H), dv_belt_ms=float(DV_BELT), frac_dv=float(DV_BELT / np.median(p["dv_sp"])))
    # trajectory-derived budgets and their closed-form checks
    TT = transfer_table(); hoh = TT[-1]
    r0, rl = RE + 800.0, R_M + H_LLO; ah = 0.5 * (r0 + A_MOON)
    tli_h = (np.sqrt(MU * (2 / r0 - 1 / ah)) - np.sqrt(MU / r0)) * 1e3
    va = np.sqrt(MU * (2 / A_MOON - 1 / ah)); vinf = np.sqrt((MU + MU_M) / A_MOON) - va
    loi_h = (np.sqrt(vinf ** 2 + 2 * MU_M / rl) - np.sqrt(MU_M / rl)) * 1e3
    res["dv"] = dict(dv_tli=q(p["dv_tli"], 1.0), dv_loi=q(p["dv_loi"], 1.0), dv_sp=q(p["dv_sp"], 1.0), t_tr_d=q(p["t_tr"], 1.0),
                     hohmann_t_d=float(hoh[0]), hohmann_tli_table=float(hoh[1]), hohmann_tli_closed=float(tli_h),
                     hohmann_loi_table=float(hoh[2]), hohmann_loi_closed=float(loi_h), min_t_d=float(TT[0, 0]),
                     v_llo=float(V_LLO * 1e3), edelbaum_0deg=float(edelbaum(V_MOONORB, V_LEO, 0.0) * 1e3),
                     edelbaum_15deg=float(edelbaum(V_MOONORB, V_LEO, 15.0) * 1e3))
    res["boil"] = dict(bimodal_frac=q(A["f_boil"], 1.0), ntp_frac=q(boil(p, _exposure(p)), 1.0))
    # fleet-level comparison under one annual delivery requirement
    fl = {}
    for Q in (100, 250, 500, 1000, 2000):
        f = fleet(p, A, Cn, B, Q)
        fl[str(Q)] = {nm: dict(fleet=q(v["fleet"], 1.0), annual_t=q(v["annual_t"]), leo_per_t=q(v["leo_per_t"], 1.0),
                               total_per_t=q(v["total_per_t"], 1.0), engines_per_yr=q(v["engines_per_yr"], 1.0), cycle_d=q(v["cycle_d"], 1.0)) for nm, v in f.items()}
        fl[str(Q)]["P_bim_lt_ntp_leo"] = float(np.mean(f["bimodal"]["leo_per_t"] < f["ntp_only"]["leo_per_t"]))
        fl[str(Q)]["P_bim_fleet_gt_ntp"] = float(np.mean(f["bimodal"]["fleet"] > f["ntp_only"]["fleet"]))
        fl[str(Q)]["P_ntp_lt_chem_leo"] = float(np.mean(np.where(f["chemical"]["closed"], f["ntp_only"]["leo_per_t"] < f["chemical"]["leo_per_t"], True)))
    res["fleet"] = fl
    # core life as a conditional requirement: fleet LEO mass per delivered tonne at Q = 250 t/yr for fixed
    # round trips per core, and the per-trip core duty each architecture imposes (hot-H2 minutes, MWt-days)
    cl = {}
    for nc in (1, 2, 3, 5, 7, 10, 15, 20):
        pp = dict(p); pp["n_core"] = np.full(N, float(nc))
        f = fleet(pp, A, Cn, B, 250.0)
        cl[str(nc)] = dict(bim=q(f["bimodal"]["leo_per_t"], 1.0), ntp=q(f["ntp_only"]["leo_per_t"], 1.0),
                           chem=q(f["chemical"]["leo_per_t"], 1.0),
                           P_bim_lt_ntp=float(np.mean(f["bimodal"]["leo_per_t"] < f["ntp_only"]["leo_per_t"])),
                           P_ntp_lt_chem=float(np.mean(np.where(f["chemical"]["closed"], f["ntp_only"]["leo_per_t"] < f["chemical"]["leo_per_t"], True))))
    duty_bim = A["P0"] * (A["t_tli"] + A["t_loi"]) / 86400 / 1e6 + A["Pth_el"] * A["t_spiral_d"] / 1e6        # MWt-d per trip
    t_hot_ntp = (Cn["m_lh2"]) / (F_TH / (G0 * p["isp_th"])) / 60                                                 # min (all LH2 through core)
    cl["duty"] = dict(bim_MWtd=q(duty_bim, 1.0), bim_hot_min=q((A["t_tli"] + A["t_loi"]) / 60, 1.0),
                      bim_el_days=q(A["t_spiral_d"], 1.0), ntp_hot_min=q(t_hot_ntp, 1.0),
                      ntp_MWtd=q(Cn["P0"] * t_hot_ntp * 60 / 86400 / 1e6, 1.0))
    # break-even core life: smallest n_core at which the chemical shuttle is no longer better than NTP-only (median)
    res["core_life_conditional"] = cl
    # sensitivity (Spearman)
    keys = [k for k in PRIORS if k not in ("isp_c", "k_tank_c", "m_eng_c", "t_turn", "n_core", "n_chem")]
    rho = {k: spearman(p[k], A["imleo"]) for k in keys}; res["spearman_imleo"] = rho
    rho_t = {k: spearman(p[k], A["t_spiral_d"]) for k in keys}; res["spearman_tspiral"] = rho_t
    # analytic cross-check
    sd_lin, f_mean, grads = delta_method(p, fn=lambda d: closure_bimodal(derive_dv(dict(d)))["imleo"])
    res["delta"] = dict(sd_linear_t=sd_lin / 1e3, sd_mc_t=float(A["imleo"].std() / 1e3), f_at_mean_t=f_mean / 1e3,
                        mc_mean_t=float(A["imleo"].mean() / 1e3))
    # convergence
    Ns = np.unique(np.logspace(2, np.log10(N), 25).astype(int)); x = A["imleo"] / 1e3
    mean_n = np.array([x[:k].mean() for k in Ns]); se_n = np.array([x[:k].std(ddof=1) / np.sqrt(k) for k in Ns])
    # design sweeps (Pe)
    Pes = np.array([0.5, 1, 1.5, 2, 3, 4, 5]); sw = []
    ps = sample(min(N, 40000), SEED + 7); ntp_ref = np.median(closure_ntp(ps)["imleo"]) / 1e3
    chem_ref = np.nanmedian(closure_chem(ps)["imleo"]) / 1e3
    for Pe in Pes:
        d = closure_bimodal(ps, Pe=Pe * 1e3)
        sw.append(dict(Pe=float(Pe), imleo=q(d["imleo"]), t_sp=q(d["t_spiral_d"], 1.0), t_belt=q(d["t_belt_d"], 1.0), turn=q(d["turndown"], 100.0)))
    res["sweep_Pe"] = sw; res["ref_medians_t"] = dict(ntp=float(ntp_ref), chem=float(chem_ref))
    Fs = np.array([200, 300, 440, 600, 800]) * 1e3; swf = []
    for F in Fs:
        d = closure_bimodal(ps, F=F); swf.append(dict(F=float(F / 1e3), t_tli=q(d["t_tli"], 1 / 60), imleo=q(d["imleo"]), P0=float(np.median(d["P0"]) / 1e6)))
    res["sweep_F"] = swf
    # reliability
    th = (A["t_tli"] + A["t_loi"]) / 60.0; res["t_hot_min"] = q(th, 1.0)
    caps = [60, 120, 240, 480, 960]; rel = {}
    for c in caps:
        ns, R, hf = reliability(th, c); rel[c] = (R, hf)
    res["reliability"] = {str(c): dict(R5=float(rel[c][0][4]), R10=float(rel[c][0][9]), n95=certified(ns, rel[c][0], .95),
                                       n99=certified(ns, rel[c][0], .99), hot_first=rel[c][1]) for c in caps}
    cgrid = np.logspace(np.log10(40), np.log10(2000), 24); n95 = []; n99 = []
    for c in cgrid:
        ns2, R2, _ = reliability(th, c, n_max=60); n95.append(certified(ns2, R2, .95)); n99.append(certified(ns2, R2, .99))
    # decay heat
    tt = np.logspace(0.5, 4, 200); Pmed = float(np.median(A["P0"])); Pel = float(np.median(A["Pth_el"]))
    tstar = None
    for t in np.logspace(1, 4, 4000):
        if decay_frac(t, 1200) * Pmed <= Pel: tstar = float(t); break
    res["decay"] = dict(P0_MW=Pmed / 1e6, Pel_MW=Pel / 1e6, t_match_s=tstar,
                        E_GJ=float(decay_energy(Pmed, 1200.0) / 1e9), m_cool_kg=float(2 * decay_energy(Pmed, 1200.0) / 14e6),
                        frac_1min=float(decay_frac(60, 1200)), frac_1h=float(decay_frac(3600, 1200)))

    # ---- figures
    fig_schematic(f"{OUT}/fig1_schematic.png")
    fig, ax = plt.subplots(figsize=(6.5, 3.2)); bins = np.logspace(np.log10(100), np.log10(1500), 120)
    for k, d, nm in (("A", A, "Bimodal NTP/NEP"), ("B", B, "Chemical LOX/LH$_2$"), ("C", Cn, "NTP-only (thermal both ways)")):
        v = d["imleo"][np.isfinite(d["imleo"])] / 1e3; w = np.full(v.size, 1.0 / (v.size * (np.log(bins[1] / bins[0]))))
        ax.hist(v, bins=bins, histtype="stepfilled", alpha=0.35, color=C[k], weights=w, label=nm)
        ax.hist(v, bins=bins, histtype="step", color=C[k], weights=w, lw=1.1)
        ax.axvline(np.median(v), color=C[k], ls="--", lw=0.9)
    ax.set_xscale("log"); ax.set_xlim(120, 1500); ax.set_xlabel("Initial mass in LEO (800 km) [t]"); ax.set_ylabel("Probability density in ln(IMLEO)"); ax.legend(frameon=False)
    fig.savefig(f"{OUT}/fig2_imleo.png", bbox_inches="tight"); plt.close(fig)

    names = {"isp_th": "$I_{sp}$ thermal", "isp_el": "$I_{sp}$ electric", "eta_el": "thruster eff.", "eta_cv": "conversion eff.",
             "alpha_pcs": "PCS specific mass", "alpha_thr": "thruster specific mass", "twr": "engine T/W", "m_shield": "shield mass",
             "m_bim": "bimodal hardware", "m_struct": "structure", "k_tank": "tank fraction", "f_res": "residual fraction",
             "r_bo": "boil-off rate", "t_park": "parking duration", "dv_tli": "$\\Delta v_{TLI}$", "loss": "finite-burn loss",
             "dv_loi": "$\\Delta v_{LOI}$", "dv_sp": "$\\Delta v$ spiral", "m_pay_out": "outbound payload", "m_pay_ret": "return payload",
             "dh_cool": "cooldown enthalpy", "t_tr": "transfer time", "dv_tcm": "$\\Delta v$ allowance", "di_ret": "return plane change",
             "f_lt": "low-thrust factor"}
    top = sorted(keys, key=lambda k: -abs(rho[k]))[:9][::-1]; topt = sorted(keys, key=lambda k: -abs(rho_t[k]))[:9][::-1]
    fig, axs = plt.subplots(1, 2, figsize=(6.8, 3.2))
    for ax, tk, rr, ttl in ((axs[0], top, rho, "(a) Initial mass in LEO"), (axs[1], topt, rho_t, "(b) Return spiral duration")):
        ax.barh([names[k] for k in tk], [rr[k] for k in tk], color=[C["A"] if rr[k] > 0 else C["B"] for k in tk])
        ax.axvline(0, color="k", lw=0.6); ax.set_xlabel("Spearman rank correlation"); ax.set_title(ttl, fontsize=9)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig3_sensitivity.png", bbox_inches="tight"); plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(6.8, 3.0))
    x = [s["Pe"] for s in sw]; m = [s["imleo"][1] for s in sw]
    axs[0].fill_between(x, [s["imleo"][0] for s in sw], [s["imleo"][2] for s in sw], color=C["A"], alpha=0.25)
    axs[0].plot(x, m, "o-", color=C["A"], label="Bimodal (median, 5–95 %)")
    axs[0].axhline(ntp_ref, color=C["C"], ls="--", label="NTP-only median"); axs[0].axhline(chem_ref, color=C["B"], ls="--", label="Chemical median")
    axs[0].set_xlabel("Electric power $P_e$ [MW$_e$]"); axs[0].set_ylabel("IMLEO [t]"); axs[0].legend(frameon=False, fontsize=7); axs[0].set_title("(a)", fontsize=9)
    axs[1].fill_between(x, [s["t_sp"][0] for s in sw], [s["t_sp"][2] for s in sw], color=C["B"], alpha=0.25)
    axs[1].plot(x, [s["t_sp"][1] for s in sw], "s-", color=C["B"], label="Total spiral")
    axs[1].plot(x, [s["t_belt"][1] for s in sw], "^--", color=C["g"], label="Inside 1000–40000 km belts (median)")
    axs[1].set_yscale("log"); axs[1].set_xlabel("Electric power $P_e$ [MW$_e$]"); axs[1].set_ylabel("Return spiral time [d]"); axs[1].legend(frameon=False, fontsize=7); axs[1].set_title("(b)", fontsize=9)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig4_tradespace.png", bbox_inches="tight"); plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(6.8, 3.0))
    for c in (120, 240, 480, 960):
        axs[0].plot(np.arange(1, 41), rel[c][0], label=f"median capacity {c} min")
    axs[0].axhline(0.95, color="k", ls=":", lw=0.8); axs[0].axvspan(5, 10, color=C["g"], alpha=0.12)
    axs[0].set_xlabel("Round trips $n$"); axs[0].set_ylabel("Core survival probability $R(n)$"); axs[0].legend(frameon=False, fontsize=7); axs[0].set_title("(a)", fontsize=9)
    axs[1].plot(cgrid, n95, label="$R\\geq0.95$", color=C["A"]); axs[1].plot(cgrid, n99, label="$R\\geq0.99$", color=C["B"])
    axs[1].axhspan(5, 10, color=C["g"], alpha=0.12); axs[1].set_xscale("log")
    axs[1].set_xlabel("Median hot-hydrogen life capacity [min]"); axs[1].set_ylabel("Certified round trips"); axs[1].legend(frameon=False, fontsize=7); axs[1].set_title("(b)", fontsize=9)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig5_reliability.png", bbox_inches="tight"); plt.close(fig)

    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.8))
    ax = axs[0]; Fk = [s["F"] for s in swf]
    ax.fill_between(Fk, [s["t_tli"][0] for s in swf], [s["t_tli"][2] for s in swf], color=C["A"], alpha=0.25)
    ax.plot(Fk, [s["t_tli"][1] for s in swf], "o-", color=C["A"]); ax.axhspan(15, 20, color=C["B"], alpha=0.2)
    ax.set_xlabel("Thrust [kN]"); ax.set_ylabel("TLI burn time [min]"); ax.set_title("(a)", fontsize=9)
    ax = axs[1]; tg = np.logspace(1, 4, 300)
    ax.loglog(tg, decay_frac(tg, 1200) * Pmed / 1e6, color=C["A"]); ax.axhline(Pel / 1e6, color=C["B"], ls="--")
    ax.text(12, Pel / 1e6 * 1.25, "electric-mode thermal duty", fontsize=7, color=C["B"])
    ax.set_xlabel("Time after shutdown [s]"); ax.set_ylabel("Decay heat [MW$_t$]"); ax.set_title("(b)", fontsize=9)
    ax = axs[2]; ax.errorbar(Ns, mean_n, yerr=1.96 * se_n, fmt="o-", ms=3, color=C["A"], capsize=2); ax.set_xscale("log")
    ax.set_xlabel("Samples $N$"); ax.set_ylabel("Mean IMLEO [t]"); ax.set_title("(c)", fontsize=9)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig6_diagnostics.png", bbox_inches="tight"); plt.close(fig)

    # fleet figure
    fig, axs = plt.subplots(1, 2, figsize=(6.8, 3.0)); Qs = [100, 250, 500, 1000, 2000]
    # chemical drawn first; NTP-only (same fleet size as chemical in panel a) drawn dashed on top so both stay visible
    for nm, col, lab, ls, mk in (("chemical", C["B"], "Chemical LOX/LH$_2$", "-", "s"), ("bimodal", C["A"], "Bimodal NTP/NEP", "-", "o"),
                                 ("ntp_only", C["C"], "NTP-only", "--", "^")):
        for ax, key in ((axs[0], "fleet"), (axs[1], "leo_per_t")):
            lo = [fl[str(Q_)][nm][key][0] for Q_ in Qs]; md_ = [fl[str(Q_)][nm][key][1] for Q_ in Qs]; hi = [fl[str(Q_)][nm][key][2] for Q_ in Qs]
            ax.fill_between(Qs, lo, hi, color=col, alpha=0.12, lw=0); ax.plot(Qs, md_, ls, marker=mk, color=col, ms=3.5, label=lab)
    axs[0].set_xscale("log"); axs[0].set_yscale("log"); axs[0].set_xlabel("Delivery requirement [t/yr to LLO]"); axs[0].set_ylabel("Vehicles in service"); axs[0].set_title("(a)", fontsize=9)
    axs[1].set_xscale("log"); axs[1].set_yscale("log"); axs[1].set_xlabel("Delivery requirement [t/yr to LLO]"); axs[1].set_ylabel("Transportation mass overhead [t/t]"); axs[1].set_title("(b)", fontsize=9)
    axs[0].legend(frameon=False, fontsize=7)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig7_fleet.png", bbox_inches="tight"); plt.close(fig)
    json.dump(res, open(f"{OUT}/results.json", "w"), indent=1, default=float)
    return res

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int, default=200000)
    r = run(ap.parse_args().n)
    print(json.dumps({k: v for k, v in r.items() if k not in ("spearman_imleo", "spearman_tspiral")}, indent=1, default=float)[:6000])
