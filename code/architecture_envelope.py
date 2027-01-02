#!/usr/bin/env python3
"""
architecture_envelope.py -- when should a bimodal shuttle be chosen over a thermal-only one?

Uses the samples and closures of bimodal_ntp_mc.py (same seed, N = 2e5) and its fleet model.
  1. Paired fleet-level difference: dM = M_bimodal - M_NTP-only of the 10-year transportation mass overhead
     (LEO mass per delivered tonne, cargo excluded), per sample; median, 5-95 %, bootstrap CI of the median,
     and the probability of a meaningful saving (>= 5 % or >= 10 %), not merely any saving.
  2. Selection envelope: conditional probability of a >= 5 % saving against power-conversion specific mass,
     thruster efficiency, boil-off rate, return payload, annual demand and the maximum acceptable return time
     (electric power re-chosen between 0.5 and 5 MWe).
  2b. Maximum return time: fixed electric powers (a design decision) and the per-sample best power (a
      perfect-information upper bound), with the elapsed return time = thrusting time x the propagated
      factor of lowthrust_check.py (run that first).
  3. Return-time sensitivity: the elapsed return time scaled by 1.1-1.5 (coast arcs, lowthrust_check.py).
  4. Chemical comparator sensitivity: LH2-only boil-off (LOX not lost), aerocapture at Earth return, lunar-
     derived oxygen for the return burn, and their combination; statistics conditional on closure.
Usage: python architecture_envelope.py  (writes out/envelope.json, out/fig8_envelope.png)
"""
import json, os
import numpy as np
import matplotlib.pyplot as plt
import bimodal_ntp_mc as B

N, Q0, YEARS = 200000, 250.0, 10.0
THR = (0.05, 0.10)

def stats(x, f=1.0): return [float(np.nanpercentile(x, k) * f) for k in (5, 50, 95)]

def boot_median(x, n=1000, seed=7):
    r = np.random.default_rng(seed); x = x[np.isfinite(x)]
    m = [np.median(x[r.integers(0, x.size, x.size)]) for _ in range(n)]
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]

# ------------------------------------------------------------- chemical variants
MR = 5.5                                               # LOX/LH2 mixture ratio (mass)

def chem_variant(p, x, aero=False, lh2_boil_only=False, lunar_lox=False):
    """All-propulsive chemical round trip with optional (a) boil-off of the LH2 fraction only, (b) aerocapture
    into LEO (trim burn + aeroshell carried round trip), (c) return-burn oxygen supplied in LLO."""
    v = B.G0 * p["isp_c"]
    dv_out = p["dv_loi"] + p["dv_tli"] * (1 + p["loss"])
    dv_ret = p["dv_loi"] + x["dv_trim"] if aero else dv_out
    fb = B.boil(p, B._exposure(p)) * (1.0 / (1 + MR) if lh2_boil_only else 1.0)
    f_earth = 1.0 / (1 + MR) if lunar_lox else 1.0        # fraction of the return propellant launched from Earth
    mfix = p["m_eng_c"] + p["m_struct"]
    def dry(M):
        md0 = mfix + (p["k_tank_c"] + p["f_res"]) * M
        m_as = x["k_as"] * (md0 + p["m_pay_ret"]) / (1 - x["k_as"]) if aero else 0.0
        return md0 + m_as
    def step(M):
        md = dry(M)
        st = (md + p["m_pay_ret"]) * (np.exp(dv_ret / v) - 1) / (1 - fb)
        M2 = md + p["m_pay_out"] + f_earth * st
        return M2 * np.exp(dv_out / v) - md - p["m_pay_out"]
    M = B._fixed_point(step, np.size(v)); md = dry(M)
    im_raw = md + p["m_pay_out"] + M
    conv = np.abs(step(M) - M) < 1.0
    bad = ~(conv & (im_raw < B.CLOSE_MAX))
    return dict(imleo=np.where(bad, np.nan, im_raw), m_dry=np.where(bad, np.nan, md),
                m_prop=np.where(bad, np.nan, M), closed=~bad, m_eng=p["m_eng_c"])

def main():
    p = B.sample(N)
    A, Cn, Ch = B.closure_bimodal(p), B.closure_ntp(p), B.closure_chem(p)
    res = {"N": N, "Q_ref": Q0}
    f = B.fleet(p, A, Cn, Ch, Q0)
    ob, on = f["bimodal"]["leo_per_t"], f["ntp_only"]["leo_per_t"]
    d = ob - on; rel = d / on
    res["paired"] = dict(overhead_bim=stats(ob), overhead_ntp=stats(on), total_bim=stats(ob + 1), total_ntp=stats(on + 1),
                         dM=stats(d), dM_median_CI95=boot_median(d), rel=stats(rel, 100), rel_median_CI95=[100 * v for v in boot_median(rel)],
                         P_any=float(np.mean(rel < 0)), P_5=float(np.mean(rel <= -0.05)), P_10=float(np.mean(rel <= -0.10)),
                         P_worse_5=float(np.mean(rel >= 0.05)),
                         rel_total=stats(d / (on + 1), 100))
    # demand dependence
    res["by_Q"] = {}
    for Q in (100, 250, 500, 1000, 2000):
        g = B.fleet(p, A, Cn, Ch, float(Q)); r_ = g["bimodal"]["leo_per_t"] / g["ntp_only"]["leo_per_t"] - 1
        res["by_Q"][str(Q)] = dict(rel=stats(r_, 100), P_5=float(np.mean(r_ <= -0.05)), P_any=float(np.mean(r_ < 0)))
    # conditional maps (quintile bins)
    def cmap(kx, ky, nb=5):
        ex = np.quantile(p[kx], np.linspace(0, 1, nb + 1)); ey = np.quantile(p[ky], np.linspace(0, 1, nb + 1))
        ix = np.clip(np.searchsorted(ex, p[kx], "right") - 1, 0, nb - 1); iy = np.clip(np.searchsorted(ey, p[ky], "right") - 1, 0, nb - 1)
        P = np.zeros((nb, nb))
        for i in range(nb):
            for j in range(nb):
                s = (ix == i) & (iy == j); P[j, i] = np.mean(rel[s] <= -0.05)
        return dict(x=kx, y=ky, x_edges=ex.tolist(), y_edges=ey.tolist(), P5=P.tolist())
    res["map_conv"] = cmap("alpha_pcs", "eta_el"); res["map_ops"] = cmap("m_pay_ret", "r_bo")
    # single-input conditionals (spearman of rel with each input)
    keys = [k for k in B.PRIORS if k not in ("isp_c", "k_tank_c", "m_eng_c", "n_chem")]
    res["spearman_rel"] = {k: B.spearman(p[k], rel) for k in keys}
    # electric power re-chosen, with a maximum acceptable return time
    Tmax = [60, 90, 120, 150, 180, 240, 300, 365, 500]; res["power"] = {}
    for Pe in (500.0, 1000.0, 2000.0, 3000.0, 5000.0):
        Ap = B.closure_bimodal(p, Pe=Pe); g = B.fleet(p, Ap, Cn, Ch, Q0)
        r_ = g["bimodal"]["leo_per_t"] / g["ntp_only"]["leo_per_t"] - 1
        res["power"][str(Pe / 1e3)] = dict(t_ret_d=stats(Ap["t_spiral_d"]), rel=stats(r_, 100), P_5=float(np.mean(r_ <= -0.05)),
                                          P_5_and_T={str(T): float(np.mean((r_ <= -0.05) & (Ap["t_spiral_d"] <= T))) for T in Tmax})
    # best power per sample for each Tmax: probability that SOME Pe in the set gives >= 5 % saving within Tmax
    best = {}
    R_ = []; TT = []
    for Pe in (500.0, 1000.0, 2000.0, 3000.0, 5000.0):
        Ap = B.closure_bimodal(p, Pe=Pe); g = B.fleet(p, Ap, Cn, Ch, Q0)
        R_.append(g["bimodal"]["leo_per_t"] / g["ntp_only"]["leo_per_t"] - 1); TT.append(Ap["t_spiral_d"])
    R_, TT = np.array(R_), np.array(TT)
    for T in Tmax:
        best[str(T)] = float(np.mean(np.any((R_ <= -0.05) & (TT <= T), axis=0)))
    res["P5_best_power_by_Tmax"] = best          # perfect-information upper bound, thrusting time of Eq. (8)
    # elapsed return time: thrusting time x propagated factor (lowthrust_check.json; run that script first),
    # interpolated in ln(P_e); applied both to the fleet cycle and to the T_max test
    lt = json.load(open(os.path.join(B.OUT, "lowthrust_check.json")))["cases"]
    fk = {pe: float(np.mean([c["t_ratio"] for c in lt if c["Pe_MW"] == pe])) for pe in (0.5, 2.0, 5.0)}
    xs = np.log([0.5, 2.0, 5.0]); ys = [fk[0.5], fk[2.0], fk[5.0]]
    fct_of = lambda Pe_kw: float(np.interp(np.log(Pe_kw / 1e3), xs, ys))
    R2, T2 = [], []; res["power_elapsed"] = {}
    for Pe in (500.0, 1000.0, 2000.0, 3000.0, 5000.0):
        Ap = dict(B.closure_bimodal(p, Pe=Pe)); Ap["t_spiral_d"] = Ap["t_spiral_d"] * fct_of(Pe)
        g = B.fleet(p, Ap, Cn, Ch, Q0); r_ = g["bimodal"]["leo_per_t"] / g["ntp_only"]["leo_per_t"] - 1
        R2.append(r_); T2.append(Ap["t_spiral_d"])
        res["power_elapsed"][str(Pe / 1e3)] = dict(factor=fct_of(Pe), t_ret_d=stats(Ap["t_spiral_d"]), rel=stats(r_, 100),
                                                  P_5=float(np.mean(r_ <= -0.05)),
                                                  P_5_and_T={str(T): float(np.mean((r_ <= -0.05) & (Ap["t_spiral_d"] <= T))) for T in Tmax})
    R2, T2 = np.array(R2), np.array(T2)
    res["P5_best_power_by_Tmax_elapsed"] = {str(T): float(np.mean(np.any((R2 <= -0.05) & (T2 <= T), axis=0))) for T in Tmax}
    # best single power fixed before the uncertainties are resolved (design decision), for each T_max
    def fixed_best(Rm, Tm):
        out = {}
        for T in Tmax:
            v = [float(np.mean((Rm[i] <= -0.05) & (Tm[i] <= T))) for i in range(Rm.shape[0])]
            out[str(T)] = dict(P=max(v), Pe_MW=[0.5, 1.0, 2.0, 3.0, 5.0][int(np.argmax(v))])
        return out
    res["P5_fixed_power_by_Tmax"] = fixed_best(R_, TT); res["P5_fixed_power_by_Tmax_elapsed"] = fixed_best(R2, T2)
    Ae = dict(A); Ae["t_spiral_d"] = A["t_spiral_d"] * fct_of(2000.0)
    ge = B.fleet(p, Ae, Cn, Ch, Q0); re_ = ge["bimodal"]["leo_per_t"] / ge["ntp_only"]["leo_per_t"] - 1
    res["design_point_elapsed"] = dict(factor=fct_of(2000.0), t_ret_d=stats(Ae["t_spiral_d"]), cycle_d=stats(ge["bimodal"]["cycle_d"]),
                                       rel=stats(re_, 100), P_any=float(np.mean(re_ < 0)), P_5=float(np.mean(re_ <= -0.05)),
                                       P_10=float(np.mean(re_ <= -0.10)),
                                       fleet_Q1000=stats(B.fleet(p, Ae, Cn, Ch, 1000.0)["bimodal"]["fleet"]),
                                       fleet_ratio_Q1000=stats(B.fleet(p, Ae, Cn, Ch, 1000.0)["bimodal"]["fleet"] / B.fleet(p, Ae, Cn, Ch, 1000.0)["ntp_only"]["fleet"]))
    # elapsed return time longer than Eq. (8) (coast arcs found by lowthrust_check.py)
    res["t_ret_factor"] = {}
    for fct in (1.0, 1.1, 1.25, 1.5):
        A2 = dict(A); A2["t_spiral_d"] = A["t_spiral_d"] * fct
        g = B.fleet(p, A2, Cn, Ch, Q0); r_ = g["bimodal"]["leo_per_t"] / g["ntp_only"]["leo_per_t"] - 1
        g1 = B.fleet(p, A2, Cn, Ch, 1000.0)
        res["t_ret_factor"][str(fct)] = dict(overhead_bim=stats(g["bimodal"]["leo_per_t"]), rel=stats(r_, 100),
                                            P_any=float(np.mean(r_ < 0)), P_5=float(np.mean(r_ <= -0.05)),
                                            fleet_Q1000=stats(g1["bimodal"]["fleet"]))
    # chemical comparator sensitivity
    r = np.random.default_rng(B.SEED + 11)
    x = dict(k_as=r.triangular(0.10, 0.15, 0.25, N), dv_trim=r.triangular(50.0, 100.0, 200.0, N))
    variants = {"baseline (all-propulsive, all propellant boils)": {},
                "LH2-only boil-off": dict(lh2_boil_only=True),
                "aerocapture at Earth return": dict(aero=True, lh2_boil_only=True),
                "lunar oxygen for return burn": dict(lunar_lox=True, lh2_boil_only=True),
                "aerocapture + lunar oxygen": dict(aero=True, lunar_lox=True, lh2_boil_only=True)}
    res["chemical"] = {}
    for nm, kw in variants.items():
        Cv = chem_variant(p, x, **kw); g = B.fleet(p, A, Cn, Cv, Q0)
        oc = g["chemical"]["leo_per_t"]; cl = Cv["closed"]
        res["chemical"][nm] = dict(P_close=float(cl.mean()), imleo_t=stats(Cv["imleo"], 1e-3), overhead=stats(oc),
                                   ratio_overhead_vs_ntp=stats(oc / on), ratio_total_vs_ntp=stats((oc + 1) / (on + 1)),
                                   P_ntp_better=float(np.mean(np.where(cl, on < oc, True))))
    # check: the baseline variant reproduces closure_chem
    assert np.allclose(np.nan_to_num(chem_variant(p, x)["imleo"]), np.nan_to_num(Ch["imleo"]))
    json.dump(res, open(os.path.join(B.OUT, "envelope.json"), "w"), indent=1, default=float)

    # ---------------------------------------------------------------- figure
    fig, axs = plt.subplots(2, 2, figsize=(6.8, 5.6))
    ax = axs[0, 0]; bins = np.linspace(-35, 45, 161)
    ax.hist(np.clip(100 * rel, -35, 45), bins=bins, color=B.C["A"], alpha=0.6); ax.axvline(0, color="k", lw=0.7)
    for t in (-5, -10): ax.axvline(t, color=B.C["B"], ls="--", lw=0.8)
    pr = res["paired"]
    ax.text(0.98, 0.97, f"P(any saving) = {pr['P_any']:.2f}\nP(saving $\\geq$ 5 %) = {pr['P_5']:.2f}\nP(saving $\\geq$ 10 %) = {pr['P_10']:.2f}\nmedian {pr['rel'][1]:+.1f} %",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.5)
    ax.set_xlabel("Paired difference in overhead, bimodal $-$ NTP-only [%]"); ax.set_ylabel("Samples")
    ax.set_title("(a) $Q$ = 250 t/yr", fontsize=9)
    for ax, mp, lx, ly, fx, fy in ((axs[0, 1], res["map_conv"], "$\\alpha_{pcs}$ [kg/kW$_e$]", "thruster efficiency $\\eta_e$", 1, 1),
                                    (axs[1, 0], res["map_ops"], "return payload [t]", "boil-off $r_b$ [%/30 d]", 1e-3, 100)):
        P = np.array(mp["P5"]); ex = np.array(mp["x_edges"]) * fx; ey = np.array(mp["y_edges"]) * fy
        im = ax.pcolormesh(np.arange(6), np.arange(6), P, cmap="Blues", vmin=0, vmax=1)
        for i in range(5):
            for j in range(5):
                ax.text(i + 0.5, j + 0.5, f"{P[j, i]:.2f}", ha="center", va="center", fontsize=6.5, color="k" if P[j, i] < 0.6 else "w")
        ax.set_xticks(np.arange(6)); ax.set_xticklabels([f"{v:.3g}" for v in ex], fontsize=6.5)
        ax.set_yticks(np.arange(6)); ax.set_yticklabels([f"{v:.3g}" for v in ey], fontsize=6.5)
        ax.set_xlabel(lx + " (quintile edges)"); ax.set_ylabel(ly)
    axs[0, 1].set_title("(b) P(saving $\\geq$ 5 %)", fontsize=9); axs[1, 0].set_title("(c) P(saving $\\geq$ 5 %)", fontsize=9)
    ax = axs[1, 1]; pe_el = res["power_elapsed"]
    for Pe, mk in (("0.5", "o"), ("1.0", "s"), ("2.0", "^"), ("5.0", "v")):
        ax.plot(Tmax, [pe_el[Pe]["P_5_and_T"][str(T)] for T in Tmax], mk + "-", ms=3, label=f"fixed {Pe} MW$_e$")
    ax.plot(Tmax, [res["P5_best_power_by_Tmax_elapsed"][str(T)] for T in Tmax], "k--", lw=1, label="perfect-information bound")
    ax.plot(Tmax, [best[str(T)] for T in Tmax], ":", color="0.5", lw=1, label="bound, thrusting time only")
    ax.set_xlabel("Maximum acceptable elapsed return time [d]"); ax.set_ylabel("P(saving $\\geq$ 5 % and return in time)")
    ax.set_ylim(0, 1.18); ax.legend(frameon=False, fontsize=5.5, ncol=2, loc="upper left"); ax.set_title("(d)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(B.OUT, "fig8_envelope.png"), dpi=300, bbox_inches="tight")
    print(json.dumps({k: v for k, v in res.items() if k not in ("map_conv", "map_ops", "spearman_rel")}, indent=1, default=float))
    print("spearman rel:", {k: round(v, 3) for k, v in sorted(res["spearman_rel"].items(), key=lambda kv: -abs(kv[1]))[:10]})

if __name__ == "__main__":
    main()
