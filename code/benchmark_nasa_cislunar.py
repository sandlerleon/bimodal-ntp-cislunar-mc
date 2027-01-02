#!/usr/bin/env python3
"""
benchmark_nasa_cislunar.py -- external benchmark against Harnack, Grella, Greenhalge and Duchek (2023),
"Capabilities of Single Launch NTP and Chemical Spacecrafts for Cis-Lunar Tug Missions", NETS 2023,
NASA NTRS 20230002758.

The reference study sizes one NTP (900 s) or one LOX/LH2 (451 s) tug to fit a single launch vehicle and
reports the payload it can take from a 1000 km, 28.5 deg nuclear-safe orbit to a 100 km lunar orbit. Its
vehicles are single-launch tugs, not the reusable fleet architecture of this paper, so the comparison tests
the common building blocks -- velocity budget bookkeeping, the rocket equation and the dry-mass model --
and NOT the fleet results.

Inputs transcribed from the reference (tables are exact; payloads are read from its bar charts Figs 3-4,
reading uncertainty about +/-1 t):
  Table 1  dv: TLI 3288, Moon circularization 900, trans-Earth injection 927, Earth circularization 2975,
           RCS 90 m/s (RCS carried in separate tanks).
  Table 3  engines: NTP 15 klbf, 900 s, 4550 kg; chemical 15 klbf, 451 s, 510 kg.
  Tables 3/4  dry mass, wet mass and usable propellant of each single-launch tug.
Levels:
  L1  bookkeeping: payload from the published dry mass and usable propellant, Table 1 dv and the rocket
      equation (the same equations as Eqs. 3-5 of this paper).
  L2  model closure: the dry-mass relation of this paper (Eqs. 6-7, median priors, the reference engine
      mass) for the same propellant load; three reference configurations (SLS Block 2, Starship, New Glenn).
  L3  dry-mass scaling: least-squares slope of the reference dry mass against propellant load, compared
      with (k_t + f_r) of this paper, and the Monte Carlo rerun with the LH2 tank fraction shifted to it.
  RT  round trip (payload dropped in LLO, empty return): L1 with Table 1 dv, and the total dv implied by
      the chart values.
Usage: python benchmark_nasa_cislunar.py   (writes out/benchmark_nasa.json)
"""
import json, os
import numpy as np
import bimodal_ntp_mc as B

G0 = 9.80665
DV = dict(tli=3288.0, loi=900.0, tei=927.0, ec=2975.0, rcs=90.0)
ISP = dict(ntp=900.0, chem=451.0); ENG = dict(ntp=4550.0, chem=510.0)
LV = ["SLS Block 2", "SLS Block 1B", "Falcon Heavy (Exp.)", "Vulcan Centaur", "New Glenn", "Starship"]
# (dry, wet, usable propellant) kg -- Tables 3 and 4 of the reference
MASS = dict(ntp={"SLS Block 2": (22837, 78742, 51024), "SLS Block 1B": (16331, 45074, 25949),
                 "Falcon Heavy (Exp.)": (10592, 22268, 10296), "Vulcan Centaur": (10800, 23481, 11226),
                 "New Glenn": (13553, 36643, 20819), "Starship": (15544, 43431, 25194)},
            chem={"SLS Block 2": (12755, 96580, 77839), "SLS Block 1B": (12147, 89360, 71674),
                  "Falcon Heavy (Exp.)": (7357, 56878, 45996), "Vulcan Centaur": (4923, 23481, 17103),
                  "New Glenn": (7158, 44219, 34320), "Starship": (11197, 73132, 57401)})
# payloads read from Figs 3 (one way) and 4 (round trip), kg; None = does not close / not shown
CHART_OW = dict(ntp={"SLS Block 2": 65000, "SLS Block 1B": 28000, "Falcon Heavy (Exp.)": 6500,
                     "Vulcan Centaur": 8000, "New Glenn": 22000, "Starship": 27000},
                chem={"SLS Block 2": 37000, "SLS Block 1B": 33500, "Falcon Heavy (Exp.)": 22000,
                      "Vulcan Centaur": 5500, "New Glenn": 14500, "Starship": 25000})
CHART_RT = dict(ntp={"SLS Block 2": 43000, "SLS Block 1B": 10000, "Falcon Heavy (Exp.)": None,
                     "Vulcan Centaur": None, "New Glenn": 7000, "Starship": 11000},
                chem={"SLS Block 2": 16000, "SLS Block 1B": 13500, "Falcon Heavy (Exp.)": 10000,
                      "Vulcan Centaur": None, "New Glenn": 2000, "Starship": 6000})
READ_UNC = 1000.0
REF3 = ["SLS Block 2", "Starship", "New Glenn"]

def pay_oneway(md, mp, isp, dv=DV["tli"] + DV["loi"]):
    return mp / (np.exp(dv / (G0 * isp)) - 1.0) - md

def pay_round(md, mp, isp, dvo=DV["tli"] + DV["loi"], dvr=DV["tei"] + DV["ec"]):
    Ro, Rr = np.exp(dvo / (G0 * isp)), np.exp(dvr / (G0 * isp))
    return (mp + md * (1.0 - Ro * Rr)) / (Ro - 1.0)

def model_dry(kind, mp):
    """Dry mass of this paper's model (Eqs. 6-7) at median priors with the reference engine mass."""
    med = lambda k: float(np.median(B.sample(20000)[k]))
    if kind == "ntp":
        return ENG["ntp"] + med("m_shield") + med("m_struct") + (med("k_tank") + med("f_res")) * mp
    return ENG["chem"] + med("m_struct") + (med("k_tank_c") + med("f_res")) * mp

def err(pred, ref):
    return dict(pred=float(pred), ref=float(ref), abs=float(pred - ref), rel=float((pred - ref) / ref),
                within_reading=bool(abs(pred - ref) <= READ_UNC))

def main():
    res = {"reference": "Harnack, Grella, Greenhalge, Duchek, NETS 2023, NASA NTRS 20230002758",
           "chart_reading_uncertainty_kg": READ_UNC}
    # L1 one way
    L1 = {}
    for kind in ("ntp", "chem"):
        for lv in LV:
            md, mw, mp = MASS[kind][lv]
            L1[f"{kind}|{lv}"] = err(pay_oneway(md, mp, ISP[kind]), CHART_OW[kind][lv])
    res["L1_oneway"] = L1
    rel = np.array([v["rel"] for v in L1.values()])
    res["L1_summary"] = dict(mean_abs_rel=float(np.mean(np.abs(rel))), max_abs_rel=float(np.max(np.abs(rel))),
                             n_within_reading=int(sum(v["within_reading"] for v in L1.values())), n=len(L1))
    # L2 model closure, three reference configurations, one way
    L2 = {}
    for kind in ("ntp", "chem"):
        for lv in REF3:
            md, mw, mp = MASS[kind][lv]; mdm = model_dry(kind, mp)
            L2[f"{kind}|{lv}"] = dict(dry=err(mdm, md), payload=err(pay_oneway(mdm, mp, ISP[kind]), CHART_OW[kind][lv]),
                                      payload_vs_L1=float(pay_oneway(mdm, mp, ISP[kind]) / pay_oneway(md, mp, ISP[kind]) - 1))
    res["L2_model_closure"] = L2
    # L3 dry-mass scaling
    L3 = {}
    for kind in ("ntp", "chem"):
        x = np.array([MASS[kind][lv][2] for lv in LV]); y = np.array([MASS[kind][lv][0] for lv in LV])
        b, a = np.polyfit(x, y, 1); r = np.corrcoef(x, y)[0, 1]
        L3[kind] = dict(slope=float(b), intercept_kg=float(a), r=float(r))
    p = B.sample(20000)
    L3["this_paper"] = dict(kt_plus_fr_lh2=float(np.median(p["k_tank"] + p["f_res"])),
                            kt_plus_fr_chem=float(np.median(p["k_tank_c"] + p["f_res"])),
                            fixed_ntp_kg=float(ENG["ntp"] + np.median(p["m_shield"]) + np.median(p["m_struct"])),
                            fixed_chem_kg=float(ENG["chem"] + np.median(p["m_struct"])))
    res["L3_dry_scaling"] = L3
    # round trip
    RT = {}
    for kind in ("ntp", "chem"):
        for lv in LV:
            ref = CHART_RT[kind][lv]
            if ref is None: continue
            md, mw, mp = MASS[kind][lv]
            # total dv (outbound share fixed at the Table 1 ratio) that reproduces the chart value
            f = lambda s: pay_round(md, mp, ISP[kind], s * (DV["tli"] + DV["loi"]), s * (DV["tei"] + DV["ec"])) - ref
            lo, hi = 0.3, 1.2
            for _ in range(80):
                mid = 0.5 * (lo + hi); lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
            RT[f"{kind}|{lv}"] = dict(**err(pay_round(md, mp, ISP[kind]), ref), implied_dv_scale=float(mid))
    res["RT"] = RT
    res["RT_implied_dv_scale"] = dict(median=float(np.median([v["implied_dv_scale"] for v in RT.values()])),
                                      range=[float(min(v["implied_dv_scale"] for v in RT.values())),
                                             float(max(v["implied_dv_scale"] for v in RT.values()))])
    # MC rerun with the LH2 tank fraction shifted to the reference slope
    kt_ref = L3["ntp"]["slope"] - float(np.median(p["f_res"]))
    B.PRIORS["k_tank"] = ("tn", (kt_ref, 0.03, kt_ref - 0.08, kt_ref + 0.08), "LH2 tank fraction, reference-matched")
    N = 200000; q = B.sample(N)
    A, Cn, Ch = B.closure_bimodal(q), B.closure_ntp(q), B.closure_chem(q); g = B.fleet(q, A, Cn, Ch, 250.0)
    ob, on, oc = g["bimodal"]["leo_per_t"], g["ntp_only"]["leo_per_t"], g["chemical"]["leo_per_t"]
    pct = lambda x, f=1.0: [float(np.nanpercentile(x, k) * f) for k in (5, 50, 95)]
    res["MC_reference_tank_fraction"] = dict(k_tank_mean=kt_ref, imleo_bim_t=pct(A["imleo"], 1e-3), imleo_ntp_t=pct(Cn["imleo"], 1e-3),
        imleo_chem_t=pct(Ch["imleo"], 1e-3), P_chem_close=float(np.mean(Ch["closed"])),
        overhead_bim=pct(ob), overhead_ntp=pct(on), overhead_chem=pct(oc),
        ratio_chem_ntp_overhead=float(np.nanmedian(oc) / np.median(on)), ratio_chem_ntp_total=float((np.nanmedian(oc) + 1) / (np.median(on) + 1)),
        P_bim_saving_any=float(np.mean(ob < on)), P_bim_saving_5=float(np.mean(ob / on - 1 <= -0.05)))
    os.makedirs(B.OUT, exist_ok=True)
    json.dump(res, open(os.path.join(B.OUT, "benchmark_nasa.json"), "w"), indent=1)
    # report
    print("L1 one-way (published masses, Table 1 dv):")
    for k, v in L1.items(): print(f"  {k:28s} pred {v['pred']/1e3:6.1f} t  chart {v['ref']/1e3:5.1f} t  err {v['abs']/1e3:+5.1f} t ({100*v['rel']:+5.1f} %)")
    print(" ", res["L1_summary"])
    print("L2 model closure (this paper's dry-mass model, median priors):")
    for k, v in L2.items(): print(f"  {k:28s} dry {v['dry']['pred']/1e3:5.1f} vs {v['dry']['ref']/1e3:5.1f} t ({100*v['dry']['rel']:+5.1f} %)  payload {v['payload']['pred']/1e3:5.1f} vs {v['payload']['ref']/1e3:5.1f} t ({100*v['payload']['rel']:+5.1f} %)")
    print("L3", json.dumps(L3))
    print("RT:")
    for k, v in RT.items(): print(f"  {k:28s} pred {v['pred']/1e3:6.1f} t  chart {v['ref']/1e3:5.1f} t  ({100*v['rel']:+6.1f} %)  implied dv scale {v['implied_dv_scale']:.3f}")
    print(" ", res["RT_implied_dv_scale"])
    print("MC with reference tank fraction:", json.dumps(res["MC_reference_tank_fraction"], indent=0))

if __name__ == "__main__":
    main()
