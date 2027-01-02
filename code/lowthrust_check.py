#!/usr/bin/env python3
"""
lowthrust_check.py -- numerical check of the Edelbaum low-thrust return (Eq. 2) used in bimodal_ntp_mc.py.

For representative bimodal vehicles (median inputs at P_e = 0.5, 2 and 5 MWe, with return payload at its
mode and at its maximum) the two parts of Eq. (2) are propagated numerically in a planar Earth-Moon model:
  * Earth-centred frame with the Moon on a circular orbit; Earth and Moon point-mass gravity, including the
    indirect (frame-acceleration) term, so the Earth perturbs the lunar spiral and the Moon the Earth spiral;
  * constant electric thrust F_e, mass decreasing at F_e/(g0 Isp_e) while thrusting;
  * leg 1 (lunar escape): from a 100 km circular lunar orbit, thrust along the Moon-relative velocity
    until the Moon-relative energy is zero; compared with V_LLO;
  * leg 2 (Earth spiral): from a circular Earth orbit at lunar distance, 180 deg (and, as a check, 90 and
    60 deg) from the Moon, thrust against the Earth-relative velocity until the osculating semi-major axis
    reaches the 800 km LEO radius; when e > 0.05 thrust is restricted to the perigee half of the orbit so
    that the spiral stays near-circular (at high power the tangential thrust is a sizeable fraction of
    Earth gravity at lunar distance); compared with the Edelbaum term at di = 0.
The total velocity change actually spent, dv = g0 Isp_e ln(m0/mf), is compared with Eq. (2) at f_lt = 1
and di = 0, and the propagated time with Eq. (8). The hand-over between the legs (leaving the Moon's
sphere of influence with zero relative energy and entering a circular orbit at lunar distance) is patched
as in Eq. (2); its cost is what f_lt (prior Tri 1.00-1.03-1.08) is meant to absorb.
Sun, Earth oblateness, eclipses and out-of-plane motion are not modelled.

Integration: fixed-fraction RK4 (400 steps per local orbital period), compiled with numba; the step
fraction is checked by repeating one case at 800 steps per period.
Usage: python lowthrust_check.py   (writes out/lowthrust_check.json, out/figS1_lowthrust.png)
"""
import json, os, time
import numpy as np
import bimodal_ntp_mc as B

MU, MU_M, A = B.MU, B.MU_M, B.A_MOON
N_M = np.sqrt((MU + MU_M) / A ** 3)
R_LLO, R_LEO = B.R_M + B.H_LLO, B.RE + 800.0

from numba import njit

@njit(cache=True)
def _moon(t):
    c, s = np.cos(N_M * t), np.sin(N_M * t)
    return A * c, A * s, -A * N_M * s, A * N_M * c

def moon(t):
    x, y, vx, vy = _moon(t)
    return np.array([x, y]), np.array([vx, vy])

K_E = 1.0   # weight of ln(1+e) in the (unused by default) Lyapunov law, phase 2
E_MAX = 0.05  # eccentricity above which the Earth spiral thrusts only in the perigee half (phase 3)

@njit(cache=True)
def _deriv(t, y, phase, F, mdot, ke):
    x, yy, vx, vy, m = y[0], y[1], y[2], y[3], y[4]
    mx, my, mvx, mvy = _moon(t)
    r = np.sqrt(x * x + yy * yy); dx, dy = x - mx, yy - my; d = np.sqrt(dx * dx + dy * dy)
    ax = -MU * x / r ** 3 - MU_M * dx / d ** 3 - MU_M * mx / A ** 3
    ay = -MU * yy / r ** 3 - MU_M * dy / d ** 3 - MU_M * my / A ** 3
    if phase == 1:                       # along the Moon-relative velocity
        ux, uy = vx - mvx, vy - mvy
    elif phase == 3:                     # against the Earth-relative velocity, perigee half only if e > E_MAX
        ux, uy = -vx, -vy
        hz = x * vy - yy * vx
        ecx = ((vx * vx + vy * vy - MU / r) * x - (x * vx + yy * vy) * vx) / MU
        ecy = ((vx * vx + vy * vy - MU / r) * yy - (x * vx + yy * vy) * vy) / MU
        e = np.sqrt(ecx * ecx + ecy * ecy)
        if e > E_MAX and (ecx * x + ecy * yy) < 0.0:     # true anomaly in the apogee half: coast
            out = np.empty(5)
            out[0] = vx; out[1] = vy; out[2] = ax; out[3] = ay; out[4] = 0.0
            return out
    else:                                # Lyapunov steering, V = ln a + ke e^2 (planar Gauss equations)
        rhx, rhy = x / r, yy / r
        hz = x * vy - yy * vx; h = abs(hz)
        thx, thy = -rhy, rhx
        if hz < 0:
            thx, thy = -thx, -thy
        v2 = vx * vx + vy * vy
        a = 1.0 / (2.0 / r - v2 / MU); pp = h * h / MU
        esin = (x * vx + yy * vy) * h / (MU * r); ecos = pp / r - 1.0; e2 = esin * esin + ecos * ecos
        e = max(np.sqrt(e2), 1e-9)
        # V = ln a + ke ln(1+e) = ln(apogee radius) for ke = 1: gradient w.r.t. radial/transverse thrust
        gr = 2 * a / h * esin + ke * pp * esin / (h * e * (1 + e))
        gt = 2 * a * pp / (h * r) + ke * ((pp + r) * ecos + r * e2) / (h * e * (1 + e))
        ux, uy = -(gr * rhx + gt * thx), -(gr * rhy + gt * thy)
    un = np.sqrt(ux * ux + uy * uy)
    at = F / m / 1e3
    out = np.empty(5)
    out[0] = vx; out[1] = vy; out[2] = ax + at * ux / un; out[3] = ay + at * uy / un; out[4] = -mdot
    return out

@njit(cache=True)
def _run(y0, t0, phase, F, mdot, ke, npo, r_leo, r_m, r_min):
    """Fixed-fraction RK4: step = (shortest local orbital period)/npo. Phase 1 ends on lunar escape
    (positive Moon-relative energy and > 60,000 km from the Moon); phase 2 when the osculating
    semi-major axis about the Earth reaches r_leo. Returns (status, t, y, n_steps)."""
    y = y0.copy(); t = t0; n = 0
    while n < 50_000_000:
        x, yy, vx, vy = y[0], y[1], y[2], y[3]
        mx, my, mvx, mvy = _moon(t)
        r = np.sqrt(x * x + yy * yy); d = np.sqrt((x - mx) ** 2 + (yy - my) ** 2)
        if d < r_m or r < r_min:
            return -1, t, y, n
        if phase == 1:
            ux, uy = vx - mvx, vy - mvy
            if 0.5 * (ux * ux + uy * uy) - MU_M / d > 0:
                return 1, t, y, n
        else:
            a = 1.0 / (2.0 / r - (vx * vx + vy * vy) / MU)
            if a > 0 and a <= r_leo:
                return 1, t, y, n
        T = min(2 * np.pi * np.sqrt(d ** 3 / MU_M), 2 * np.pi * np.sqrt(r ** 3 / MU))
        dt = T / npo
        k1 = _deriv(t, y, phase, F, mdot, ke)
        k2 = _deriv(t + dt / 2, y + dt / 2 * k1, phase, F, mdot, ke)
        k3 = _deriv(t + dt / 2, y + dt / 2 * k2, phase, F, mdot, ke)
        k4 = _deriv(t + dt, y + dt * k3, phase, F, mdot, ke)
        y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += dt; n += 1
    return 0, t, y, n

def propagate(m0, F, ve, npo=400, offset_deg=180.0):
    """Leg 1: LLO to lunar escape (zero Moon-relative energy), thrust along the Moon-relative velocity.
    Leg 2: circular Earth orbit at lunar distance, offset_deg from the Moon, to LEO: thrust against the
    Earth-relative velocity, restricted to the perigee half of the orbit whenever e > E_MAX. Both legs carry Earth and Moon gravity. Returns dv [m/s] and time [d] per leg."""
    mdot = F / ve
    rm0, vm0 = moon(0.0); vc = np.sqrt(MU_M / R_LLO)
    y0 = np.r_[rm0 + [R_LLO, 0.0], vm0 + [0.0, vc], m0]          # prograde LLO
    s1, t1, y1, n1 = _run(y0, 0.0, 1, F, mdot, K_E, npo, R_LEO, B.R_M, B.RE + 150.0)
    if s1 != 1: raise RuntimeError(f"leg 1 failed ({s1})")
    th = N_M * t1 + np.radians(offset_deg); vcE = np.sqrt(MU / A)
    y1b = np.r_[A * np.cos(th), A * np.sin(th), -vcE * np.sin(th), vcE * np.cos(th), y1[4]]
    s2, t2, y2, n2 = _run(y1b, t1, 3, F, mdot, K_E, npo, R_LEO, B.R_M, B.RE + 150.0)
    if s2 != 1: raise RuntimeError(f"leg 2 failed ({s2})")
    r, v = y2[:2], y2[2:4]
    ev = ((v @ v - MU / np.linalg.norm(r)) * r - (r @ v) * v) / MU
    dv1 = ve * np.log(m0 / y1[4]); dv2 = ve * np.log(y1[4] / y2[4])
    return dict(dv1=dv1, dv2=dv2, dv=dv1 + dv2, t1_d=t1 / 86400, t2_d=(t2 - t1) / 86400, t_d=t2 / 86400,
                e_final=float(np.linalg.norm(ev)), m0=m0, mf=float(y2[4]), steps=int(n1 + n2))

def cases():
    p = B.sample(20000)
    med = {k: np.array([np.median(p[k])]) for k in B.PRIORS}
    out = []
    for Pe in (500.0, 2000.0, 5000.0):
        for lbl, mret in (("mode", 5000.0), ("max", 15000.0)):
            q = {k: v.copy() for k, v in med.items()}; q["m_pay_ret"] = np.array([mret])
            q["di_ret"] = np.array([0.0]); q["f_lt"] = np.array([1.0]); B.derive_dv(q)
            A_ = B.closure_bimodal(q, Pe=Pe)
            ve = B.G0 * q["isp_el"][0]
            m0 = float(A_["m_dry"][0] + mret + A_["m_e"][0] * (1 - A_["f_boil"][0]))   # remaining store at spiral start
            out.append(dict(Pe_MW=Pe / 1e3, m_ret_t=mret / 1e3, m0=m0, F=float(A_["F_e"][0]), ve=ve,
                            dv_eq2=float(q["dv_sp"][0]), t_eq8_d=float(A_["t_spiral_d"][0])))
    return out

def main():
    os.makedirs(B.OUT, exist_ok=True); res = []
    dv_edel = 1e3 * abs(B.V_LEO - B.V_MOONORB); dv_llo = 1e3 * B.V_LLO
    for c in cases():
        t0 = time.time(); r = propagate(c["m0"], c["F"], c["ve"])
        c.update({k: r[k] for k in ("dv1", "dv2", "dv", "t1_d", "t2_d", "t_d", "e_final", "mf", "steps")})
        c["ratio"] = c["dv"] / c["dv_eq2"]; c["t_ratio"] = c["t_d"] / c["t_eq8_d"]
        c["ratio_leg1"] = c["dv1"] / dv_llo; c["ratio_leg2"] = c["dv2"] / dv_edel; c["cpu_s"] = time.time() - t0
        res.append(c)
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in c.items()}, flush=True)
    # checks: Moon phase at the start of leg 2, and integration step
    c = [x for x in res if x["Pe_MW"] == 2.0 and x["m_ret_t"] == 5.0][0]; chk = {}
    for off in (90.0, 60.0):
        r = propagate(c["m0"], c["F"], c["ve"], offset_deg=off); chk[f"offset_{off:g}"] = dict(dv=r["dv"], t_d=r["t_d"], ratio=r["dv"] / c["dv_eq2"])
    r = propagate(c["m0"], c["F"], c["ve"], npo=800); chk["npo_800"] = dict(dv=r["dv"], t_d=r["t_d"], rel_dv=r["dv"] / c["dv"] - 1)
    print("checks", chk)
    json.dump(dict(cases=res, checks=chk, dv_llo=dv_llo, dv_edelbaum=dv_edel), open(os.path.join(B.OUT, "lowthrust_check.json"), "w"), indent=1, default=float)
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(6.8, 3.0))
    for pe, mk in ((0.5, "o"), (2.0, "s"), (5.0, "^")):
        xs = [x for x in res if x["Pe_MW"] == pe]
        axs[0].plot([x["m_ret_t"] for x in xs], [x["ratio"] for x in xs], mk + "-", label=f"{pe:g} MW$_e$")
        axs[1].plot([x["m_ret_t"] for x in xs], [x["t_ratio"] for x in xs], mk + "-", label=f"{pe:g} MW$_e$")
    axs[0].axhspan(1.00, 1.08, color=B.C["g"], alpha=0.15); axs[0].axhline(1.03, color=B.C["g"], ls=":", lw=0.8)
    axs[0].set_ylabel("Propagated / Eq. (2) $\\Delta v$"); axs[0].set_title("(a) implied $f_{lt}$ (band: prior)", fontsize=9)
    axs[1].set_ylabel("Propagated / Eq. (8) return time"); axs[1].set_title("(b) return time", fontsize=9)
    for ax in axs:
        ax.set_xlabel("Return payload [t]"); ax.legend(frameon=False, fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(B.OUT, "figS1_lowthrust.png"), dpi=300, bbox_inches="tight")

if __name__ == "__main__":
    main()
