---
title: "Architecture Trade-Offs for Reusable Bimodal Nuclear Propulsion in Cislunar Transportation: A Probabilistic Mission Analysis"
---

Leon Sandler^\*^

*Independent Researcher, Northbrook, Illinois, USA*

^\*^Corresponding author. E-mail: sandler.leon@gmail.com. ORCID: 0009-0007-4584-808X.

# Abstract

A reusable shuttle between low Earth orbit (LEO) and low lunar orbit can use one fission core both to heat hydrogen for high-thrust burns and to power a low-thrust electric return. This study compares such a bimodal vehicle with a thermal-only nuclear shuttle and an all-propulsive chemical shuttle under identical mission requirements, using a Monte Carlo mission model ($N = 2\times10^{5}$). Velocity changes come from patched-conic translunar trajectories and an Edelbaum low-thrust return, boil-off is charged over the full storage exposure, and a fleet model meets an annual delivery requirement. At 440 kN and 2 MW~e~, initial mass in LEO is 217 t (5–95%: 183–269 t) for the bimodal vehicle and 201 t (170–243 t) for the thermal-only vehicle; the chemical shuttle needs 644 t and closes in 84% of samples. The bimodal vehicle uses less hydrogen per round trip in 66% of samples, but its 149 d return makes the fleet 2.3–2.5 times larger for the same delivery rate, so ten-year LEO mass per delivered tonne is similar (2.84 versus 2.89 t/t). The electric mode turns the core down to 0.4% of rated power and dominates burnup by a factor of about 33. Core life becomes a stated qualification requirement.

# Nomenclature

| Symbol | Definition |
|:--|:--|
| $C$, $C_{50}$ | hot-hydrogen life capacity of a core and its median, min |
| $D_1$ | fatigue damage per round trip |
| $F$, $F_e$ | thermal-mode thrust and electric-mode thrust, N |
| $f_b$ | fraction of stored hydrogen lost to boil-off |
| $f_{lt}$ | low-thrust steering and third-body factor |
| $g_0$ | standard gravity, 9.80665 m/s^2^ |
| $I_{sp,t}$, $I_{sp,e}$ | thermal- and electric-mode specific impulse, s |
| $k_t$, $f_r$ | tank fraction and unusable residual fraction |
| $m_d$, $m_{fix}$ | vehicle dry mass and its hydrogen-independent part, kg |
| $m_{out}$, $m_{ret}$ | outbound and return payload, kg |
| $M_0$ | initial mass in LEO (IMLEO), kg |
| $n_c$ | round trips per nuclear core |
| $P_{th}$, $P_e$ | thermal rating and electric power, W |
| $Q$ | annual delivery requirement to low lunar orbit, t/yr |
| $R(n)$ | probability that a core survives $n$ round trips |
| $r_b$ | residual boil-off rate, fraction per 30 d |
| $t_{hot}$ | full-power burn time per round trip, min |
| $t_{sp}$ | electric return spiral duration, d |
| $\alpha_{pcs}$, $\alpha_{thr}$ | specific mass of power conversion with radiator, and of thrusters with power processing, kg/kW~e~ |
| $\Delta i$ | plane change on the low-thrust return, deg |
| $\Delta v$ | velocity change, m/s |
| $\varepsilon$ | thermal-to-electric turndown ratio |
| $\eta_c$, $\eta_e$, $\eta_n$ | conversion, thruster and nozzle efficiency |
| $\lambda$ | finite-burn loss factor |

# I. Introduction

Chemical propulsion caps specific impulse near 450 s [1]. This limits the mass that reusable vehicles can move between Earth orbit and lunar orbit. Nuclear thermal propulsion (NTP) heats hydrogen in a fission core and gives 850–900 s at high thrust. The Rover/NERVA programme demonstrated this at ground-test level [2], and it has since been studied for human exploration [3,4]. Recent cislunar studies have compared NTP with LOX/LH~2~ transportation [5,6], examined the complementary roles of nuclear electric and nuclear thermal propulsion [7], and assessed NTP for sustainable cislunar exploration [8].

Bimodal concepts use the same reactor twice. A thermal mode performs short propulsive burns. An electric mode feeds a closed Brayton or Rankine converter that powers electric thrusters [9–11]. The architectural case is attractive, but three questions are rarely answered together and under the same requirements.

1. Does the second mode lower the mass and propellant that must be launched, once the trajectories, the longer cycle time of a low-thrust return and the boil-off during that return are counted?
2. How large a fleet does the slow return require for a given delivery rate?
3. What do the two modes demand of the core: turndown range, decay-heat handover, burnup and hot-hydrogen life?

This paper answers these questions with a probabilistic mission analysis of three reusable architectures flying the same mission:

- a bimodal NTP/NEP shuttle;
- a thermal-only NTP shuttle;
- an all-propulsive LOX/LH~2~ shuttle.

All three operate between an 800 km nuclear-safe LEO and a 100 km low lunar orbit (LLO).

The contributions are the following:

- **Trajectory-derived velocity budgets.** Impulsive burns use a patched-conic translunar transfer. The return uses a lunar escape spiral plus an Edelbaum transfer with plane change.
- **Boil-off over the full exposure.** The electric-mode propellant is stored throughout the transfer, the lunar-orbit stay and the spiral, and boil-off is charged over that whole period.
- **Corrected closure criterion.** A 1,500 t non-closure limit is applied to IMLEO for every architecture.
- **Fleet model.** All three architectures are compared at the same annual delivery requirement, including core and engine replacement.
- **Core life as a requirement.** Core life is treated as a requirement to be demonstrated, not as an assumed constant.

Every number in this paper is generated by one open-source script, with fixed seeds.

# II. Reference Architecture and Mission

## A. Bimodal Concept

A single high-assay low-enriched uranium core feeds two paths (Fig. 1).

- **Thermal mode.** Liquid hydrogen (LH~2~) flows through the core at full power, reaches about 2,700 K and expands through a nozzle at $I_{sp,t}$ of 850–900 s.
- **Electric mode.** The hydrogen flow is reduced to a trickle. Core heat goes to a closed Brayton or Rankine loop, which delivers megawatts of electric power to magnetoplasmadynamic or ion thrusters at $I_{sp,e}$ of 2,000–5,000 s.

The electric-mode propellant is hydrogen drawn from the common tanks. This choice couples the electric return to the boil-off model.

![**Fig. 1** Bimodal reactor architecture: one core, two propulsion paths. The mode switch implies a power turndown of order 0.1–1% of the thermal rating.](../../code/out/fig1_schematic.png){width=6.2in}

## B. Mission and Comparison Rules

Each shuttle performs the same round trip.

1. Leave LEO (800 km) with an outbound payload $m_{out}$.
2. Perform translunar injection (TLI) and lunar orbit insertion (LOI).
3. Stay in LLO for a parking time $t_p$.
4. Return to LEO with a return payload $m_{ret}$.
5. Be refuelled and turned around.

The bimodal shuttle returns under electric propulsion. The thermal-only and chemical shuttles return propulsively, including LEO capture. Crew, if carried, returns by separate means; the electric spiral is for uncrewed operation only (Section V.E).

All architectures share the same payloads, parking time, transfer time, tank technology and boil-off rate, and all are compared at the same annual delivery requirement $Q$ (Section III.F). An expendable one-way chemical stage is reported as a lower bound for the outbound leg alone.

# III. Methods

## A. Velocity Budgets from Trajectories

**Translunar leg.** The translunar leg is a coplanar patched-conic ellipse with perigee at 800 km altitude. For a sampled transfer time $t_{tr}$, the apogee radius is found such that lunar distance is reached in time $t_{tr}$ (Kepler's equation). This gives the TLI velocity change and the hyperbolic excess speed at the Moon. LOI into a circular 100 km orbit is

$$\Delta v_{LOI} = \sqrt{v_\infty^{2} + \frac{2\mu_M}{r_l}} - \sqrt{\frac{\mu_M}{r_l}} + \Delta v_{tcm} \qquad (1)$$

with $\Delta v_{tcm}$ a midcourse and targeting allowance.

**Low-thrust return.** The return has two parts:

- a lunar escape spiral, whose cost is approximated by the LLO circular speed $V_{LLO}$;
- an Edelbaum transfer [12] from the Moon's orbital speed $V_M$ to the LEO speed $V_{LEO}$, with plane change $\Delta i$.

$$\Delta v_{sp} = f_{lt}\left[V_{LLO} + \sqrt{V_M^{2} + V_{LEO}^{2} - 2V_M V_{LEO}\cos\!\left(\tfrac{\pi}{2}\Delta i\right)}\right] \qquad (2)$$

The factor $f_{lt}$ covers steering losses and third-body effects. Impulsive finite-burn losses are represented by a factor $\lambda$ applied to TLI.

## B. Mission Closure

For each burn, the rocket equation gives $m_i/m_f=\exp[\Delta v/(g_0 I_{sp})]$ [1]. For the bimodal vehicle the return leg is closed first. The electric propellant burned is

$$m_e = (m_d+m_{ret})\left[\exp\!\left(\frac{\Delta v_{sp}}{g_0 I_{sp,e}}\right)-1\right] \qquad (3)$$

This propellant is stored from departure until it is used. Its exposure is the transfer time, plus the parking time, plus on average half the spiral. The loaded amount is therefore $m_e/(1-f_b)$, with

$$f_b = 1-\exp\!\left[-\frac{r_b}{30\ \mathrm{d}}\left(t_{tr}+t_p+\tfrac{1}{2}t_{sp}\right)\right] \qquad (4)$$

Here $t_{sp}$ is itself a function of $m_e$ (Eq. 8), so Eq. (4) enters the fixed-point iteration. The outbound leg gives

$$M_0 = M_2\exp\!\left(\frac{\Delta v_{LOI}}{g_0 I_{sp,t}}\right)\exp\!\left(\frac{(1+\lambda)\Delta v_{TLI}}{g_0 I_{sp,t}}\right), \qquad M_2 = m_d + m_{out} + \frac{m_e}{1-f_b} \qquad (5)$$

The dry mass grows with the hydrogen load through the tanks, so the system is closed by fixed-point iteration on

$$m_d = m_{fix} + (k_t+f_r)\,M_{LH_2} \qquad (6)$$

The hydrogen-independent part of the dry mass is

$$m_{fix} = \frac{F}{g_0\,\mathrm{TWR}} + m_{sh} + m_{bim} + m_{str} + (\alpha_{pcs}+\alpha_{thr})P_e \qquad (7)$$

Its terms are the engine, shield extras, bimodal loops and controls, structure, and the electric-mode hardware.

**Thermal-only and chemical shuttles.** These close with the same structure. Their propulsive return is stored for the transfer, the parking time and the return transfer. The chemical shuttle uses its own specific impulse, tank fraction and engine mass.

**Closure criterion.** A round trip is declared not to close when its IMLEO exceeds 1,500 t, or when the fixed point does not converge. The earlier version of the model compared this limit with the propellant mass instead of IMLEO; that error is corrected here.

## C. Reactor-Side Relations

**Thermal rating.** The thermal rating follows from jet power, $P_{th}=F g_0 I_{sp,t}/(2\eta_n)$, with $\eta_n=0.95$. In electric mode the core supplies $P_e/\eta_c$ of heat, so the turndown ratio is $\varepsilon=P_e/(\eta_c P_{th})$.

**Electric mode.** Electric thrust and spiral duration are

$$F_e=\frac{2\eta_e P_e}{g_0 I_{sp,e}}, \qquad t_{sp}=\frac{m_e (g_0 I_{sp,e})^{2}}{2\eta_e P_e} \qquad (8)$$

**Decay heat.** Decay heat after a 1,200 s burn follows the Way–Wigner relation [13], $P_d/P_{th}=0.0622[t^{-0.2}-(t+T)^{-0.2}]$. The energy removed between 10 s and 600 s after shutdown is carried away by cooldown hydrogen with a usable enthalpy sink $\Delta h_c$. The relation is used to size the effect, not for thermal design.

**Radiation belts.** The velocity change spent between 1,000 and 40,000 km altitude sets the time inside the belts, which is a fraction of the spiral time [12,14].

## D. Core-Life Model

Two life-limiting mechanisms are represented.

**Thermal-cycling fatigue.** Each round trip applies two full-power cycles and one reduced-amplitude electric-mode ramp, with amplitude ratio 0.25 and exponent 2. The fatigue damage per round trip is $D_1=(2+0.25^{2})/N_f$, where $N_f$ is a lognormal cycles-to-failure variable [15] with median 120 and log-standard deviation 0.7.

**Hot-hydrogen exposure.** Cumulative exposure, which drives corrosion and fission-product transport, is limited by a lognormal capacity $C$ with log-standard deviation 0.5.

The core survives $n$ round trips with probability

$$R(n)=\Pr\left[nD_1<1 \ \wedge\ n\,t_{hot}<C\right] \qquad (9)$$

No qualified value of $C$ exists for a bimodal core. The model is therefore inverted to give the median capacity $C_{50}$ that must be demonstrated to certify a stated number of round trips.

## E. Uncertainty Model and Verification

**Inputs and sampling.** Twenty-eight inputs are sampled independently (Table 1). They are conceptual-design priors chosen to span the source concept and published ranges, not qualified data. The Monte Carlo method uses $N=2\times10^{5}$ samples with a fixed seed (20261023).

**Sensitivity.** Sensitivities are Spearman rank correlations [16].

**Verification.** Verification has four parts:

- the trajectory table is checked against closed-form Hohmann values;
- the convergence of the mean is checked at the $N^{-1/2}$ rate;
- the Monte Carlo standard deviation is compared with first-order delta-method propagation using central-difference gradients at the input means;
- version 1 of the model, which used sampled velocity changes, is kept in the repository and reproduces its published results exactly.

**Table 1** Principal input priors (full list in the code). TN: truncated normal (mean, s.d.; bounds); Tri: triangular (min, mode, max); LN: lognormal (median, log-s.d.).

| Input | Distribution | Unit |
|:--|:--|:--|
| Thermal $I_{sp,t}$ | TN (880, 25; 800–950) | s |
| Electric $I_{sp,e}$ | Tri (2000, 3500, 5000) | s |
| Thruster efficiency $\eta_e$ | TN (0.50, 0.07; 0.30–0.70) | – |
| Conversion efficiency $\eta_c$ | TN (0.25, 0.03; 0.15–0.35) | – |
| $\alpha_{pcs}$ (converter + radiator) | LN (8.0, 0.35) | kg/kW~e~ |
| $\alpha_{thr}$ (thruster + PPU) | LN (1.5, 0.30) | kg/kW~e~ |
| Engine thrust/weight | TN (3.0, 0.5; 1.8–4.5) | – |
| LH~2~ tank fraction $k_t$ | TN (0.20, 0.03; 0.12–0.30) | – |
| Residual boil-off $r_b$ | LN (0.004, 0.6) | per 30 d |
| Lunar-orbit stay $t_p$ | Tri (14, 45, 180) | d |
| Translunar transfer time $t_{tr}$ | Tri (3.0, 3.5, 4.5) | d |
| Finite-burn loss $\lambda$ | Tri (0.01, 0.04, 0.10) | – |
| Midcourse + targeting $\Delta v_{tcm}$ | Tri (20, 50, 100) | m/s |
| Return plane change $\Delta i$ | Tri (0, 5, 15) | deg |
| Low-thrust factor $f_{lt}$ | Tri (1.00, 1.03, 1.08) | – |
| Outbound payload $m_{out}$ | TN (40, 3; 32–48) | t |
| Return payload $m_{ret}$ | Tri (0, 5, 15) | t |
| Chemical $I_{sp}$ | TN (450, 8; 420–470) | s |
| Chemical tank fraction | TN (0.12, 0.02; 0.07–0.20) | – |
| LEO turnaround | TN (30, 8; 10–60) | d |
| Round trips per core $n_c$ | Tri (3, 7, 13) | – |
| Round trips per chemical engine set | Tri (10, 25, 50) | – |

The design point is $F=440$ kN (thermal rating 2.0 GW~t~) and $P_e=2.0$ MW~e~.

## F. Fleet Model

The architectures are compared at one annual delivery requirement $Q$ of outbound payload to LLO, over a 10-year campaign. For each sample:

- the number of trips per year is $Q/m_{out}$;
- the cycle time is transfer + stay + return + turnaround;
- the fleet size is the trips per year times the cycle time, divided by 365 d and rounded up;
- the recurring LEO mass per year is the propellant per trip times the trips, plus the engines or cores replaced after every $n_c$ round trips (chemical engines after their own service life).

The 10-year LEO mass per delivered tonne is the fleet's dry mass plus ten years of recurring mass, divided by ten years of deliveries. Because the return leg of the bimodal vehicle takes months, its fleet is larger for the same $Q$. This is the main quantity that the earlier single-vehicle comparison omitted.

# IV. Results

## A. Velocity Budgets and Verification

**Trajectory budgets.** For transfer times of 3.0–4.5 d the TLI velocity change is 2,998 m/s (5–95%: 2,992–3,007 m/s) and the LOI velocity change, including the targeting allowance, is 912 m/s (874–960 m/s). The low-thrust return budget is 8,376 m/s (8,177–8,625 m/s). It comprises the LLO speed of 1,634 m/s plus an Edelbaum transfer of 6,434 m/s without plane change and 6,531 m/s with 15°, scaled by $f_{lt}$.

**Benchmark checks.**

- The trajectory table reproduces the closed-form Hohmann values to machine precision: 4.99 d transfer, TLI 2,989.6 m/s, LOI 821.1 m/s.
- The Monte Carlo mean IMLEO converges at the $N^{-1/2}$ rate. Its standard error at $N=2\times10^{5}$ is 0.06 t (Fig. 6c).
- The delta-method standard deviation of the bimodal IMLEO is 24.4 t, against 26.5 t from the simulation (8%). The deterministic IMLEO at the mean inputs is 215.7 t, against a Monte Carlo mean of 220.6 t. Both differences are the signature of the mild convexity of the exponential closure.

## B. Mass Closure and Propellant

Table 2 and Fig. 2 compare the architectures.

- **IMLEO.** The bimodal shuttle has a median IMLEO of 217 t (183–269 t), against 201 t (170–243 t) for the thermal-only shuttle. The bimodal vehicle is lighter in only 22% of samples, because it carries 72 t of dry mass against 50 t.
- **Chemical shuttle.** The chemical round trip closes in 84.3% of samples, with a median of 644 t among those that close.
- **One-way stage.** An expendable one-way chemical stage needs 157 t for the outbound leg alone.

![**Fig. 2** Distribution of initial mass in LEO for the three architectures (N = 2×10^5^). Dashed lines are medians; the chemical distribution includes only closing samples.](../../code/out/fig2_imleo.png){width=6.2in}

**Table 2** Mission closure at the design point: median (5th–95th percentile).

| Quantity | Bimodal NTP/NEP | NTP-only | Chemical round trip |
|:--|:--:|:--:|:--:|
| IMLEO, t | 217 (183–269) | 201 (170–243) | 644 (380–1,271)^a^ |
| Dry mass, t | 72 (58–92) | 50 (40–63) | 82 (42–177)^a^ |
| Propellant per round trip, t | 105 (85–138) | 111 (91–139) | 522 (298–1,054)^a^ |
| Stored-propellant boil-off, % | 2.0 (0.7–5.9) | 1.1 (0.3–3.5) | 1.1 (0.3–3.5) |
| Cycle time, d | 263 (189–358) | 112 (65–185) | 112 (65–185) |

^a^Conditional on closure (84.3% of samples).

**Propellant split.** The bimodal vehicle needs 105 t of hydrogen per round trip against 111 t for the thermal-only vehicle, and less in 66% of samples. Of the 105 t:

- 81 t is burned in the thermal mode;
- 22 t (15–37 t) is stored for the electric return, which is why its boil-off fraction is about twice that of the thermal-only vehicle;
- the remainder is the cooldown hydrogen of Section IV.D.

The tank volume is 1,484 m^3^ (1,199–1,953 m^3^).

**Repaying the dry-mass penalty.** The saving repays the extra dry mass within 5, 10 and 20 round trips in 55%, 60% and 63% of samples, respectively. In the remaining 34% the bimodal vehicle never saves propellant.

## C. Fleet Level

Fig. 7 and Table 3 give the fleet comparison.

- **Cycle time.** The bimodal cycle is 263 d against 112 d, because of the 149 d (102–219 d) electric return.
- **Fleet size.** The bimodal fleet is larger in 94% of samples at $Q=100$ t/yr and in all samples from 250 t/yr upward. At $Q=1,000$ t/yr it needs 19 vehicles against 8.
- **Ten-year LEO mass per delivered tonne.** This is nearly the same for the two nuclear architectures: 2.84 t/t (2.27–3.76) against 2.89 t/t (2.34–3.66) at $Q=250$ t/yr. The bimodal value is lower in 57% of samples and is almost independent of $Q$. The chemical shuttle needs 13.2 t/t (7.5–26.6), about 4.6 times more.

The bimodal propellant saving is therefore almost exactly offset by the dry mass of the extra vehicles. What remains is a question of fleet size, power-conversion cost and operations, not of launched mass.

![**Fig. 7** Fleet comparison under one annual delivery requirement to LLO: (a) vehicles in service; (b) 10-year LEO mass per tonne delivered (median lines, 5–95% bands). NTP-only and chemical fleets coincide in panel (a) because their cycle times are identical.](../../code/out/fig7_fleet.png){width=6.4in}

**Table 3** Fleet comparison: median (5th–95th percentile).

| $Q$, t/yr | Vehicles: bimodal | Vehicles: NTP-only | LEO t/t: bimodal | LEO t/t: NTP-only | LEO t/t: chemical |
|:--:|:--:|:--:|:--:|:--:|:--:|
| 100 | 2 (2–3) | 1 (1–2) | 2.86 (2.28–3.78) | 2.90 (2.35–3.67) | 13.2 (7.5–26.7) |
| 250 | 5 (4–7) | 2 (2–4) | 2.84 (2.27–3.76) | 2.89 (2.34–3.66) | 13.2 (7.5–26.6) |
| 1,000 | 19 (13–26) | 8 (5–13) | 2.82 (2.26–3.74) | 2.88 (2.33–3.65) | 13.2 (7.5–26.6) |
| 2,000 | 37 (26–51) | 16 (9–26) | 2.82 (2.26–3.74) | 2.88 (2.33–3.65) | 13.2 (7.5–26.6) |

## D. Sensitivity and Design Trades

**IMLEO drivers** (Fig. 3):

| Input | Rank correlation with IMLEO |
|:--|:--:|
| Power-conversion specific mass $\alpha_{pcs}$ | 0.61 |
| Electric specific impulse | −0.48 |
| Tank fraction | 0.33 |
| Engine thrust-to-weight | −0.27 |
| Outbound payload | 0.23 |
| Thermal specific impulse | −0.18 |

**Return-time drivers.** The return time is driven by thruster efficiency (−0.58), electric specific impulse (+0.54) and $\alpha_{pcs}$ (+0.40). The technology that decides the bimodal vehicle is the converter and radiator, not the core.

![**Fig. 3** Spearman rank correlations for (a) IMLEO and (b) return spiral duration.](../../code/out/fig3_sensitivity.png){width=6.4in}

**Electric power trade.** Raising $P_e$ from 0.5 to 5 MW~e~ changes the median return time and IMLEO as follows (Fig. 4):

| $P_e$, MW~e~ | Return time, d | IMLEO, t |
|:--:|:--:|:--:|
| 0.5 | 450 | 178 |
| 2 | 149 | 217 |
| 5 | 88 | 296 |

The bimodal IMLEO equals the thermal-only median (201 t) at about 1.4 MW~e~, where the return takes about 200 d. There is no mass optimum in the range; $P_e$ is set by the acceptable cargo transit time.

**Thrust trade.** Raising the thermal thrust from 200 to 800 kN shortens the TLI burn from 42 to 14 min and raises IMLEO from 194 to 253 t.

![**Fig. 4** Electric-power trade at 440 kN: (a) IMLEO against $P_e$ with the thermal-only and chemical medians; (b) return spiral duration and time inside the 1,000–40,000 km belt envelope.](../../code/out/fig4_tradespace.png){width=6.4in}

## E. Reactor-Side Requirements

**Burn duration.** At 440 kN the TLI burn lasts 21.6 min (18.1–26.8 min) and the LOI burn 4.9 min. Only 24% of samples meet a 20 min limit. Holding TLI to 20 min needs 478 kN (402–592 kN), or roughly four 25 klbf-class engines (Fig. 6a).

**Turndown.** The electric mode needs 8.0 MW~t~ from a 2.0 GW~t~ core, a turndown to 0.40% (0.33–0.50%) of rated power, held for months. This sets the range needed for reactivity control, instrumentation and loop flow stability.

**Decay heat.** After a 20 min burn, decay heat is 1.25% of rated power at 1 min and 0.07% at 1 h. It falls to the electric-mode duty about 480 s after shutdown (Fig. 6b). Removing it takes 8.0 GJ per burn, or 1.1 t of cooldown hydrogen for the two burns at 14 MJ/kg, about 1% of the hydrogen load.

**Burnup partition.** The two thermal burns release about 37 MW~t~·d per trip. The electric return releases about 1,190 MW~t~·d (total 1,234 MW~t~·d, 5–95%: 823–1,897). The electric mode therefore dominates fission-product inventory and burnup by a factor of about 33. By contrast, the thermal-only shuttle imposes 50 MW~t~·d per trip but 36 min (30–45 min) of hot-hydrogen time, because it makes four burns.

**Belt residence.** The spiral spends 53% of its velocity change between 1,000 and 40,000 km altitude. That is 78 d (54–115 d), against 2.5 h for a direct crossing. The electric mode is therefore confined to uncrewed cargo, and the vehicle electronics must tolerate months of belt dose.

![**Fig. 6** Diagnostics: (a) TLI burn time against thermal thrust, with the 15–20 min band shaded; (b) Way–Wigner decay heat after a 20 min burn against the electric-mode thermal duty; (c) convergence of the Monte Carlo mean IMLEO with 95% confidence bars.](../../code/out/fig6_diagnostics.png){width=6.6in}

## F. Core Life as a Conditional Requirement

**Bimodal core.** The bimodal per-trip hot time is 26.5 min (22.3–32.9 min). Hot-hydrogen exposure is the first limit in more than 91% of samples for $C_{50}\le 480$ min (Table 4, Fig. 5). Certifying a given number of round trips requires:

| Round trips | $C_{50}$ at 95% reliability | $C_{50}$ at 99% reliability |
|:--:|:--:|:--:|
| 5 | 320 min | 460 min |
| 10 | 660 min | 1,060 min |

**Thermal-only core.** It burns hydrogen for 36 min per trip and needs 440 min and 880 min for five and ten trips at 95%. This uses the same fatigue model and is dominated by hot-hydrogen time.

**Bimodal burnup.** The bimodal core must in addition accumulate the electric-mode burnup: about 6,200 MW~t~·d for five trips and 12,300 MW~t~·d for ten. This is a fuel-qualification requirement that the thermal-only core does not have.

**Effect on fleet mass.** Core life matters little for launched mass. Across $n_c$ from 1 to 20 round trips per core, the bimodal fleet's 10-year LEO mass per tonne falls from 3.17 to 2.80 t/t, and the thermal-only fleet's from 3.21 to 2.85 t/t. The probability that the bimodal fleet is lighter stays at 57%. Core life therefore enters as a qualification and cost requirement, not as a mass driver.

**Table 4** Core survival and certified round trips against the median hot-hydrogen capacity $C_{50}$ (bimodal vehicle).

| $C_{50}$, min | $R(5)$ | $R(10)$ | $n$ at 95% | $n$ at 99% | Hot-time-limited, % |
|:--:|:--:|:--:|:--:|:--:|:--:|
| 120 | 0.42 | 0.06 | 1 | 1 | 99.8 |
| 240 | 0.87 | 0.41 | 3 | 2 | 98.5 |
| 480 | 0.993 | 0.87 | 7 | 5 | 91.2 |
| 960 | 0.9997 | 0.987 | 13 | 9 | 71.1 |

![**Fig. 5** Core survival probability: (a) against round trips for several median hot-hydrogen capacities; (b) certified round trips against capacity at 95% and 99% reliability. The shaded band marks 5–10 round trips.](../../code/out/fig5_reliability.png){width=6.4in}

# V. Discussion

## A. Where the Bimodal Concept Earns Its Place

**Launched mass.** Under identical requirements the bimodal shuttle does not reduce launched mass:

- it is heavier at first launch in 78% of samples;
- it saves about 6 t of hydrogen per round trip in two samples out of three;
- at fleet level the saving is absorbed by the extra vehicles that a 149 d return requires.

**Remaining advantages.** The case rests on operational value, not mass:

- a lower recurring hydrogen demand where propellant is the scarce resource;
- the ability to return heavy cargo slowly;
- a second, redundant use of the core, which can also supply power while parked.

The case strengthens with a converter and radiator lighter than 8 kg/kW~e~, and with return cargo that tolerates long transit. It weakens where fleet acquisition cost dominates. This matches the qualitative picture of complementary nuclear electric and thermal roles in cislunar space [7]. Here the conclusion is conditioned on the trajectory-derived budgets and the fleet requirement.

## B. Relation to Published Cislunar NTP Studies

Kumar et al. [8] assessed NTP for sustainable cislunar exploration. Reynolds et al. [5] and Schleicher et al. [7] compared NTP with chemical and NEP systems. The present model is not calibrated to those studies: their vehicle definitions, orbits and technology assumptions differ, and a like-for-like comparison would need their full input sets.

The benchmark adopted here is therefore internal and analytic:

- closed-form Hohmann budgets reproduced exactly;
- a delta-method check of the propagated variance;
- reproduction of the version 1 results by the archived version 1 code.

The comparisons in this paper are made between architectures under one set of assumptions. Relative results, such as the fleet ratio and the near-equal LEO mass per tonne, are more robust than absolute masses.

## C. Implications for Reactor Design

Four results bear on the core.

1. **The low-power regime drives the design.** The 0.4% turndown, combined with the 33-fold dominance of electric-mode burnup, makes the low-power regime the design-driving one for control, instrumentation, fuel inventory and shielding.
2. **Burn time sets core size.** The short burns that justify NTP for crew need about 480 kN, so burn time, not mass, sets core size or engine count.
3. **Decay heat is manageable.** Decay heat reaches the electric duty within minutes. The thermal-hydraulic handover is manageable, and the cooldown hydrogen is a minor budget item.
4. **Core life sets the test programme.** Core life of several hundred minutes of hot hydrogen, plus thousands of MW~t~·d of electric-mode burnup, sets the qualification programme. Coated carbide fuels are the established direction, and the hydrogen compatibility of silicon carbide at the highest temperatures should not be assumed.

## D. Safety Aspects Not Modelled

The reactor is launched cold and subcritical and operated only in a nuclear-safe orbit. Several aspects need separate safety analysis:

- re-entry criticality;
- disposal at end of life;
- crew proximity to an operating core (the shadow shield is carried only in the generic shield term);
- the non-proliferation benefit of HALEU.

## E. Limitations

- **Inputs.** The inputs are conceptual priors, not qualified data.
- **Core model.** The core is represented by mass and power relations; neutronics, thermal hydraulics and fuel behaviour are not solved.
- **Trajectories.** The trajectories are patched conic and coplanar. The Edelbaum return ignores the Moon's gravity beyond the escape-spiral allowance, which $f_{lt}$ partly absorbs.
- **Chemical comparator.** It is all-propulsive, without aerocapture, which would reduce its return burden.
- **Electric-mode propellant.** It is hydrogen; a noble-gas propellant would remove most of its boil-off but add a second propellant system.
- **Fleet model.** It counts mass, not cost, and assumes that vehicles are available when needed.
- **Reliability model.** It uses assumed fatigue and capacity distributions, so its output is a requirement statement, not a prediction.

# VI. Conclusions

A probabilistic mission analysis compared a bimodal NTP/NEP shuttle, a thermal-only NTP shuttle and a chemical shuttle flying the same cislunar mission. It used trajectory-derived velocity budgets, boil-off over the full storage exposure and a fleet model. Conditional on the stated priors:

1. At 440 kN and 2 MW~e~ the bimodal IMLEO is 217 t (183–269 t), against 201 t for the thermal-only shuttle and 644 t for a chemical shuttle that closes in 84% of samples.
2. The bimodal vehicle saves hydrogen per round trip in 66% of samples (105 against 111 t at the median). However, its 149 d return makes its fleet 2.3–2.5 times larger at any delivery rate. The 10-year LEO mass per delivered tonne is therefore nearly equal (2.84 against 2.89 t/t), and about 4.6 times lower than that of the chemical shuttle.
3. The electric mode requires stable operation at 0.4% of rated power and accounts for about 33 times the burnup of the thermal burns. It also spends 78 d in the radiation belts, which confines it to uncrewed cargo.
4. A 20 min TLI burn needs about 480 kN, and IMLEO is most sensitive to power-conversion specific mass.
5. Certifying 5 or 10 round trips at 95% reliability requires a median hot-hydrogen core life of 320 or 660 min. It also requires, for the bimodal core, qualification to about 6,000–12,000 MW~t~·d of burnup. Core life barely changes fleet mass; it is a qualification and cost requirement.

# Funding Sources

This research received no external funding.

# Declaration of Competing Interest

The author declares no competing interests.

# CRediT Authorship Contribution Statement

**Leon Sandler:** Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing – original draft, Writing – review and editing, Visualization.

# Use of Generative AI

An AI assistant (Claude, Anthropic) was used to help write and revise the simulation code and the text of this manuscript. The author reviewed and verified the code, the results and the text, and takes full responsibility for the content.

# Data Availability

The model (`bimodal_ntp_mc.py`), its fixed seeds, the results file and the figure scripts regenerate every number and figure in this paper with one command. They are archived at Zenodo, https://doi.org/10.5281/zenodo.25874010, and developed at https://github.com/sandlerleon/bimodal-ntp-cislunar-mc. The archived version 1 code (sampled velocity changes) is included for comparison.

# References

[1] Sutton, G. P., and Biblarz, O., *Rocket Propulsion Elements*, 9th ed., Wiley, Hoboken, NJ, 2017.

[2] Robbins, W. H., and Finger, H. B., "An Historical Perspective of the NERVA Nuclear Rocket Engine Technology Program," NASA CR-187154, 1991.

[3] Drake, B. G. (ed.), "Human Exploration of Mars Design Reference Architecture 5.0," NASA SP-2009-566, 2009.

[4] Gabrielli, R. A., and Herdrich, G., "Review of Nuclear Thermal Propulsion Systems," *Progress in Aerospace Sciences*, Vol. 79, 2015, pp. 92–113. https://doi.org/10.1016/j.paerosci.2015.09.001

[5] Reynolds, C., Joyner, C., Kokan, T., and Levack, D., "Nuclear Thermal Propulsion vs. LOX/LH2 Chemical Propulsion for Cislunar Architectures," *Nuclear and Emerging Technologies for Space (NETS 2023)*, American Nuclear Society, 2023, pp. 474–479. https://doi.org/10.13182/NETS23-41903

[6] Borowski, S. K., McCurdy, D. R., and Packard, T. W., "Nuclear Thermal Propulsion (NTP): A Proven Growth Technology for Human NEO/Mars Exploration Missions," *2012 IEEE Aerospace Conference*, IEEE, 2012, pp. 1–20. https://doi.org/10.1109/AERO.2012.6187301

[7] Schleicher, R., Back, C., and Burgess, G., "Roles of Nuclear Electric Propulsion and Nuclear Thermal Propulsion in Cislunar Space," *Nuclear and Emerging Technologies for Space (NETS 2024)*, American Nuclear Society, 2024, pp. 82–87. https://doi.org/10.13182/NETS24-44957

[8] Kumar, S., Thomas, L. D., and Cassibry, J. T., "Application of Nuclear Thermal Propulsion for Sustainable Cislunar Exploration," *Acta Astronautica*, Vol. 228, 2025, pp. 435–441. https://doi.org/10.1016/j.actaastro.2024.11.045

[9] Dudzinski, L., and Borowski, S., "Hybrid Bimodal Nuclear Thermal Rocket / Electric Propulsion Systems: Advanced Performance and Near Term Technologies," AIAA Paper 2002-3653, 2002. https://doi.org/10.2514/6.2002-3653

[10] Borowski, S. K., "'Bimodal' Nuclear Thermal Rocket (BNTR) Propulsion for an Artificial Gravity HOPE Mission to Callisto," *AIP Conference Proceedings*, Vol. 654, 2003, pp. 829–836. https://doi.org/10.1063/1.1541374

[11] Borowski, S. K., McCurdy, D. R., and Packard, T. W., "Conventional and Bimodal Nuclear Thermal Rocket (NTR) Artificial Gravity Mars Transfer Vehicle Concepts," AIAA Paper 2014-3623, 2014. https://doi.org/10.2514/6.2014-3623

[12] Edelbaum, T. N., "Propulsion Requirements for Controllable Satellites," *ARS Journal*, Vol. 31, No. 8, 1961, pp. 1079–1089. https://doi.org/10.2514/8.5723

[13] Way, K., and Wigner, E. P., "The Rate of Decay of Fission Products," *Physical Review*, Vol. 73, No. 11, 1948, pp. 1318–1330. https://doi.org/10.1103/PhysRev.73.1318

[14] Curtis, H. D., *Orbital Mechanics for Engineering Students*, 4th ed., Butterworth-Heinemann, Oxford, 2020.

[15] Manson, S. S., "Behavior of Materials under Conditions of Thermal Stress," NACA TN-2933, 1953.

[16] Saltelli, A., Ratto, M., Andres, T., Campolongo, F., Cariboni, J., Gatelli, D., Saisana, M., and Tarantola, S., *Global Sensitivity Analysis: The Primer*, Wiley, Chichester, 2008.
