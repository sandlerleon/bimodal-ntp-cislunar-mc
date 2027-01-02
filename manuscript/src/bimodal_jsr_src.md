---
title: "Architecture Trade-Offs for Reusable Bimodal Nuclear Propulsion in Cislunar Transportation: A Probabilistic Mission Analysis"
---

Leon Sandler^\*^

*Independent Researcher, Northbrook, Illinois, USA*

^\*^Corresponding author. Email: sandler.leon@gmail.com. ORCID: 0009-0007-4584-808X.

# Abstract

A reusable shuttle between a low Earth orbit (LEO) and a low lunar orbit can use one fission core both to heat hydrogen for high-thrust burns and to power a low-thrust electric return. This study compares such a bimodal vehicle with a thermal-only nuclear shuttle and a controlled all-propulsive chemical baseline under identical mission requirements in a Monte Carlo mission model. Velocity budgets come from patched-conic trajectories and an Edelbaum return, which numerical propagation reproduces within 3.4%; one-way mass bookkeeping reproduces a published single-launch tug study within 8%. At 440 kN and 2 MW~e~, the initial mass in LEO is 217 t for the bimodal vehicle and 201 t for the thermal-only vehicle. The bimodal vehicle uses less hydrogen per round trip in 66% of samples, but its electric return (149 d of thrusting, approximately 180 d elapsed with coast arcs) makes the fleet 2.3–2.5 times larger (2.6–3.0 times with the elapsed return time). The paired ten-year transportation mass overhead differs by a median of −2.2%; a saving of at least 5% occurs in 41% of samples (39% with the elapsed return time), governed mainly by converter specific mass and the acceptable return time. Including the delivered cargo, the nuclear fleets launch approximately 3.9 t per delivered tonne, approximately 3.7 times less than the chemical baseline.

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
| $M_0$, $M_p$ | initial mass in LEO (IMLEO) and propellant per round trip, kg |
| $n_c$ | round trips per nuclear core |
| $n_v$ | number of vehicles in the fleet |
| $P_{th}$, $P_e$ | thermal rating and electric power, W |
| $Q$ | annual delivery requirement to low lunar orbit, t/yr |
| $R(n)$ | probability that a core survives $n$ round trips |
| $r_b$ | residual boil-off rate, fraction per 30 d |
| $T_{max}$ | maximum acceptable return time of the cargo, d |
| $t_{hot}$ | full-power burn time per round trip, min |
| $t_{sp}$ | thrusting time of the electric return spiral, d |
| $\alpha_{pcs}$, $\alpha_{thr}$ | specific mass of power conversion with radiator, and of thrusters with power processing, kg/kW~e~ |
| $\Delta i$ | plane change on the low-thrust return, deg |
| $\Delta v$ | velocity change, m/s |
| $\Delta\Omega$ | paired difference in $\Omega$, bimodal minus thermal-only, t/t |
| $\varepsilon$ | thermal-to-electric turndown ratio |
| $\eta_c$, $\eta_e$, $\eta_n$ | conversion, thruster and nozzle efficiency |
| $\lambda$ | finite-burn loss factor |
| $\Omega$ | ten-year transportation mass overhead: LEO mass per delivered tonne, cargo excluded, t/t |

# I. Introduction

Chemical propulsion caps specific impulse near 450 s [1]. This limits the mass that reusable vehicles can move between Earth orbit and lunar orbit. Nuclear thermal propulsion (NTP) heats hydrogen in a fission core and gives 850–900 s at high thrust. The Rover/NERVA program demonstrated this at the ground-test level [2], and it has since been studied for human exploration [3,4]. Recent cislunar studies have compared NTP with LOX/LH~2~ transportation [5,6], examined the complementary roles of nuclear electric and nuclear thermal propulsion [7], and assessed NTP for sustainable cislunar exploration [8].

Bimodal concepts use the same reactor twice. A thermal mode performs short propulsive burns. An electric mode feeds a closed Brayton or Rankine converter that powers electric thrusters [9–11]. The architectural case is attractive, but three questions are rarely answered together and under the same requirements.

1. Does the second mode lower the mass and propellant that must be launched, once the trajectories, the longer cycle time of a low-thrust return and the boil-off during that return are counted?
2. How large a fleet does the slow return require for a given delivery rate, and under which technology and operational conditions does the bimodal architecture save a meaningful amount of launched mass?
3. What do the two modes demand of the core: turndown range, decay-heat handover, burnup and hot-hydrogen life?

This paper answers these questions with a probabilistic mission analysis of three reusable architectures flying the same mission:

- a bimodal NTP/NEP shuttle;
- a thermal-only NTP shuttle;
- an all-propulsive LOX/LH~2~ shuttle, used as a controlled baseline.

All three operate between an assumed 800 km operational parking orbit in LEO, subject to nuclear safety assessment, and a 100 km low lunar orbit (LLO).

The contributions are as follows:

- **Trajectory-derived velocity budgets.** Impulsive burns use a patched-conic translunar transfer. The return uses a lunar escape spiral plus an Edelbaum transfer with plane change, checked against numerically propagated spirals.
- **External benchmark.** The one-way velocity and mass bookkeeping is compared with a published single-launch NTP and chemical tug study [12]. The round-trip and fleet results have no external counterpart.
- **Boil-off over the full exposure.** The electric-mode propellant is stored throughout the transfer, the lunar-orbit stay and the spiral, and boil-off is charged over that whole period.
- **Fleet model.** All three architectures are compared at the same annual delivery requirement, including core and engine replacement, with the transportation mass overhead separated from the delivered cargo.
- **Architecture selection envelope.** The paired fleet-level difference between the bimodal and thermal-only shuttles is mapped against the converter specific mass, thruster efficiency, boil-off, return cargo, annual demand and acceptable return time.
- **Core life as a requirement.** Core life is treated as a requirement to be demonstrated, not as an assumed constant.

Every number in this paper is generated by open-source scripts with fixed seeds.

# II. Reference Architecture and Mission

## A. Bimodal Concept

A single high-assay low-enriched uranium core feeds two paths ({F:schematic}).

- **Thermal mode.** Liquid hydrogen (LH~2~) flows through the core at full power, reaches approximately 2,700 K and expands through a nozzle at $I_{sp,t}$ of 850–900 s.
- **Electric mode.** The hydrogen flow is reduced to a trickle. Core heat goes to a closed Brayton or Rankine loop, which delivers megawatts of electric power to magnetoplasmadynamic or ion thrusters at $I_{sp,e}$ of 2,000–5,000 s.

The electric-mode propellant is hydrogen drawn from the common tanks. This choice couples the electric return to the boil-off model.

![**{F:schematic}** Bimodal reactor architecture: one core, two propulsion paths. The mode switch implies a power turndown of order 0.1–1% of the thermal rating.](../../code/out/fig1_schematic.png){width=6.2in}

## B. Mission and Comparison Rules

Each shuttle performs the same round trip.

1. Leave LEO (800 km) with an outbound payload $m_{out}$.
2. Perform translunar injection (TLI) and lunar orbit insertion (LOI).
3. Stay in LLO for a parking time $t_p$.
4. Return to LEO with a return payload $m_{ret}$.
5. Be refuelled and turned around.

The bimodal shuttle returns under electric propulsion. The thermal-only and chemical shuttles return propulsively, including LEO capture. Crew, if carried, returns by separate means; the electric mode is assumed in this study to be restricted to uncrewed cargo (Section IV.H).

All architectures share the same payloads, parking time, transfer time, tank technology and boil-off rate, and all are compared at the same annual delivery requirement $Q$ (Section III.F). The chemical shuttle is therefore a controlled baseline: it differs from the nuclear shuttles only in its propulsion. It is not representative of all chemical architectures, and Section IV.F reports variants with aerocapture, separate oxygen and hydrogen boil-off, and lunar oxygen. An expendable one-way chemical stage is reported as a lower bound for the outbound leg alone.

# III. Methods

## A. Velocity Budgets from Trajectories

**Translunar leg.** The translunar leg is a coplanar patched-conic ellipse with perigee at 800 km altitude. For a sampled transfer time $t_{tr}$, the apogee radius is found such that the lunar distance is reached in time $t_{tr}$ (Kepler's equation). This gives the TLI velocity change and the hyperbolic excess speed at the Moon. LOI into a circular 100 km orbit is

$$\Delta v_{LOI} = \sqrt{v_\infty^{2} + \frac{2\mu_M}{r_l}} - \sqrt{\frac{\mu_M}{r_l}} + \Delta v_{tcm} \qquad (1)$$

with $\Delta v_{tcm}$ a midcourse and targeting allowance.

**Low-thrust return.** The return has two parts:

- a lunar escape spiral, whose cost is approximated by the LLO circular speed $V_{LLO}$;
- an Edelbaum transfer [13] from the Moon's orbital speed $V_M$ to the LEO speed $V_{LEO}$, with plane change $\Delta i$.

$$\Delta v_{sp} = f_{lt}\left[V_{LLO} + \sqrt{V_M^{2} + V_{LEO}^{2} - 2V_M V_{LEO}\cos\!\left(\tfrac{\pi}{2}\Delta i\right)}\right] \qquad (2)$$

The factor $f_{lt}$ covers steering losses, third-body effects and the hand-over between the two parts. Impulsive finite-burn losses are represented by a factor $\lambda$ applied to TLI. Section III.G describes the numerical check of Eq. (2).

## B. Mission Closure

For each burn, the rocket equation gives $m_i/m_f=\exp[\Delta v/(g_0 I_{sp})]$ [1]. For the bimodal vehicle, the return leg is closed first. The electric propellant burned is

$$m_e = (m_d+m_{ret})\left[\exp\!\left(\frac{\Delta v_{sp}}{g_0 I_{sp,e}}\right)-1\right] \qquad (3)$$

This propellant is stored from departure until it is used. Its exposure is the transfer time plus the parking time plus, on average, half the spiral. The loaded amount is therefore $m_e/(1-f_b)$, with

$$f_b = 1-\exp\!\left[-\frac{r_b}{30\ \mathrm{d}}\left(t_{tr}+t_p+\tfrac{1}{2}t_{sp}\right)\right] \qquad (4)$$

Here, $t_{sp}$ is itself a function of $m_e$ (Eq. 8), so Eq. (4) enters the fixed-point iteration. The outbound leg gives

$$M_0 = M_2\exp\!\left(\frac{\Delta v_{LOI}}{g_0 I_{sp,t}}\right)\exp\!\left(\frac{(1+\lambda)\Delta v_{TLI}}{g_0 I_{sp,t}}\right), \qquad M_2 = m_d + m_{out} + \frac{m_e}{1-f_b} \qquad (5)$$

The dry mass grows with the hydrogen load through the tanks, so the system is closed by fixed-point iteration on

$$m_d = m_{fix} + (k_t+f_r)\,M_{LH_2} \qquad (6)$$

The hydrogen-independent part of the dry mass is

$$m_{fix} = \frac{F}{g_0\,\mathrm{TWR}} + m_{sh} + m_{bim} + m_{str} + (\alpha_{pcs}+\alpha_{thr})P_e \qquad (7)$$

Its terms are the engine, shield extras, bimodal loops and controls, structure, and electric-mode hardware.

**Thermal-only and chemical shuttles.** These close with the same structure. Their propulsive return is stored for the transfer, parking time and return transfer. The chemical shuttle uses its own specific impulse, tank fraction and engine mass.

**Closure criterion.** A round trip is declared not to close when its IMLEO exceeds 1,500 t or when the fixed point does not converge. The limit is applied to IMLEO for every architecture.

## C. Reactor-Side Relations

**Thermal rating.** The thermal rating follows from the jet power, $P_{th}=F g_0 I_{sp,t}/(2\eta_n)$, with $\eta_n=0.95$. In electric mode, the core supplies $P_e/\eta_c$ of heat, so the turndown ratio is $\varepsilon=P_e/(\eta_c P_{th})$.

**Electric mode.** The electric thrust and the thrusting time of the spiral are

$$F_e=\frac{2\eta_e P_e}{g_0 I_{sp,e}}, \qquad t_{sp}=\frac{m_e (g_0 I_{sp,e})^{2}}{2\eta_e P_e} \qquad (8)$$

**Decay heat.** The decay heat after a 1,200 s burn follows the Way–Wigner relation [14], $P_d/P_{th}=0.0622[t^{-0.2}-(t+T)^{-0.2}]$. The energy removed between 10 s and 600 s after shutdown is carried away by cooldown hydrogen with a usable enthalpy sink $\Delta h_c$. The relation is used to size the effect, not for thermal design.

**Radiation belts.** The velocity change between altitudes of 1,000 and 40,000 km sets the time inside the belts, which is a fraction of the spiral time [13,15].

## D. Core-Life Model

Two life-limiting mechanisms are represented.

**Thermal cycling fatigue.** Each round trip applies two full-power cycles and one reduced-amplitude electric-mode ramp, with an amplitude ratio of 0.25 and exponent of 2. The fatigue damage per round trip is $D_1=(2+0.25^{2})/N_f$, where $N_f$ is a lognormal cycles-to-failure variable [16] with a median of 120 and a log-standard deviation of 0.7.

**Hot-hydrogen exposure.** Cumulative exposure, which drives corrosion and fission-product transport, is limited by a lognormal capacity $C$ with a log-standard deviation of 0.5.

The core survives $n$ round trips with probability

$$R(n)=\Pr\left[nD_1<1 \ \wedge\ n\,t_{hot}<C\right] \qquad (9)$$

No qualified value of $C$ exists for a bimodal core. The model is therefore inverted to give the median capacity $C_{50}$ that a qualification program would have to demonstrate for a stated number of round trips. $R(n)$ is a technology requirement conditional on the assumed distributions, not a prediction of operational reliability.

## E. Uncertainty Model and Verification

**Inputs and sampling.** Twenty-eight inputs are sampled independently ({T:priors}). They are conceptual-design priors chosen to span the source concept and published ranges, not qualified data. The Monte Carlo method uses $N=2\times10^{5}$ samples with a fixed seed (20261023).

**Sensitivity.** Sensitivities are Spearman rank correlations [17].

**Verification.** Verification has four internal parts:

- the trajectory table is checked against closed-form Hohmann values;
- the convergence of the mean is checked at the $N^{-1/2}$ rate;
- the Monte Carlo standard deviation is compared with first-order delta-method propagation using central-difference gradients at the input means;
- version 1 of the model, which used sampled velocity changes, is kept in the repository and reproduces its published results exactly.

The numerical check of the low-thrust return and the external benchmark are described in Sections III.G and III.H.

**{T:priors}** Principal input priors (full list in the code). TN: truncated normal (mean, s.d.; bounds); Tri: triangular (min, mode, max); LN: lognormal (median, log-s.d.).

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

## F. Fleet Model and Transportation Mass Overhead

The architectures are compared at one annual delivery requirement $Q$ of outbound payload to LLO over a 10-year campaign. For each sample:

- the number of trips per year is $N_t = Q/m_{out}$;
- the cycle time is transfer + stay + return + turnaround;
- the fleet size $n_v$ is the trips per year times the cycle time, divided by 365 d and rounded up;
- the recurring LEO mass per year is the propellant per trip times the trips plus the engines or cores replaced after every $n_c$ round trips ($N_r = N_t/n_c$ replacements per year; chemical engines after their own service life).

The ten-year transportation mass overhead is the LEO mass launched to build and operate the fleet per tonne of cargo delivered:

$$\Omega = \frac{n_v\,(M_0 - M_p - m_{out}) + 10\,(N_t M_p + N_r m_{eng})}{10\,Q} \qquad (10)$$

$\Omega$ excludes the delivered cargo itself. The total LEO mass per delivered tonne, cargo included, is $\Omega + 1$. Because the return leg of the bimodal vehicle takes months, its fleet is larger for the same $Q$, and Eq. (10) charges that fleet's dry mass. The architectures are compared sample by sample through the paired difference

$$\Delta\Omega = \Omega_{bimodal} - \Omega_{NTP\text{-}only} \qquad (11)$$

which removes the input uncertainty that the two nuclear shuttles share.

## G. Numerical Check of the Low-Thrust Return

The two parts of Eq. (2) and the thrusting time of Eq. (8) are checked by numerical propagation for median vehicles at $P_e$ = 0.5, 2 and 5 MW~e~, each with the return payload at its mode (5 t) and maximum (15 t). The model is planar and Earth-centered, with the Moon in a circular orbit. Earth and Moon gravity act throughout, including the indirect term, so that the Earth perturbs the lunar escape spiral and the Moon perturbs the Earth spiral. Thrust is constant, and the mass decreases while thrusting.

- **Lunar escape.** From a 100 km circular lunar orbit, thrust is applied along the Moon-relative velocity until the Moon-relative energy reaches zero.
- **Earth spiral.** From a circular Earth orbit at lunar distance, 180° from the Moon (60° and 90° as checks), thrust is applied against the Earth-relative velocity until the osculating semimajor axis reaches the 800 km orbit. Whenever the eccentricity exceeds 0.05, thrust is restricted to the perigee half of the orbit, so that the spiral stays near-circular.

The integration is a fixed-fraction fourth-order Runge–Kutta with 400 steps per local orbital period. The hand-over between the two legs is patched as in Eq. (2); its cost is part of what $f_{lt}$ represents.

## H. External Benchmark

The one-way velocity and mass bookkeeping is compared with Harnack et al. [12]. That study sizes one NTP tug (900 s, 4,550 kg engine) or one LOX/LH~2~ tug (451 s, 510 kg engine) to fit a single launch vehicle and reports the payload that each can take from a 1,000 km, 28.5° orbit to a 100 km lunar orbit with a three-day transfer. It tabulates the velocity budget (TLI 3,288 m/s, lunar circularization 900 m/s, trans-Earth injection 927 m/s, Earth circularization 2,975 m/s) and the dry mass and usable propellant of each tug and gives payloads in bar charts, read here to approximately ±1 t.

Its vehicles are single-launch tugs, not reusable fleets, so only the common building blocks are compared:

- **Level 1, bookkeeping.** The payload is computed from the published dry mass, usable propellant, specific impulse and velocity budget with the rocket equation used in Eqs. (3)–(5).
- **Level 2, dry-mass model.** The dry mass of Eqs. (6)–(7), at the median priors of {T:priors} with the reference engine mass, replaces the published dry mass for three reference configurations (SLS Block 2, Starship and New Glenn).
- **Level 3, scaling.** The slope of the published dry mass against the propellant load is compared with $k_t + f_r$, and the Monte Carlo analysis is repeated with the LH~2~ tank fraction shifted to match it.

The round-trip results of the reference are compared in the same way. The fleet results of this paper have no counterpart in the reference and are not compared.

## I. Selection Envelope and Chemical Variants

**Selection envelope.** The distribution of $\Delta\Omega$ (Eq. 11) is reported with its 5–95% range, a bootstrap confidence interval of its median (1,000 resamples), and the probabilities of any saving and of a saving of at least 5% and 10% of $\Omega_{NTP\text{-}only}$. The 5% threshold is taken as the smallest difference that a conceptual-design model of this kind can resolve. The probability of a 5% saving is mapped over quintiles of $\alpha_{pcs}$ and $\eta_e$, and of $m_{ret}$ and $r_b$, and evaluated against $Q$. For the acceptable return time, two cases are distinguished.

- **Fixed power.** $P_e$ is fixed at 0.5, 1, 2, 3 or 5 MW~e~ before the uncertainties are resolved, as a spacecraft design would be. The probability is computed that the fleet saves at least 5% with a return shorter than $T_{max}$, and the best of these fixed powers is reported for each $T_{max}$.
- **Perfect-information upper bound.** $P_e$ is chosen separately for each sample, as if every uncertain input were known at design time. This bound is not an achievable operational strategy.

Both cases use the elapsed return time: the thrusting time of Eq. (8) multiplied by the propagated factor of Section IV.A, interpolated in $\ln P_e$, in the fleet cycle as well as in the $T_{max}$ test.

**Chemical variants.** Four variants of the chemical baseline are evaluated with the same samples:

- **LH~2~-only boil-off:** only the hydrogen fraction of the stored return propellant boils off (mixture ratio 5.5);
- **Aerocapture:** the return propulsive capture is replaced by aerocapture into LEO with a trim burn (Tri 50, 100, 200 m/s) and an aeroshell of Tri (0.10, 0.15, 0.25) of the returning mass;
- **Lunar oxygen:** the oxygen for the return burn is supplied in LLO, so only its hydrogen is launched from Earth (the oxygen plant and its delivery are not counted);
- **Aerocapture with lunar oxygen.**

Aerocapture is not applied to the nuclear shuttles, whose reactors are assumed to remain above the parking orbit.

# IV. Results

## A. Velocity Budgets and Verification

**Trajectory budgets.** For transfer times of 3.0–4.5 d, the TLI velocity change is 2,998 m/s (5–95%: 2,992–3,007 m/s), and the LOI velocity change, including the targeting allowance, is 912 m/s (874–960 m/s). The low-thrust return budget is 8,376 m/s (8,177–8,625 m/s). It comprises the LLO speed of 1,634 m/s plus an Edelbaum transfer of 6,434 m/s without plane change and 6,531 m/s with 15°, scaled by $f_{lt}$.

**Internal checks.**

- The trajectory table reproduces the closed-form Hohmann values to machine precision: 4.99 d transfer, TLI 2,989.6 m/s, LOI 821.1 m/s.
- The Monte Carlo mean IMLEO converges at the $N^{-1/2}$ rate (Section IV.H). Its standard error at $N=2\times10^{5}$ is 0.06 t.
- The delta-method standard deviation of the bimodal IMLEO is 24.4 t, against 26.5 t from the simulation (8%). The deterministic IMLEO at the mean inputs is 215.7 t, against a Monte Carlo mean of 220.6 t. Both differences are the signature of the mild convexity of the exponential closure.

**Propagated low-thrust return** ({F:lt}).

- **Earth spiral.** The propagated velocity change is 6,415–6,421 m/s, 0.2–0.3% below the Edelbaum value of 6,434 m/s.
- **Lunar escape.** The escape spiral needs 1,373–1,445 m/s, 12–16% less than $V_{LLO}$ (1,634 m/s). The spiral reaches zero lunar energy before it has spent the full circular speed, helped by the Earth's tide.
- **Total.** The propagated return needs 2.5–3.4% less velocity change than Eq. (2) with $f_{lt}=1$. The prior on $f_{lt}$ (1.00–1.08) is therefore conservative and leaves 3–11% for the hand-over between the legs, which is not propagated. Moving the starting Moon phase from 180° to 60° or 90° changes the total by less than 0.7%; halving the step changes it by 0.006%.
- **Elapsed time.** The propagated return is 5–6% longer than the thrusting time of Eq. (8) at 0.5 MW~e~, 20–25% longer at 2 MW~e~, and 45–51% longer at 5 MW~e~. At 2–5 MW~e~, the electric acceleration (0.6–1.0 mm/s^2^) is 23–38% of the Earth's gravity at lunar distance (2.7 mm/s^2^), so purely tangential thrust raises the eccentricity. Keeping the spiral near-circular needs coast arcs, which Eq. (8) omits. At the design point, the median return is therefore approximately 182 d elapsed (125–268 d) against 149 d (102–219 d) of thrusting; the propagated 2 MW~e~ cases give 179–186 d. Section IV.E gives the effect on the fleet.

![**{F:lt}** Numerically propagated low-thrust return for median vehicles at 0.5, 2 and 5 MW~e~: (a) propagated velocity change divided by Eq. (2) with $f_{lt}=1$ and no plane change, with the prior range of $f_{lt}$ shaded; (b) propagated elapsed time divided by the thrusting time of Eq. (8).](../../code/out/figS1_lowthrust.png){width=6.4in}

## B. External Benchmark

{T:bench} compares the model with the single-launch tugs of Harnack et al. [12].

- **Level 1, bookkeeping.** With the published masses and velocity budget, the rocket equation reproduces the one-way payloads of all twelve configurations with a mean absolute error of 3.2% and a maximum of 7.6%, the latter for the smallest payload (5.5 t). Eight of the twelve fall within the ±1 t chart-reading uncertainty. The chemical payloads agree within 1.1%, except in the smallest case. The NTP payloads are systematically 2–6% below the reference. This offset is equivalent to a 3% smaller velocity budget or a slightly lower dry mass in the reference's payload calculation; its source cannot be identified from the published information.
- **Level 2, dry-mass model.** The dry-mass model of this paper is heavier than the reference for these small tugs: by 11–38% for NTP and by 31–59% for chemical propulsion. The payloads are therefore 10–29% lower. The difference comes from the hydrogen-independent mass. For the 200–650 t reusable shuttles of this study, this mass is 14.1 t for NTP (engine, 3.5 t of shield extras and 6.0 t of truss, avionics and reaction control) and 6.5 t for chemical propulsion. The reference tugs have 7.6 t and 2.4 t.
- **Level 3, scaling.** A least-squares fit to the six reference tugs gives a dry mass of 7.6 t + 0.304 $M_p$ for NTP ($r=0.995$) and 2.4 t + 0.135 $M_p$ for chemical propulsion ($r=0.97$), against $k_t+f_r$ of 0.223 and 0.143 here. The chemical tank scaling agrees within 6%. The hydrogen tank scaling of the reference is 36% steeper, consistent with long, fairing-limited tanks carrying active cryogenic fluid management. For the approximately 100 t hydrogen loads of the reusable nuclear shuttles, the two relations give tank and structure masses within 6% because the larger fixed mass here offsets the smaller slope.
- **Round trip.** The reference's round-trip payloads cannot be reproduced from its tabulated velocity budget. With its masses, the chart values correspond to 0.89 times the tabulated round-trip velocity change for all four NTP tugs and 0.92 times for all five chemical tugs. This suggests a round-trip trajectory different from the one tabulated. No agreement is claimed for this case.

**Effect of the reference tank scaling.** Repeating the Monte Carlo analysis with the LH~2~ tank fraction shifted to match the reference ($k_t$ mean 0.28) raises the IMLEO to 244 t (bimodal) and 246 t (thermal-only). The bimodal IMLEO grows less because its extra dry mass is carried home at 3,500 s on the electric spiral instead of at 880 s. The bimodal overhead $\Omega$ is then lower in 77% of samples and lower by at least 5% in 66%. The chemical baseline's overhead becomes 3.7 times, and its total 3.1 times, that of the thermal-only fleet. Tank technology is therefore a decision variable for the nuclear architectures, not only a common factor (Section IV.E).

**{T:bench}** External benchmark against the single-launch tugs of Harnack et al. [12]: one-way payload from a 1,000 km orbit to a 100 km lunar orbit. Errors are relative to the chart value.

| Configuration | Reference payload, t^a^ | Level 1: published masses, t | Level 2: this model's dry mass, t | Dry mass, reference/this model, t |
|:--|:--:|:--:|:--:|:--:|
| NTP, SLS Block 2 | 65 | 61.2 (−5.9%) | 58.6 (−9.8%) | 22.8/25.4 |
| NTP, Starship | 27 | 25.9 (−3.9%) | 21.8 (−19.2%) | 15.5/19.7 |
| NTP, New Glenn | 22 | 20.7 (−5.8%) | 15.6 (−29.1%) | 13.6/18.7 |
| Chemical, SLS Block 2 | 37 | 36.6 (−1.1%) | 31.7 (−14.2%) | 12.8/17.6 |
| Chemical, Starship | 25 | 25.2 (+0.7%) | 21.7 (−13.2%) | 11.2/14.7 |
| Chemical, New Glenn | 14.5 | 14.6 (+0.7%) | 10.3 (−28.6%) | 7.2/11.4 |
| All 12 one-way cases | 5.5–65 | mean abs. error 3.2%, max. 7.6% | – | – |

^a^Read from the bar charts of Ref. [12], about ±1 t.

## C. Mass Closure and Propellant

{T:closure} and {F:imleo} compare the architectures.

- **IMLEO.** The bimodal shuttle has a median IMLEO of 217 t (183–269 t), against 201 t (170–243 t) for the thermal-only shuttle. The bimodal vehicle is lighter in only 22% of samples because it carries 72 t of dry mass against 50 t.
- **Chemical baseline.** The chemical round trip closes in 84.3% of samples, with a median of 644 t among those that close. All chemical statistics below are conditional on closure.
- **One-way stage.** An expendable one-way chemical stage needs 157 t for the outbound leg alone.

![**{F:imleo}** Distribution of initial mass in LEO for the three architectures (N = 2×10^5^). Dashed lines are medians; the chemical distribution includes only closing samples (84.3%).](../../code/out/fig2_imleo.png){width=6.2in}

**{T:closure}** Mission closure at the design point: median (5th–95th percentile).

| Quantity | Bimodal NTP/NEP | NTP-only | Chemical baseline |
|:--|:--:|:--:|:--:|
| IMLEO, t | 217 (183–269) | 201 (170–243) | 644 (380–1,271)^a^ |
| Dry mass, t | 72 (58–92) | 50 (40–63) | 82 (42–177)^a^ |
| Propellant per round trip, t | 105 (85–138) | 111 (91–139) | 522 (298–1,054)^a^ |
| Stored-propellant boil-off, % | 2.0 (0.7–5.9) | 1.1 (0.3–3.5) | 1.1 (0.3–3.5) |
| Cycle time, d | 263 (189–358)^b^ | 112 (65–185) | 112 (65–185) |

^a^Conditional on closure (84.3% of samples). ^b^With the thrusting time of Eq. (8); 297 (215–403) with the elapsed return time (Section IV.A).

**Propellant split.** The bimodal vehicle needs 105 t of hydrogen per round trip against 111 t for the thermal-only vehicle and less in 66% of samples. Of the 105 t:

- 81 t is burned in thermal mode;
- 22 t (15–37 t) is stored for the electric return, which is why its boil-off fraction is about twice that of the thermal-only vehicle;
- the remainder is the cooldown hydrogen of Section IV.H.

The tank volume is 1,484 m^3^ (1,199–1,953 m^3^).

**Repaying the dry-mass penalty.** The saving repays the extra dry mass within 5, 10 and 20 round trips in 55%, 60% and 63% of samples, respectively. In the remaining 34%, the bimodal vehicle never saves propellant.

## D. Fleet Level

{F:fleet} and {T:fleet} give the fleet comparison.

- **Cycle time.** The bimodal cycle is 263 d against 112 d because of the 149 d (102–219 d) thrusting time of the electric return. With the elapsed return time of Section IV.A it is 297 d (215–403 d).
- **Fleet size.** The bimodal fleet is larger in 94% of samples at $Q=100$ t/yr and in all samples from 250 t/yr upward. At $Q=1,000$ t/yr it needs 19 vehicles against 8, or 21 with the elapsed return time.
- **Transportation mass overhead.** $\Omega$ is nearly the same for the two nuclear architectures: 2.84 t/t (2.27–3.76) for the bimodal fleet against 2.89 t/t (2.34–3.66) for the thermal-only fleet at $Q=250$ t/yr. It is almost independent of $Q$. The chemical baseline's overhead is 13.2 t/t (7.5–26.6), approximately 4.6 times higher.
- **Total launched mass.** Including the delivered cargo, the LEO mass per delivered tonne is 3.84 t/t (3.27–4.76) for the bimodal fleet, 3.89 t/t (3.34–4.66) for the thermal-only fleet and 14.2 t/t (8.5–27.6) for the chemical baseline. The chemical baseline therefore launches approximately 3.7 times more mass per delivered tonne (samplewise median 3.6, 5–95%: 2.2–7.0), rather than the overhead ratio of 4.6.

The bimodal propellant saving is therefore almost exactly offset by the dry mass of the extra vehicles. Section IV.E shows when it is not.

![**{F:fleet}** Fleet comparison under one annual delivery requirement to LLO: (a) vehicles in service; (b) ten-year transportation mass overhead $\Omega$, the LEO mass launched per tonne delivered excluding the cargo itself (median lines, 5–95% bands). NTP-only and chemical fleets coincide in panel (a) because their cycle times are identical. The chemical band is conditional on closure.](../../code/out/fig7_fleet.png){width=6.4in}

**{T:fleet}** Fleet comparison: median (5th–95th percentile). $\Omega$ excludes the delivered cargo; the total LEO mass per delivered tonne is $\Omega + 1$.

| $Q$, t/yr | Vehicles: bimodal | Vehicles: NTP-only | $\Omega$: bimodal, t/t | $\Omega$: NTP-only, t/t | $\Omega$: chemical, t/t^a^ |
|:--:|:--:|:--:|:--:|:--:|:--:|
| 100 | 2 (2–3) | 1 (1–2) | 2.86 (2.28–3.78) | 2.90 (2.35–3.67) | 13.2 (7.5–26.7) |
| 250 | 5 (4–7) | 2 (2–4) | 2.84 (2.27–3.76) | 2.89 (2.34–3.66) | 13.2 (7.5–26.6) |
| 1,000 | 19 (13–26) | 8 (5–13) | 2.82 (2.26–3.74) | 2.88 (2.33–3.65) | 13.2 (7.5–26.6) |
| 2,000 | 37 (26–51) | 16 (9–26) | 2.82 (2.26–3.74) | 2.88 (2.33–3.65) | 13.2 (7.5–26.6) |

^a^Conditional on closure (84.3% of samples).

## E. Architecture Selection Envelope

**Paired difference** ({F:env}a). At $Q = 250$ t/yr, $\Delta\Omega$ has a median of −0.063 t/t (5–95%: −0.63 to +0.70 t/t). This is −2.2% of the thermal-only overhead (−19% to +25%), with a bootstrap 95% interval of the median of −2.3% to −2.2%. The bimodal fleet is lighter in 57% of samples, but:

- lighter by at least 5% in 41%;
- lighter by at least 10% in 25%;
- heavier by at least 5% in 30%.

These probabilities change by less than 1.5 percentage points between $Q = 100$ and 2,000 t/yr because both fleets scale with demand. Annual demand therefore sets the fleet size, not the choice of architecture.

**Technology drivers** ({F:env}b). The relative difference is driven by the electric specific impulse (rank correlation −0.64) and $\alpha_{pcs}$ (+0.58), followed by the tank fraction (−0.20), thermal specific impulse (+0.20) and return payload (−0.17). The probability of a 5% saving is 0.71–0.76 when $\alpha_{pcs}$ is below 6.0 kg/kW~e~ and 0.06–0.09 when it is above 10.7 kg/kW~e~. Thruster efficiency moves it by at most 0.05 at a given $\alpha_{pcs}$ because a less efficient thruster lengthens the return more than it adds mass.

**Operational drivers** ({F:env}c). The probability of a 5% saving rises from 0.31 for return payloads below 3.9 t to 0.52 above 9.5 t. The boil-off rate has no measurable effect (rank correlation 0.007) because both nuclear shuttles store hydrogen and the electric return needs only 22 t of it.

**Acceptable return time** ({F:env}d). Lower electric power lengthens the return but lightens the vehicle. With the elapsed return time of Section IV.A:

| $P_e$, MW~e~ | Elapsed return, d | Median $\Delta\Omega/\Omega_{NTP\text{-}only}$ | P(saving $\ge$ 5%) |
|:--:|:--:|:--:|:--:|
| 0.5 | 474 | −16.4% | 0.89 |
| 1 | 284 | −12.7% | 0.77 |
| 2 | 182 | −1.6% | 0.39 |
| 3 | 154 | +10.4% | 0.14 |
| 5 | 131 | +34.9% | 0.01 |

With the power fixed at design time, the best of these powers gives a 5% saving within $T_{max}$ with a probability of 0.16 for $T_{max} = 180$ d (2 MW~e~), 0.34 for 240 d (2 MW~e~), 0.42 for 300 d (1 MW~e~) and 0.65 for 365 d (1 MW~e~). The perfect-information upper bound, with the power chosen per sample, is 0.22, 0.44, 0.62 and 0.75 for the same $T_{max}$. The gap between the two is the value of knowing the uncertain technology performance before fixing the power.

**Effect of coast arcs.** At the design point, the elapsed return time raises the bimodal fleet at $Q = 1,000$ t/yr from 19 (13–26) to 21 (15–29) vehicles. It moves the median paired difference from −2.2% to −1.6% and lowers the probability of a 5% saving from 0.41 to 0.39 and of any saving from 0.57 to 0.55. Scaling the return time uniformly by 1.5 instead gives 24 vehicles and 0.37. The envelope is therefore robust to the approximation of Eq. (8), but fleet sizes and return times based on thrusting time alone are optimistic, more so at high power.

**Selection rule.** Within the stated priors, the bimodal architecture saves a meaningful amount of launched mass (at least 5%, probability above 0.5) under three conditions:

- the converter and radiator are below approximately 7 kg/kW~e~;
- the cargo tolerates elapsed returns of about a year (probability 0.65 at 365 d with a fixed 1 MW~e~);
- the LH~2~ tanks are as heavy as those of the reference tugs (Section IV.B).

Where elapsed returns must be shorter than approximately five months, a 5% saving is unlikely (probability below 0.1 for any fixed power).

![**{F:env}** Architecture selection envelope at $Q = 250$ t/yr: (a) paired difference in transportation mass overhead, bimodal minus NTP-only, as a percentage of the NTP-only value (dashed: −5% and −10%; values above 45% are shown at 45%); (b) probability of a saving of at least 5% by quintile of $\alpha_{pcs}$ and thruster efficiency; (c) the same by quintile of return payload and boil-off rate; (d) probability of a 5% saving with an elapsed return shorter than $T_{max}$, for fixed electric powers (design decision) and for the perfect-information upper bound with the power chosen per sample (dashed); the dotted line is that bound with the thrusting time of Eq. (8) in place of the elapsed time.](../../code/out/fig8_envelope.png){width=6.6in}

## F. Chemical Baseline Variants

{T:chem} reports the variants of the chemical baseline at $Q = 250$ t/yr.

- **Separate oxygen and hydrogen boil-off.** Limiting boil-off to the hydrogen fraction changes the result by 2%.
- **Aerocapture.** Aerocapture at Earth return removes most of the chemical penalty. Every sample closes, and the overhead falls to 1.28 times that of the thermal-only fleet.
- **Lunar oxygen.** Lunar-derived oxygen can bring the chemical transportation mass close to that of the nuclear architectures, conditional on the prior availability of lunar oxygen production, storage and delivery infrastructure, whose mass is not counted here. With aerocapture as well, the nuclear advantage disappears: the thermal-only fleet is lighter in only 45% of samples.

The 3.7-fold advantage of the nuclear shuttles in total launched mass is therefore specific to an all-propulsive chemical architecture supplied from Earth. Aerocapture and in situ oxygen are the chemical alternatives that the nuclear shuttles have to be compared with in a specific program.

**{T:chem}** Chemical baseline variants at $Q = 250$ t/yr: median (5th–95th percentile) among closing samples. Ratios are samplewise relative to the NTP-only fleet; "total" includes the delivered cargo.

| Chemical variant | Closes, % | IMLEO, t | $\Omega$, t/t | $\Omega$ ratio | Total ratio |
|:--|:--:|:--:|:--:|:--:|:--:|
| Baseline (all-propulsive) | 84.3 | 644 (380–1,271) | 13.2 (7.5–26.6) | 4.6 (2.6–9.2) | 3.6 (2.2–7.0) |
| LH~2~-only boil-off | 85.8 | 632 (376–1,255) | 12.9 (7.4–26.2) | 4.5 (2.6–9.0) | 3.6 (2.2–6.9) |
| + aerocapture | 100 | 223 (185–277) | 3.69 (3.06–4.63) | 1.28 (0.99–1.66) | 1.21 (0.99–1.47) |
| + lunar oxygen^a^ | 100 | 185 (159–217) | 3.00 (2.61–3.54) | 1.04 (0.82–1.30) | 1.03 (0.86–1.21) |
| + aerocapture and lunar oxygen^a^ | 100 | 183 (158–215) | 2.83 (2.48–3.30) | 0.98 (0.77–1.23) | 0.99 (0.82–1.16) |

^a^Conditional on existing lunar oxygen production, storage and delivery infrastructure, whose mass is not counted.

## G. Sensitivity and Design Trades

**IMLEO drivers** ({F:sens}):

| Input | Rank correlation with IMLEO |
|:--|:--:|
| Power-conversion specific mass $\alpha_{pcs}$ | 0.61 |
| Electric specific impulse | −0.48 |
| Tank fraction | 0.33 |
| Engine thrust-to-weight | −0.27 |
| Outbound payload | 0.23 |
| Thermal specific impulse | −0.18 |

**Return-time drivers.** The return time is driven by the thruster efficiency (−0.58), electric specific impulse (+0.54) and $\alpha_{pcs}$ (+0.40). The technology that decides the bimodal vehicle is the converter and radiator, not the core.

![**{F:sens}** Spearman rank correlations for (a) IMLEO and (b) return spiral duration.](../../code/out/fig3_sensitivity.png){width=6.4in}

**Electric power trade.** Raising $P_e$ from 0.5 to 5 MW~e~ changes the median return time and IMLEO as follows ({F:trade}):

| $P_e$, MW~e~ | Thrusting time, d | IMLEO, t |
|:--:|:--:|:--:|
| 0.5 | 450 | 178 |
| 2 | 149 | 217 |
| 5 | 88 | 296 |

The bimodal IMLEO equals the thermal-only median (201 t) at approximately 1.4 MW~e~, where the return needs approximately 200 d of thrusting. There is no mass optimum in the range; $P_e$ is set by the acceptable cargo transit time (Section IV.E).

**Thrust trade.** Raising the thermal thrust from 200 to 800 kN shortens the TLI burn from 42 to 14 min and raises IMLEO from 194 to 253 t.

![**{F:trade}** Electric-power trade at 440 kN: (a) IMLEO against $P_e$ with the thermal-only and chemical medians; (b) return spiral duration and time inside the 1,000–40,000 km belt envelope.](../../code/out/fig4_tradespace.png){width=6.4in}

## H. Reactor-Side Requirements

**Burn duration.** At 440 kN, the TLI burn lasts 21.6 min (18.1–26.8 min), and the LOI burn lasts 4.9 min. Only 24% of samples meet a 20 min limit. Holding TLI to 20 min requires 478 kN (402–592 kN), or approximately four 25 klbf-class engines ({F:diag}a).

**Turndown.** The electric mode needs 8.0 MW~t~ from a 2.0 GW~t~ core, a turndown to 0.40% (0.33–0.50%) of rated power, held for months. This sets the range needed for reactivity control, instrumentation and loop flow stability.

**Decay heat.** After a 20 min burn, the decay heat is 1.25% of the rated power at 1 min and 0.07% at 1 h. It falls to the electric-mode duty approximately 480 s after shutdown ({F:diag}b). Removing it takes 8.0 GJ per burn, or 1.1 t of cooldown hydrogen for the two burns at 14 MJ/kg, approximately 1% of the hydrogen load.

**Convergence.** The convergence of the Monte Carlo mean IMLEO quoted in Section IV.A is shown in {F:diag}c.

**Burnup partition.** The two thermal burns release approximately 37 MW~t~·d per trip. The electric return releases approximately 1,190 MW~t~·d (total 1,234 MW~t~·d, 5–95%: 823–1,897). The electric mode therefore dominates fission-product inventory and burnup by a factor of approximately 33. In contrast, the thermal-only shuttle imposes 50 MW~t~·d per trip but 36 min (30–45 min) of hot-hydrogen time because it makes four burns.

**Belt residence.** The spiral spends 53% of its velocity change between 1,000 and 40,000 km altitude. That is, 78 d (54–115 d), against 2.5 h for a direct crossing. The electric mode is therefore assumed in this study to be restricted to uncrewed cargo, and the vehicle electronics must tolerate months of belt dose.

![**{F:diag}** Diagnostics: (a) TLI burn time against thermal thrust, with the 15–20 min band shaded; (b) Way–Wigner decay heat after a 20 min burn against the electric-mode thermal duty; (c) convergence of the Monte Carlo mean IMLEO with 95% confidence bars.](../../code/out/fig6_diagnostics.png){width=6.6in}

## I. Core Life as a Conditional Requirement

**Bimodal core.** The bimodal per-trip hot time is 26.5 min (22.3–32.9 min). Hot-hydrogen exposure is the first limit in more than 91% of samples for $C_{50}\le 480$ min ({T:core}, {F:rel}). Conditional qualification targets for a given number of round trips are:

| Round trips | $C_{50}$ at 95% reliability | $C_{50}$ at 99% reliability |
|:--:|:--:|:--:|
| 5 | 320 min | 460 min |
| 10 | 660 min | 1,060 min |

**Thermal-only core.** It burns hydrogen for 36 min per trip and needs 440 min and 880 min for five and ten trips at 95%. This uses the same fatigue model and is dominated by hot-hydrogen time.

**Bimodal burnup.** The bimodal core must in addition accumulate the electric-mode burnup: approximately 6,200 MW~t~·d for five trips and 12,300 MW~t~·d for ten trips. This is a fuel-qualification requirement that the thermal-only core does not have.

**Effect on fleet mass.** Core life matters little for launched mass. Across $n_c$ from 1 to 20 round trips per core, the bimodal fleet's overhead $\Omega$ falls from 3.17 to 2.80 t/t, and the thermal-only fleet's from 3.21 to 2.85 t/t. The probability that the bimodal fleet is lighter stays at 57%. Core life therefore enters as a qualification and cost requirement, not as a mass driver.

These figures are technology requirements conditional on the assumed fatigue and capacity distributions. They are not predictions of operational reliability.

**{T:core}** Core survival and round trips qualified against the median hot-hydrogen capacity $C_{50}$ (bimodal vehicle), conditional on the assumed distributions.

| $C_{50}$, min | $R(5)$ | $R(10)$ | $n$ at 95% | $n$ at 99% | Hot-time-limited, % |
|:--:|:--:|:--:|:--:|:--:|:--:|
| 120 | 0.42 | 0.06 | 1 | 1 | 99.8 |
| 240 | 0.87 | 0.41 | 3 | 2 | 98.5 |
| 480 | 0.993 | 0.87 | 7 | 5 | 91.2 |
| 960 | 0.9997 | 0.987 | 13 | 9 | 71.1 |

![**{F:rel}** Core survival probability: (a) against round trips for several median hot-hydrogen capacities; (b) round trips qualified against capacity at 95% and 99% reliability. The shaded band marks 5–10 round trips. Both panels are conditional on the assumed fatigue and capacity distributions.](../../code/out/fig5_reliability.png){width=6.4in}

# V. Discussion

## A. Where the Bimodal Concept Earns Its Place

**Launched mass.** Under identical requirements and the stated priors, the bimodal shuttle does not reduce launched mass on average:

- it is heavier at first launch in 78% of samples;
- it saves approximately 6 t of hydrogen per round trip in two samples out of three;
- at fleet level, the saving is absorbed by the extra vehicles that the electric return (149 d of thrusting, approximately 180 d elapsed) requires, and a saving of at least 5% occurs in only 39–41% of samples.

**Where it does save mass.** The selection envelope (Section IV.E) identifies the conditions under which it does:

- converter and radiator specific mass below approximately 7 kg/kW~e~;
- high electric specific impulse;
- return cargo that tolerates elapsed returns of about a year;
- heavy hydrogen tanks, whose mass the electric return carries home cheaply.

**Remaining advantages.** Outside that envelope, the case rests on operational value, not mass:

- a lower recurring hydrogen demand where the propellant is the scarce resource;
- the ability to return heavy cargo slowly;
- a second, redundant use of the core, which can also supply power while parked.

It weakens where the fleet acquisition cost dominates. This matches the qualitative picture of complementary nuclear electric and thermal roles in cislunar space [7]. Here, the conclusion is conditioned on the trajectory-derived budgets and the fleet requirement.

## B. Relation to Published Cislunar NTP Studies

Kumar et al. [8] assessed NTP for sustainable cislunar exploration. Reynolds et al. [5] and Schleicher et al. [7] compared NTP with chemical and NEP systems. Their vehicle definitions, orbits and technology assumptions differ from those used here, and a like-for-like comparison would need their full input sets.

Harnack et al. [12] publish enough of their inputs for a quantitative check (Section IV.B):

- the velocity and mass bookkeeping reproduces their one-way payloads to a mean of 3%; this verifies the one-way bookkeeping, not the round-trip transportation or fleet model;
- the chemical tank scaling agrees within 6%;
- the hydrogen tank scaling of their fairing-limited tugs is steeper than assumed here, and adopting it strengthens the bimodal case.

Their round-trip results could not be reproduced from the tabulated velocity budget. The fleet results of this paper have no counterpart in their study.

The comparisons in this paper are made between architectures under one set of assumptions. Relative results, such as the fleet ratio and the near-equal overhead of the two nuclear fleets, are more robust than absolute masses.

## C. Implications for Reactor Design

Four results bear on the core.

1. **The low-power regime drives the design.** The 0.4% turndown, combined with the 33-fold dominance of electric-mode burnup, makes the low-power regime the design-driving regime for control, instrumentation, fuel inventory and shielding.
2. **Burn time sets the core size.** The short burns that justify NTP for crew need approximately 480 kN, so burn time, not mass, sets core size or engine count.
3. **Decay heat.** The decay heat reaches the electric duty within minutes. The estimated decay-heat load suggests a potential thermal-management pathway, requiring further validation, in which cooldown hydrogen remains a minor budget item.
4. **Core life sets the test program.** The core life of several hundred minutes of hot hydrogen, plus thousands of MW~t~·d of electric-mode burnup, sets the qualification program. Coated carbide fuels are the established direction, and the hydrogen compatibility of silicon carbide at the highest temperatures should not be assumed.

## D. Safety Aspects Not Modeled

The reactor is assumed to be launched cold and subcritical and operated only at or above an assumed 800 km operational parking orbit, subject to nuclear safety assessment. Several aspects need separate safety analysis:

- re-entry criticality;
- disposal at end of life;
- crew proximity to an operating core (the shadow shield is carried only in the generic shield term);
- the nonproliferation benefit of HALEU.

## E. Practical Implementation and Future Research

Turning the architecture into a program requires work that the mission model only bounds.

- **Cryogenic hydrogen storage.** The bimodal return stores approximately 22 t of hydrogen for months. Qualifying zero-boil-off storage at the residual rates assumed here (median 0.4% per 30 d) is a prerequisite for both nuclear architectures. The benchmark of Section IV.B also shows that tank mass is a decision variable.
- **Integrated bimodal reactor and electric power demonstration.** No bimodal core has operated. A ground demonstration of the mode switch, the 0.4% turndown held for months and the decay-heat handover would retire the central technical risk. A flight demonstration of megawatt-class conversion would follow.
- **Lightweight converters and radiators.** The selection envelope turns on $\alpha_{pcs}$. Converter and radiator development below approximately 7 kg/kW~e~ at megawatt scale is what would make the bimodal architecture save mass.
- **Autonomous refuelling and servicing.** Both reusable architectures assume refuelling in LEO and a 30 d turnaround. Autonomous cryogenic transfer and servicing of a used reactor vehicle are needed, with the associated radiation-protection procedures.
- **Fleet availability and replacement scheduling.** The fleet model assumes that vehicles are available when needed and that cores are replaced on schedule. Availability, spares and the logistics of core replacement would raise fleet sizes, more so for the larger bimodal fleet.
- **Separate cargo and crew architectures.** Crew cannot ride the months-long spiral through the belts. A program would pair a bimodal cargo shuttle with a fast crew transport or use thermal-only vehicles for crew. The combined fleet is the natural next unit of analysis.

## F. Limitations

- **Inputs.** The inputs are conceptual priors, not qualified data.
- **Core model.** The core is represented by mass and power relations; neutronics, thermal hydraulics and fuel behavior are not solved.
- **Trajectories.** The trajectories are patched conic and coplanar. The propagated check is planar, omits the Sun and Earth oblateness, and does not optimize steering or the hand-over between the legs. The thrusting time of Eq. (8) underestimates the elapsed return at high power (Section IV.A).
- **Chemical comparator.** The baseline is all-propulsive and supplied from Earth. Aerocapture and lunar oxygen change its standing substantially (Section IV.F); the lunar oxygen case excludes the production, storage and delivery infrastructure.
- **Electric-mode propellant.** It is hydrogen; a noble-gas propellant would remove most of its boil-off but add a second propellant system.
- **Dry-mass model.** It is heavier than the reference single-launch tugs at a small scale, and its hydrogen tank scaling is shallower (Section IV.B).
- **Fleet model.** It counts mass, not cost, and assumes that vehicles are available when needed.
- **Reliability model.** It uses assumed fatigue and capacity distributions, so its output is a technology requirement, not an operational prediction.

# VI. Conclusions

A probabilistic mission analysis compared a bimodal NTP/NEP shuttle, a thermal-only NTP shuttle and a controlled chemical baseline flying the same cislunar mission. It used trajectory-derived velocity budgets, checked by numerical propagation, one-way mass bookkeeping benchmarked against a published single-launch tug study, boil-off over the full storage exposure and a fleet model. Conditional on the stated priors:

1. At 440 kN and 2 MW~e~, the bimodal IMLEO is 217 t (183–269 t), against 201 t for the thermal-only shuttle and 644 t for a chemical shuttle that closes in 84% of samples.
2. The bimodal vehicle saves hydrogen per round trip in 66% of samples (105 against 111 t at the median). Its electric return, however, needs 149 d of thrusting and approximately 180 d elapsed, which makes its fleet 2.3–2.5 times larger at any delivery rate or 2.6–3.0 times larger with the elapsed return time. The ten-year transportation mass overhead is therefore nearly equal: 2.84 against 2.89 t per delivered tonne, or 3.84 against 3.89 t with the cargo included.
3. The paired difference in overhead has a median of −2.2%. A saving of at least 5% occurs in 41% of samples, or 39% with the elapsed return time. With the electric power fixed at design time, it becomes likely when the converter and radiator are below approximately 7 kg/kW~e~ and the cargo tolerates elapsed returns of about a year, and unlikely when returns must be shorter than about five months. Choosing the power per sample is a perfect-information upper bound, not an achievable strategy.
4. The all-propulsive chemical baseline needs approximately 4.6 times the nuclear overhead and approximately 3.7 times the total launched mass per delivered tonne. Aerocapture reduces that to approximately 1.2–1.3 times. Lunar-derived oxygen brings it close to parity, conditional on the prior availability of lunar oxygen production, storage and delivery infrastructure.
5. The electric mode requires stable operation at 0.4% of the rated power and accounts for approximately 33 times the burnup of the thermal burns. It spends 78 d in the radiation belts and is assumed here to be restricted to uncrewed cargo. A 20 min TLI burn needs approximately 480 kN.
6. Conditional qualification targets for 5 or 10 round trips at 95% reliability are a median hot-hydrogen core life of 320 or 660 min. For the bimodal core, they add approximately 6,000–12,000 MW~t~·d of burnup. Core life barely changes fleet mass; it is a qualification and cost requirement.

# Funding Sources

This research received no external funding.

# Declaration of Competing Interest

The author declares no competing interests.

# CRediT Authorship Contribution Statement

**Leon Sandler:** Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing – original draft, Writing – review and editing, Visualization.

# Use of Generative AI

An AI assistant (Claude, Anthropic) was used to help write and revise the simulation code and the text of this manuscript. The author reviewed and verified the code, the results and the text and takes full responsibility for the content.

# Data Availability

The model (`bimodal_ntp_mc.py`), the selection-envelope and chemical-variant study (`architecture_envelope.py`), the propagated low-thrust check (`lowthrust_check.py`), the external benchmark (`benchmark_nasa_cislunar.py`), their fixed seeds and their results files regenerate every number and figure in this paper. They are archived at Zenodo, https://doi.org/{{CODE_DOI}}, and developed at {{REPO_URL}}. The archived version 1 code (sampled velocity changes) is included for comparison.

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

[12] Harnack, C., Grella, E., Greenhalge, S., and Duchek, M., "Capabilities of Single Launch NTP and Chemical Spacecrafts for Cis-Lunar Tug Missions," *Nuclear and Emerging Technologies for Space (NETS 2023)*, American Nuclear Society, 2023. NASA NTRS Document ID 20230002758, https://ntrs.nasa.gov/citations/20230002758

[13] Edelbaum, T. N., "Propulsion Requirements for Controllable Satellites," *ARS Journal*, Vol. 31, No. 8, 1961, pp. 1079–1089. https://doi.org/10.2514/8.5723

[14] Way, K., and Wigner, E. P., "The Rate of Decay of Fission Products," *Physical Review*, Vol. 73, No. 11, 1948, pp. 1318–1330. https://doi.org/10.1103/PhysRev.73.1318

[15] Curtis, H. D., *Orbital Mechanics for Engineering Students*, 4th ed., Butterworth-Heinemann, Oxford, 2020.

[16] Manson, S. S., "Behavior of Materials under Conditions of Thermal Stress," NACA TN-2933, 1953.

[17] Saltelli, A., Ratto, M., Andres, T., Campolongo, F., Cariboni, J., Gatelli, D., Saisana, M., and Tarantola, S., *Global Sensitivity Analysis: The Primer*, Wiley, Chichester, 2008.
