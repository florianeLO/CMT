---
title: "Ascent rate, depth and safety stop: nitrogen supersaturation and bubble growth in recreational scuba diving"
author:
  - Julie Jacquet
  - Floriane Lonchamp
geometry: margin=2.5cm
---

# Deviations from project proposal

The topic, the scope and the two models are those of the proposal. Four
choices were made during the implementation that depart from it.

**Choice of the bubble indicator.** The proposal planned to compare profiles
through "the maximum radius" of the bubble. We found that this number depends
on the observation window: the bubble keeps growing as long as the tissue stays
supersaturated, so the radius at the moment the diver surfaces is biased by the
duration of the ascent — a fast ascent simply leaves the bubble less time to
grow. We therefore fixed a common observation window of 30 min at the surface
for every scenario and used the largest radius reached inside that window. Both
numbers are reported in `results/summary.csv`; the ranking correlation obtained
with the biased one ($\rho = -0.96$) illustrates the artefact.

**Bottom time.** The proposal did not say how long the dives would last. Simply
fixing the same bottom time at every depth would compare dives carrying very
different nitrogen loads. We instead compute the no-decompression limit of our
own model at each depth and set the bottom time to 80 % of it, which makes the
four depths comparable. As a consequence, every scenario studied here is a
no-decompression dive: the computed ceiling stays at 0 m throughout.

**Division between the languages.** The proposal gave post-processing to
Python. In the final code, all the physics is in C, including the summary
indicators written by each program; Python only generates the profiles, calls
the C programs, assembles the tables and draws the figures.

**Nitrogen narcosis** was listed in the proposal as an optional side indicator
if time allowed. It is not included.

# Introduction to the problem

Decompression sickness remains the main medical risk of recreational scuba
diving, and it is largely a problem of the ascent. Under pressure, nitrogen
dissolves into the body tissues. On the way up, the ambient pressure falls and
the tissues must release that nitrogen again. If the pressure drops faster than
the gas can be eliminated, the tissues become supersaturated, and dissolved gas
may come out of solution as bubbles. Faster ascents have been associated with
more circulating venous bubbles in recreational divers [3], which is why
training agencies prescribe a limited ascent rate and a safety stop.

Dive computers, including consumer products, embed decompression models to
manage this risk, so the question is not academic: the rules a diver follows
come from a calculation. What such a calculation cannot show directly is *how
much* margin each rule actually buys, and whether two different ways of looking
at the same ascent — dissolved gas on one side, a growing bubble on the other —
agree about which profile is worse.

This report answers:

> How do ascent rate, dive depth and a safety stop affect tissue nitrogen
> supersaturation and the growth of a theoretical gas bubble in recreational
> scuba diving?

**Scope.** We consider single air dives on square profiles: a descent at a
fixed 18 m/min, a bottom phase, an ascent at a constant rate with or without a
5 m / 3 min safety stop, and 30 min at the surface. Four depths (18, 25, 30 and
40 m), four ascent rates (5, 9, 10 and 18 m/min) and the two stop options give
32 reference scenarios, complemented by a finer sweep of twelve ascent rates
from 3 to 60 m/min. One reference set of physiological parameters is used.

Excluded: repetitive dives, gas mixtures other than air, individual
variability, and any estimate of an absolute probability of decompression
sickness. The single-bubble model is a strong simplification, and the results
below are comparisons between scenarios, not clinical risk estimates nor diving
advice.

# Approach used

Both models are mechanistic and used for forward prediction: given a dive
profile, they compute what happens to the gas. No parameter is fitted to data.

## Dissolved gas: the ZH-L16C compartments

The body is represented by the sixteen theoretical tissue compartments of the
Bühlmann ZH-L16C model [2], with nitrogen half-times from 5 to 635 min. Each
compartment $i$ exchanges nitrogen with the breathed gas, whose nitrogen
partial pressure at depth $d$ is

$$P_{\text{insp}} = f_{\mathrm{N_2}} \left( P_{\text{surf}} + \beta d - P_{\mathrm{H_2O}} \right),$$

with $f_{\mathrm{N_2}} = 0.7902$, $P_{\text{surf}} = 1.01325$ bar,
$\beta = 0.1$ bar/m and $P_{\mathrm{H_2O}} = 0.0627$ bar.

A profile is a list of waypoints joined by straight lines, so on every segment
the ambient pressure changes linearly and the compartment equation has an exact
solution. At constant depth this is the Haldane equation,

$$P_i(t) = P_{\text{insp}} + \left( P_i(0) - P_{\text{insp}} \right) e^{-k_i t},
\qquad k_i = \frac{\ln 2}{\tau_i},$$

and during a descent or an ascent, where the inspired pressure itself changes
at a rate $R$, the Schreiner equation [6],

$$P_i(t) = P_{\text{insp}} + R \left( t - \frac{1}{k_i} \right)
- \left( P_{\text{insp}} - P_i(0) - \frac{R}{k_i} \right) e^{-k_i t}.$$

Because the solution is exact on each segment, the 10 s time step is a sampling
choice, not a source of integration error — provided every waypoint falls on
the sampling grid, which the profile generator enforces.

Each compartment tolerates a maximum nitrogen pressure at a given ambient
pressure, the M-value, written as in Baker [1]:
$M_i = a_i + P_{\text{amb}} / b_i$. We report the gradient factor of the most
loaded compartment,

$$\mathrm{gf_{max}} = \max_i \frac{P_i - P_{\text{amb}}}{M_i - P_{\text{amb}}},$$

so that $\mathrm{gf_{max}} = 1$ means a compartment has exactly reached its
limit and $\mathrm{gf_{max}} < 0$ means the tissues are undersaturated. The
compartment achieving this maximum is the *leading compartment*; it changes
during a dive.

## Free gas: a single Epstein–Plesset bubble

A single spherical nitrogen bubble sits in the leading compartment at each
instant. Its radius follows the quasi-stationary Epstein–Plesset equation for a
diffusion-driven bubble [4],

$$\frac{dR}{dt} = \frac{D L \left( P_{\text{tissue}} - P_{\text{bubble}} \right)}{R \, P_{\text{bubble}}},
\qquad P_{\text{bubble}} = P_{\text{amb}} + \frac{2\sigma}{R},$$

where the second relation is the Laplace pressure. We use
$\sigma = 0.05$ N/m, $D = 2 \times 10^{-9}$ m²/s and an Ostwald solubility
$L = 0.0165$, taken from the decompression-bubble literature [5, 7]. The
transient term of the full Epstein–Plesset solution, in
$1/\sqrt{\pi D t}$, is neglected: it matters only in the first instants after
nucleation, which are short compared with an ascent of several minutes. The
nucleus is assumed not to disappear, so the radius never falls below its
initial value $R_0 = 5$ µm. The equation is integrated explicitly with a 0.01 s
step.

Two properties of this model must be kept in mind when reading the results. It
does not deplete the gas dissolved around the bubble, so the bubble keeps
growing as long as supersaturation lasts; and it follows one nucleus, not a
population. Both are why we report comparisons over a fixed observation window
rather than absolute sizes.

## Implementation and verification

Both models are written in C. Python generates the profiles, runs the C
programs, assembles the tables and draws the figures; the whole study is
reproduced by `python src/main.py` in about one minute.

Three independent checks were run. First, the C code is compared with the
closed-form Haldane solution and, for the Schreiner case, with a fine
second-order Runge–Kutta integration of $dp/dt = k(P_{\text{insp}}(t) - p)$;
the largest differences are $5.4 \times 10^{-7}$ bar and
$4.7 \times 10^{-7}$ bar respectively. Second, five consistency tests check
that the compartments equilibrate at the surface, saturate after a very long
dive, that the leading compartment is correctly identified, and that the bubble
stays at its nucleus radius while the tissues are undersaturated. Third, the
same profile is run through DecoTengu [10], an independent published
implementation of ZH-L16C: forced onto our coefficients and our nitrogen
fraction, the two implementations agree to better than $10^{-5}$ bar on all
sixteen compartments. The residual difference against DecoTengu's own
coefficients ($0.116$ bar, and on compartment 1 only) comes from its use of a
4 min half-time for that compartment where our coefficient set uses 5 min; the
fifteen others are identical.

# Results

![Six-panel summary of the study. (a) the profiles compared at 30 m; (b) and (c) the two indicators over time; (d) the effect of the ascent rate at all depths; (e) agreement between the two indicators over the 32 scenarios; (f) sensitivity to the initial nucleus radius.](../results/figures/synthesis.png)

## No scenario crosses the limit, but the margin varies widely

Over the 32 reference scenarios, $\mathrm{gf_{max}}$ ranges from 0.616 to
0.870, and over the full sweep from 3 to 60 m/min it never exceeds 0.881. By
construction every scenario is a no-decompression dive — the ceiling stays at
0 m — so this is expected, and it is a first sanity check: the model does not
declare a legal dive illegal. What changes between scenarios is the remaining
margin to the Bühlmann limit, which is what the rest of this section compares.

The leading compartment is compartment 1 to 5 depending on the scenario, most
often 2 or 3 (half-times 8 to 12.5 min). Recreational no-stop diving is
governed by the fast compartments, which is consistent with the 5 min to 20 min
timescales involved.

## The safety stop matters more than the ascent rate

Table 1 separates the two effects. Slowing the ascent from 18 to 5 m/min
lowers $\mathrm{gf_{max}}$ by 0.035 to 0.088 depending on the depth. Adding a
5 m / 3 min stop, at the recommended rate of 10 m/min, lowers it by 0.057 to
0.159 — between two and three times more, and the gap widens with depth.

Table: Effect of the ascent rate and of the safety stop on $\mathrm{gf_{max}}$.

| Depth | Bottom time | 18 → 5 m/min, no stop | Adding the stop at 10 m/min |
| ----- | ----------- | --------------------- | --------------------------- |
| 18 m  | 47 min      | $-0.035$              | $-0.057$                    |
| 25 m  | 20 min      | $-0.060$              | $-0.111$                    |
| 30 m  | 12 min      | $-0.088$              | $-0.144$                    |
| 40 m  |  6 min      | $-0.052$              | $-0.159$                    |

Panel (d) of the figure shows why: without a stop, $\mathrm{gf_{max}}$ rises
steeply between 3 and about 15 m/min and then flattens, because beyond that the
ascent is short compared with the half-time of the leading compartment and
going faster changes little. With a stop, the curves are almost flat over the
whole range: the stop, not the rate, sets the outcome.

This also appears in the ascent rate at which a given margin is lost. Without a
stop, $\mathrm{gf_{max}} = 0.80$ is already reached at 3 m/min at 18 m, 6.0
m/min at 25 m, 11.2 m/min at 30 m and 17.0 m/min at 40 m. With the stop, that
threshold is reached only at 18 m, and only above 11.5 m/min; at 25, 30 and
40 m it is never reached, even at 60 m/min.

At 40 m with a stop the effect of the rate even reverses slightly: 0.662 at
3 m/min against 0.612 at 60 m/min. A slow ascent from 40 m keeps the diver deep
for several more minutes, during which the fast compartments — which are the
leading ones here — continue to load; the stop then governs the final state
either way. The effect is small (0.05) and should not be read as an argument
for fast ascents, but it shows that "slower is always better" is not a property
of the dissolved-gas model.

## The two indicators agree, but not perfectly

Across the 32 scenarios the largest bubble radius ranges only from 189.5 to
218.1 µm, a spread of 15 %, while $\mathrm{gf_{max}}$ spans 40 %. The Spearman
rank correlation between the two indicators is $\rho = 0.79$ (panel e): they
broadly rank the profiles the same way, but they disagree on part of the set.

The clearest disagreement is at 40 m without a stop, where going from 5 to
18 m/min raises $\mathrm{gf_{max}}$ from 0.753 to 0.805 while the largest
radius *falls* from 208.8 to 196.8 µm. The dissolved-gas indicator reads the
peak supersaturation, which a fast ascent increases; the bubble integrates the
supersaturation over time, and a fast ascent shortens the exposure. The two
indicators measure genuinely different things, and the proposal's question —
whether they rank profiles in the same order — has a nuanced answer: mostly
yes, with systematic exceptions at depth.

The narrow spread of the radii is itself a result, and a limitation. Because
the model does not deplete the dissolved gas around the bubble, the bubble
keeps growing for as long as the tissue remains supersaturated, so after 30 min
at the surface all profiles have converged towards similar sizes. The
indicator discriminates between profiles mainly through *when* growth starts,
not through how large the bubble eventually gets.

## The initial nucleus radius sets a threshold, not a scale

Panel (f) shows the sensitivity to $R_0$, the most uncertain parameter of the
bubble model. The behaviour is not a gradual dependence but a threshold. Below
a critical radius the Laplace term $2\sigma/R$ makes the pressure inside the
bubble larger than the tissue tension, and the bubble never grows at all: that
critical radius lies between 1.0 and 1.2 µm at 18 m, and between 0.5 and 0.8 µm
at 40 m — deeper dives, being more supersaturated, can grow smaller nuclei.

Above the threshold, the final size is almost independent of $R_0$: at 18 m,
$R_0$ ranging from 1.2 to 20 µm, a factor of 17, changes the largest radius
only from 217 to 219 µm. The conclusions drawn from the bubble model therefore
do not depend on the exact value chosen for $R_0$, as long as it is above the
critical radius — which is a far more comfortable position than a model whose
output would scale with it.

## Are these results reasonable?

Three arguments support them. The compartment model agrees with an independent
implementation to $10^{-5}$ bar, so the dissolved-gas results are not an
implementation artefact. The no-decompression limits produced by the model
(59 min at 18 m, 26 min at 25 m, 16 min at 30 m, 8 min at 40 m) are of the same
order as published recreational dive tables, which is reassuring given that
nothing was tuned to reproduce them. And the direction of every effect matches diving
practice: slower ascents and a safety stop both reduce supersaturation, and
deeper dives benefit more from the stop — which is why the stop is prescribed.

The bubble results deserve more caution. The absolute radii, of the order of
200 µm, are larger than what the depletion-limited bubbles of the literature
would suggest, which is the expected consequence of neglecting gas depletion.
They should be read as an ordering of scenarios, not as physical sizes.

# Conclusion and outlook

We implemented the sixteen compartments of the Bühlmann ZH-L16C model with the
exact Haldane and Schreiner solutions, coupled them to a single spherical
Epstein–Plesset bubble driven by the most supersaturated compartment, and used
the pair to compare 32 recreational dive scenarios plus a finer sweep of the
ascent rate.

Within this model, the safety stop is the dominant control: at the recommended
ascent rate it lowers the peak supersaturation two to three times more than
halving the ascent rate does, and its advantage grows with depth, reaching
$-0.159$ in gradient factor at 40 m. The effect of the ascent rate saturates
above roughly 15 m/min and, once a stop is performed, becomes almost
negligible. The bubble indicator agrees with the dissolved-gas indicator on the
overall ranking ($\rho = 0.79$) but reverses at depth without a stop, because
the two quantify different things: peak supersaturation against time-integrated
exposure. The bubble results are robust to the initial nucleus radius above a
critical value of about 0.5 to 1.2 µm depending on depth.

Four limitations bound these conclusions. The bubble model ignores the
depletion of dissolved gas around the bubble, which inflates the absolute
radii and compresses the differences between profiles; adding a depletion term,
or a population of nuclei as the Varying Permeability Model does [9], is the
most useful next step. Only square profiles on air are considered, whereas real
recreational dives are multi-level. The bottom time is fixed at 80 % of the
no-decompression limit, so none of the scenarios explores a decompression dive,
where the ascent rate would matter far more. Finally, one reference set of
physiological parameters is used, and the model carries no individual
variability — the very factor that makes decompression sickness hard to predict
in practice.

# Authorship statement

Julie Jacquet implemented the tissue compartment model in C and its validation
against DecoTengu. Floriane Lonchamp implemented the bubble model in C and its
analytical test cases. The model design, the choice of scenarios, the
validation strategy and the writing of this report were shared, and each member
reviewed the other's code.

Most of the work was done side by side on a single computer, so the commit
history of the repository does not reflect this division: a session worked on
by both of us is committed from whichever account was logged in on that
machine, which is Floriane's for all of the December sessions. The authorship
above, not the contributor graph, is the accurate record of who did what.

We used Claude (Anthropic) during this project. It explained the decompression
equations and the C constructs we were unfamiliar with, and helped us find
errors in `src/tissues.c`. An early version of the Bühlmann model, fully
generated by Claude, was used only as a reference to check our results and was
then removed from the repository. Claude was also used to restructure the
repository, to move the indicator calculations from Python into C, to connect
the bubble model to the leading compartment, to write the test suite and the
figures, and to draft this report. All equations, parameters and modelling
choices were decided by us, and every number reported here was produced by the
code in this repository.

# References

[1] Baker, E. C. (1998). *Understanding M-values*. Available at
https://njscuba.net/wp-content/uploads/gear/pdf/deco_m-values.pdf

[2] Bühlmann, A. A., Völlm, E. B., Nussberger, P. (2002). *Tauchmedizin*,
5th ed. Springer, Berlin.

[3] Carturan, D., Boussuges, A., Molenat, F., Burnet, H., Fondarai, J.,
Gardette, B. (2000). Ascent rate and circulating venous bubbles in recreational
diving. *International Journal of Sports Medicine*, 21(7), 459–462.

[4] Epstein, P. S., Plesset, M. S. (1950). On the stability of gas bubbles in
liquid–gas solutions. *Journal of Chemical Physics*, 18(11), 1505–1509.

[5] Gernhardt, M. L. (1985). *Tissue gas bubble dynamics during hypobaric
exposures*. SAE Technical Paper 851337.

[6] Schreiner, H. R., Kelley, P. L. (1971). A pragmatic view of decompression.
In Lambertsen, C. J. (ed.), *Underwater Physiology: Proceedings of the Fourth
Symposium*, Academic Press, New York, 205–219.

[7] Van Liew, H. D., Burkard, M. E. (1993). Density of decompression bubbles
and competition for gas among bubbles, tissue, and blood. *Journal of Applied
Physiology*, 75(5), 2293–2301.

[8] Wienke, B. R. (1992). No-stop time limits, safety stops and ascent rates.
*SPUMS Journal*, 22(4), 192–203.

[9] Yount, D. E., Hoffman, D. C. (1986). On the use of a bubble formation model
to calculate diving tables. *Aviation, Space, and Environmental Medicine*,
57(2), 149–156.

[10] Wróbel, A. *DecoTengu: Dive decompression library*.
https://pypi.org/project/decotengu/

# Appendix

![Supersaturation and bubble radius at 30 m, with and without the safety stop, for the four reference ascent rates.](../results/figures/scenario_d30.png)

![Both indicators against the ascent rate, for the four depths, with and without the safety stop. The dotted line marks the recommended 10 m/min.](../results/figures/gf_max_vs_speed.png)
