Title
Ascent rate, depth and safety stop: nitrogen supersaturation and bubble growth in recreational scuba diving
Authors
Julie Jacquet and Floriane Lonchamp
Geometry
margin=2.5cm
Deviations from project proposal
<<<<<<< HEAD The project stayed close to the original proposal, we kept the same research question, overall scope and two-model approach. As we moved from the proposal to the implementation, we made the following adjustments:

Scenarios. The proposal compared three air profiles at ascent rates of 5 to 30 m/min, with and without a safety stop. We extended this to four depths, four reference ascent rates and the two stop options (32 scenarios), plus a sweep from 3 to 60 m/min. Dive depth therefore became an explicit variable of our research question.

Bottom time. The proposal did not specify it. A single bottom time at every depth would have given very different nitrogen loads, so we set it to 80% of the no-decompression limit computed by our model at each depth. As a consequence, every scenario is a no-decompression dive (the computed ceiling stays at 0 m).

Threshold ascent rate. Since no scenario crosses the Bühlmann limit, there is no single rate at which the dive becomes unsafe in the model. We instead report the rate at which a fixed margin to the limit is lost.

Bubble indicator. The proposal planned to compare profiles through the maximum bubble radius. Because the bubble keeps growing while the tissue is supersaturated, measuring it at surfacing favours fast ascents, whose bubbles simply had less time to grow. Every scenario therefore gets the same 30 min observation period at the surface, and we record the largest radius reached during it.

Division between the languages. In the proposal, Python was intended to handle the post-processing. In the final implementation, we moved all physical calculations, including the summary indicators, to C. Python is now used to generate the dive profiles, run the C programs, collect the results and produce the tables and figures.

Nitrogen narcosis, listed in the proposal as an optional indicator, was not included.

Introduction to the problem
One of the main risks associated with recreational scuba diving is decompression sickness (DCS), which is closely linked to what happens during the ascent. At depth, the increased pressure causes more nitrogen to dissolve in the body's tissues. During the ascent, the surrounding pressure decreases and this nitrogen must gradually leave the tissues. If the pressure drops faster than nitrogen can be eliminated, the tissues may become supersaturated. In these conditions, dissolved gas can form bubbles, which are associated with decompression sickness. Faster ascents have been associated with more circulating venous bubbles in recreational divers [3], which is why training agencies prescribe a limited ascent rate and a safety stop.

Dive computers use decompression models to set the limits and procedures a diver follows during a dive. In this project, we wanted to look more closely at what happens behind these calculations. In particular, we asked ourselves how much the ascent rate and a safety stop change the modelled nitrogen load, and whether two different indicators — dissolved gas in the tissues and the growth of a theoretical bubble — lead to the same conclusions.

Our project is therefore guided by the following question:

How do ascent rate, dive depth and a safety stop affect tissue nitrogen supersaturation and the growth of a theoretical gas bubble in recreational scuba diving?

Scope. We consider single air dives on square profiles: a descent at a fixed 18 m/min, a bottom phase, an ascent at a constant rate with or without a 5 m / 3 min safety stop, and 30 min at the surface. The depths are 18, 25, 30 and 40 m, the reference ascent rates 5, 9, 10 and 18 m/min, and the sweep runs from 3 to 60 m/min. One reference set of physiological parameters is used throughout.

The project does not consider repetitive dives, gas mixtures other than air, individual variability, or estimates of the absolute probability of decompression sickness. We also acknowledge that the single-bubble model is a strong simplification. Therefore, the results presented below should be interpreted as comparisons between scenarios rather than as clinical risk estimates or diving recommendations.

Approach used
We use two mechanistic models. For each dive profile, they simulate how nitrogen behaves in the tissues and how a theoretical bubble evolves. The parameters are specified from the literature rather than fitted to the scenarios studied here.

Dissolved gas: the ZH-L16C compartments
To describe nitrogen uptake and release, we represent the body using the sixteen theoretical tissue compartments of the Bühlmann ZH-L16C model [2]. Their nitrogen half-times range from 5 to 635 min, allowing the model to represent tissues that exchange nitrogen at different rates. Each compartment 
i
i exchanges nitrogen with the breathed gas, whose nitrogen partial pressure at depth 
d
d is

P
insp
=
f
N
2
(
P
surf
+
β
d
−
P
H
2
O
)
,
P 
insp
​
 =f 
N 
2
​
 
​
 (P 
surf
​
 +βd−P 
H 
2
​
 O
​
 ),
with 
f
N
2
=
0.7902
f 
N 
2
​
 
​
 =0.7902, 
P
surf
=
1.01325
P 
surf
​
 =1.01325 bar, 
β
=
0.1
β=0.1 bar/m and 
P
H
2
O
=
0.0627
P 
H 
2
​
 O
​
 =0.0627 bar.

We describe each dive as a sequence of waypoints connected by straight segments. The ambient pressure therefore changes linearly along each segment, which allows us to solve the compartment equation exactly. At constant depth this is the Haldane equation:

\qquad k_i = \frac{\ln 2}{\tau_i},$$

And during a descent or an ascent, where the inspired pressure itself changes
at a rate $R$, the Schreiner equation [6]:

$$P_i(t) = P_{\text{insp}} + R \left( t - \frac{1}{k_i} \right)
- \left( P_{\text{insp}} - P_i(0) - \frac{R}{k_i} \right) e^{-k_i t}.$$

Since we use these exact solutions, the 10 second time step is only used to
sample the results, it does not introduce numerical integration error. This is
ensured by the profile generator, which places every waypoint on the sampling
grid.
=======
The project stayed close to the original proposal, we kept the same research question, overall scope and two-model approach. As we moved from the proposal to the implementation, we made four adjustments:

- **Choice of the bubble indicator:** We originally planned to compare profiles through “the maximum radius” of the bubble. During implementation, we realised that this value depends strongly on the observation window. In our model, the bubble continues to grow while the tissue is supersaturated. Measuring its radius exactly when the diver reaches the surface therefore favours faster ascents: the bubble has simply had less time to grow. To make the comparison fairer, we gave every scenario the same 30 minute observation period at the surface and recorded the largest radius reached during that period.

- **Bottom time:** Our proposal did not specify how long the dives would last, because we didn’t collect enough information at the time.  
  Using the same bottom time at every depth would have made the comparison difficult to interpret, since deeper dives would lead to very different nitrogen loads. We therefore calculate the no-decompression limit predicted by our model at each depth, then set the bottom time to 80% of that limit. This gives us a consistent way to compare the four depths. As a consequence, every scenario studied here is a no-decompression dive; the computed ceiling stays at 0 m throughout.

- **Division between the languages:** In the proposal, Python was intended to handle the post-processing. In the final implementation, we moved all physical calculations, including the summary indicators, to C. Python is now used to generate the dive profiles, run the C programs, collect the results and produce the tables and figures.

- **Nitrogen narcosis** was listed in the proposal as an optional side indicator if time allowed. We didn’t include it in our work.

# Introduction to the problem

One of the main risks associated with recreational scuba diving is decompression sickness (DCS), which is closely linked to what happens during the ascent. At depth, the increased pressure causes more nitrogen to dissolve in the body’s tissues. During the ascent, the surrounding pressure decreases and this nitrogen must gradually leave the tissues. If the pressure drops faster than nitrogen can be eliminated, the tissues may become supersaturated. In these conditions, dissolved gas can form bubbles, which are associated with decompression sickness. Faster ascents have been associated with more circulating venous bubbles in recreational divers [3], which is why training agencies prescribe a limited ascent rate and a safety stop.

Dive computers use decompression models to help divers manage this risk. These models therefore have a practical role to help determine the limits and procedures followed during a dive. In this project, we wanted to look more closely at what happens behind these calculations. In particular, we asked ourselves how much the ascent rate and a safety stop change the modelled nitrogen load, and whether two different indicators - dissolved gas in the tissues and the growth of a theoretical bubble - lead to the same conclusions.

Our project is therefore guided by the following question:

> **How do ascent rate, dive depth and a safety stop affect tissue nitrogen supersaturation and the growth of a theoretical gas bubble in recreational scuba diving?**

**Scope:**  
We consider single air dives on square profiles: a descent at a fixed 18 m/min, a bottom phase, an ascent at a constant rate with or without a 5 m / 3 min safety stop, and 30 min at the surface. Four depths (18, 25, 30 and 40 m), four ascent rates (5, 9, 10 and 18 m/min) and the two stop options give 32 reference scenarios, complemented by a finer sweep of twelve ascent rates from 3 to 60 m/min. One reference set of physiological parameters is used.

The project does not consider repetitive dives, gas mixtures other than air, individual variability, or estimates of the absolute probability of decompression sickness. We also acknowledge that the single-bubble model is a strong simplification. Therefore, the results presented below should be interpreted as comparisons between scenarios rather than as clinical risk estimates or diving recommendations.

# Approach used

We use two mechanistic models. For each dive profile, they simulate how nitrogen behaves in the tissues and how a theoretical bubble evolves. The parameters are specified from the literature rather than fitted to the scenarios studied here.

## Dissolved gas: the ZH-L16C compartments

To describe nitrogen uptake and release, we represent the body using the sixteen theoretical tissue compartments of the Bühlmann ZH-L16C model [2]. Their nitrogen half-times range from 5 to 635 min, allowing the model to represent tissues that exchange nitrogen at different rates. Each compartment $i$ exchanges nitrogen with the breathed gas, whose nitrogen partial pressure at depth $d$ is $$P_{\text{insp}} = f_{\mathrm{N_2}}
\left( P_{\text{surf}} + \beta d - P_{\mathrm{H_2O}} \right),$$ with $f_{\mathrm{N_2}} = 0.7902$, $P_{\text{surf}} = 1.01325$ bar, $\beta = 0.1$ bar/m and $P_{\mathrm{H_2O}} = 0.0627$ bar.

We describe each dive as a sequence of waypoints connected by straight segments. The ambient pressure therefore changes linearly along each segment, which allows us to solve the compartment equation exactly. At constant depth this is the Haldane equation: $$P_i(t) = P_{\text{insp}} + \left( P_i(0) - P_{\text{insp}} \right) e^{-k_i t},
\qquad k_i = \frac{\ln 2}{\tau_i},$$ And during a descent or an ascent, where the inspired pressure itself changes at a rate $R$, the Schreiner equation [6]: $$P_i(t) = P_{\text{insp}} + R \left( t - \frac{1}{k_i} \right)
- \left( P_{\text{insp}} - P_i(0) - \frac{R}{k_i} \right) e^{-k_i t}.$$

Since we use these exact solutions, the 10 second time step is only used to sample the results, it does not introduce numerical integration error. This is ensured by the profile generator, which places every waypoint on the sampling grid.
>>>>>>> 6781f46cc5ce0b516413ecf4b8b379b665e4247d

Each compartment tolerates a maximum nitrogen pressure at a given ambient pressure, the M-value, written as in Baker [1]: $M_i = a_i + P_{\text{amb}} / b_i$. We report the gradient factor of the most loaded compartment, $$\mathrm{gf_{max}} = \max_i \frac{P_i - P_{\text{amb}}}{M_i - P_{\text{amb}}},$$ so that $\mathrm{gf_{max}} = 1$ means a compartment has exactly reached its limit and $\mathrm{gf_{max}} < 0$ means the tissues are undersaturated. The compartment achieving this maximum is the *leading compartment*; it changes during a dive.

## Free gas: a single Epstein-Plesset bubble

For the second model, we follow one spherical nitrogen bubble associated with the leading compartment at each instant. Its radius follows the quasi-stationary Epstein-Plesset equation for a diffusion-driven bubble [4]: $$\frac{dR}{dt} = \frac{D L
\left( P_{\text{tissue}} - P_{\text{bubble}} \right)}{R \, P_{\text{bubble}}},
\qquad P_{\text{bubble}} = P_{\text{amb}} + \frac{2\sigma}{R},$$ where the second relation is the Laplace pressure. We use $\sigma = 0.05$ N/m, $D = 2 \times 10^{-9}$ m$^2$/s and an Ostwald solubility $L = 0.0165$, taken from the decompression-bubble literature [5, 7]. The transient term of the full Epstein-Plesset solution, in $1/\sqrt{\pi D t}$, is neglected; it matters only in the first instants after nucleation, which are short compared with an ascent of several minutes. The nucleus is assumed not to disappear, so the radius never falls below its initial value $R_0 = 5~\mu$m. The equation is integrated explicitly with a 0.01 s step.

<<<<<<< HEAD
## Free gas: a single Epstein–Plesset bubble

For the second model, we follow one spherical nitrogen bubble associated with
the leading compartment at each instant. Its radius follows the
quasi-stationary Epstein–Plesset equation for a diffusion-driven bubble [4]:

$$\frac{dR}{dt} = \frac{D L \left( P_{\text{tissue}} - P_{\text{bubble}} \right)}{R \, P_{\text{bubble}}},
\qquad P_{\text{bubble}} = P_{\text{amb}} + \frac{2\sigma}{R},$$

where the second relation is the Laplace pressure. We use $\sigma = 0.05$ N/m,
$D = 2 \times 10^{-9}$ m²/s and an Ostwald solubility $L = 0.0165$, taken from
the decompression-bubble literature [5, 7]. The transient term of the full
Epstein–Plesset solution, in $1/\sqrt{\pi D t}$, is neglected; it matters only
in the first instants after nucleation, which are short compared with an ascent
of several minutes. The nucleus is assumed not to disappear, so the radius
never falls below its initial value $R_0 = 5$ µm. The equation is integrated
explicitly with a 0.01 s step.

Three simplifications matter when interpreting this model. First, the
Epstein–Plesset equation describes a bubble in a liquid. In a tissue, the
surrounding matrix resists deformation and adds an elastic pressure on the
bubble, which slows its growth; our model ignores this term and therefore
overestimates growth. Second, it does not account for the depletion of
dissolved gas around the bubble, so the bubble keeps growing for as long as
supersaturation persists. Third, it follows a single nucleus rather than a
population of bubbles. For these reasons, we mainly use this model to compare
scenarios over a fixed observation period, rather than to predict realistic
absolute bubble sizes.

## Implementation and verification

The two models are implemented in C. Python handles the workflow around them:
it generates the profiles, runs the C programs, gathers the outputs and creates
the tables and figures. The full study can be reproduced by
`python src/main.py` in about a minute.

Three independent checks were run:

1. The C code agrees with the closed-form Haldane solution and with a fine
   Runge–Kutta integration of the Schreiner case to within
   $5.4 \times 10^{-7}$ bar.
2. Seven consistency tests check that the compartments equilibrate at the
   surface, saturate after a very long dive, that the leading compartment is
   correctly identified, and that the bubble stays at its nucleus radius while
   the tissues are undersaturated.
3. On the same profile, DecoTengu [10], an independent implementation of
   ZH-L16C, agrees with our code to better than $10^{-5}$ bar on all sixteen
   compartments once set to our coefficients; with its own coefficients, only
   compartment 1 differs (4 min half-time instead of 5 min).

# Results

We first look at the tissue supersaturation predicted by the Bühlmann model,
then compare it with the bubble indicator. This makes it possible to see both
where the two models lead to similar conclusions and where their predictions
differ.

![Six-panel summary of the study. (a) the profiles compared at 30 m; (b) and (c) the two indicators over time; (d) the effect of the ascent rate at all depths; (e) agreement between the two indicators over the 32 scenarios; (f) sensitivity to the initial nucleus radius.](../results/figures/synthesis.png)

## No scenario crosses the limit, but the margin varies widely

Across the 32 reference scenarios, $\mathrm{gf_{max}}$ ranges from 0.616 to
0.870. Over the wider ascent-rate sweep, from 3 to 60 m/min, it remains below
0.881. This is consistent with how we designed the scenarios: all dives stay
within the model's no-decompression limit, with a ceiling of 0 m. The values
are still useful, however, because they show how the remaining margin to the
Bühlmann limit changes from one profile to another.

The leading compartment varies between compartments 1 and 5, although
compartments 2 and 3 are the most common (half-times of 8 to 12.5 min). This
means that the results are generally driven by the faster compartments, which
is consistent with the relatively short timescales of recreational no-stop
dives.

## The safety stop matters more than the ascent rate

Table 1 allows us to compare the two effects separately. Reducing the ascent
rate from 18 to 5 m/min lowers $\mathrm{gf_{max}}$ by 0.035 to 0.088, depending
on the depth. Adding a 5 m / 3 min safety stop, while ascending at 10 m/min,
produces a larger reduction: between 0.057 and 0.159. In these scenarios, the
effect of the stop is therefore 1.6 to 3 times greater, and the difference is
largest at 40 m.
=======
There are two important simplifications to keep in mind when interpreting this model. First, it does not account for the depletion of dissolved gas around the bubble, meaning that the bubble can continue growing for as long as supersaturation persists. Second, it follows a single nucleus rather than a population of bubbles. For these reasons, we mainly use this model to compare scenarios over a fixed observation period, rather than to predict realistic absolute bubble sizes.

## Implementation and verification

The two models are implemented in C. Python handles the workflow around them: it generates the profiles, runs the C programs, gathers the outputs and creates the tables and figures. The full study can be reproduced by `python src/main.py` in about a minute.

Three independent checks were run:

1.  The C code is compared with the closed-form Haldane solution and, for the Schreiner case, with a fine second-order Runge–Kutta integration of $dp/dt = k(P_{\text{insp}}(t) - p)$; the largest differences are $5.4 \times 10^{-7}$ bar and $4.7 \times 10^{-7}$ bar respectively.

2.  Five consistency tests check that the compartments equilibrate at the surface, saturate after a very long dive, that the leading compartment is correctly identified, and that the bubble stays at its nucleus radius while the tissues are undersaturated.

3.  The same profile is run through DecoTengu [10], an independent published implementation of ZH-L16C: forced onto our coefficients and our nitrogen fraction, the two implementations agree to better than $10^{-5}$ bar on all sixteen compartments. The residual difference against DecoTengu’s own coefficients ($0.116$ bar, and on compartment 1 only) comes from its use of a 4 min half-time for that compartment where our coefficient set uses 5 min; the fifteen others are identical.

# Results

We first look at the tissue supersaturation predicted by the Bühlmann model, then compare it with the bubble indicator. This makes it possible to see both where the two models lead to similar conclusions and where their predictions differ.

![Six-panel summary of the study](synthesis.png)

*Six-panel summary of the study. (a) the profiles compared at 30 m; (b) and (c) the two indicators over time; (d) the effect of the ascent rate at all depths; (e) agreement between the two indicators over the 32 scenarios; (f) sensitivity to the initial nucleus radius.*

## No scenario crosses the limit, but the margin varies widely

Across the 32 reference scenarios, $\mathrm{gf_{max}}$ ranges from 0.616 to 0.870. Over the wider ascent-rate sweep, from 3 to 60 m/min, it remains below 0.881. This is consistent with how we designed the scenarios: all dives stay within the model’s no-decompression limit, with a ceiling of 0 m. The values are still useful, however, because they show how the remaining margin to the Bühlmann limit changes from one profile to another.

The leading compartment varies between compartments 1 and 5, although compartments 2 and 3 are the most common (half-times of 8 to 12.5 min). This means that the results are generally driven by the faster compartments, which is consistent with the relatively short timescales of recreational no-stop dives.

## The safety stop matters more than the ascent rate

Table <a href="#tab:effects" data-reference-type="ref" data-reference="tab:effects">1</a> allows us to compare the two effects separately. Reducing the ascent rate from 18 to 5 m/min lowers $\mathrm{gf_{max}}$ by 0.035 to 0.088, depending on the depth. Adding a 5 m / 3 min safety stop, while ascending at 10 m/min, produces a larger reduction: between 0.057 and 0.159. In these scenarios, the effect of the stop is therefore around two to three times greater, and the difference becomes more pronounced at greater depths.
>>>>>>> 6781f46cc5ce0b516413ecf4b8b379b665e4247d

<div id="tab:effects">

| Depth | Bottom time | $18 \rightarrow 5$ m/min, no stop | Adding the stop at 10 m/min |
|:------|:------------|----------------------------------:|----------------------------:|
| 18 m  | 47 min      |                          $-0.035$ |                    $-0.057$ |
| 25 m  | 20 min      |                          $-0.060$ |                    $-0.111$ |
| 30 m  | 12 min      |                          $-0.088$ |                    $-0.144$ |
| 40 m  | 6 min       |                          $-0.052$ |                    $-0.159$ |

<<<<<<< HEAD
Panel (d) of the figure helps explain this difference. Without a safety stop,
$\mathrm{gf_{max}}$ increases rapidly as the ascent rate rises from 3 to about
15 m/min, then the curves begin to flatten. At higher rates, the ascent becomes
short compared with the half-time of the leading compartment, so increasing the
speed further has a smaller effect. When a safety stop is included, the curves
are almost flat across the full range. In these scenarios, the stop has a much
stronger influence on the final result than the ascent rate.

This also appears in the ascent rate at which a given margin is lost. Without a
stop, $\mathrm{gf_{max}} = 0.80$ is already reached at 3 m/min at 18 m,
6.0 m/min at 25 m, 11.2 m/min at 30 m and 17.0 m/min at 40 m. With the stop,
that threshold is reached only at 18 m, and only above 11.5 m/min; at 25, 30
and 40 m it is never reached, even at 60 m/min.

At 40 m with a stop, the effect of the rate even reverses slightly (0.662 at
3 m/min against 0.612 at 60 m/min): a slow ascent keeps the diver deep for
longer, where the fast leading compartments keep loading. The effect is small
and is no argument for fast ascents, but "slower is always better" is not a
property of the dissolved-gas model.

## The two indicators agree, but not perfectly

Across the 32 scenarios the largest bubble radius ranges only from 189.5 to
218.1 µm, a spread of 15%, while $\mathrm{gf_{max}}$ spans 40%. The Spearman
rank correlation between the two indicators is $\rho = 0.79$ (panel e): they
broadly rank the profiles the same way, but they disagree on part of the set.

The clearest disagreement is at 40 m without a stop, where going from 5 to
18 m/min raises $\mathrm{gf_{max}}$ from 0.753 to 0.805 while the largest
radius *falls* from 208.8 to 196.8 µm. The dissolved-gas indicator reads the
peak supersaturation, which a fast ascent increases; the bubble integrates the
supersaturation over time, and a fast ascent shortens the exposure. The two
indicators measure genuinely different things: they mostly rank the profiles in
the same order, with systematic exceptions at depth.

The narrow spread of the radii is itself a result and a limitation. Because the
model does not deplete the dissolved gas around the bubble, the bubble keeps
growing for as long as the tissue remains supersaturated, so after 30 min at
the surface all profiles have converged towards similar sizes. The indicator
discriminates between profiles mainly through *when* growth starts, not through
how large the bubble eventually gets.

## The initial nucleus radius sets a threshold, not a scale

Panel (f) shows the sensitivity to $R_0$, the most uncertain parameter of the
bubble model. Below a critical radius, the Laplace term $2\sigma/R$ keeps the
bubble pressure above the tissue tension and the bubble never grows; this
radius is 1.0–1.2 µm at 18 m and 0.5–0.8 µm at 40 m, where supersaturation is
higher. Above it, the final size barely depends on $R_0$: at 18 m, $R_0$ from
1.2 to 20 µm changes the largest radius only from 217 to 219 µm. Our
conclusions therefore do not depend on the exact value of $R_0$.

## Are these results reasonable?

The no-decompression limits produced by the model (59, 26, 16 and 8 min at 18,
25, 30 and 40 m) are of the same order as published recreational tables [8],
although nothing was tuned to reproduce them, and every effect goes in the
direction of diving practice. The bubble radii, around 200 µm, are larger than
expected for real bubbles, a direct consequence of ignoring gas depletion and
tissue elasticity; they should be read as a way of comparing scenarios, not as
realistic sizes.

# Conclusion and outlook

In this project, we combined a sixteen-compartment Bühlmann ZH-L16C model with
a single Epstein–Plesset bubble driven by the leading compartment, and used
them to compare 32 dive scenarios and a finer range of ascent rates.

Our results suggest that, within the assumptions of the model, the safety stop
has a stronger effect on peak supersaturation than reducing the ascent rate. At
the recommended ascent rate, adding the stop lowers the gradient factor by 1.6
to 3 times as much as reducing the ascent rate from 18 to 5 m/min. This
difference becomes larger with depth, reaching $-0.159$ at 40 m. We also found
that the effect of ascent rate becomes smaller above roughly 15 m/min and is
almost negligible when a safety stop is included.

The bubble model gives a broadly similar ranking of the scenarios
($\rho = 0.79$), although the two indicators do not always agree. At greater
depths and without a safety stop, they can even rank profiles in opposite ways.
This is because they describe different aspects of the process: the gradient
factor reflects peak supersaturation, whereas bubble growth depends on how long
supersaturation lasts. Finally, the sensitivity analysis suggests that, once
the initial nucleus radius is above a critical value (around 0.5 to 1.2 µm
depending on depth), the predicted maximum radius changes very little.

These conclusions should nevertheless be considered in light of several
limitations. The bubble model does not account for the depletion of dissolved
gas around the bubble. This leads to larger predicted radii and reduces the
differences between profiles. A useful next step would be to include gas
depletion, or to model a population of nuclei, as in the Varying Permeability
Model [9]. We also considered only square profiles using air, whereas real
recreational dives often involve several depth levels. The bottom time is set
to 80% of the modelled no-decompression limit. As a result, none of our
scenarios is a decompression dive, even though ascent rate may have a much
greater influence in dives that require decompression stops. Finally, we use a
single reference set of physiological parameters and do not account for
differences between divers. This is an important limitation, since individual
variability is one of the reasons why decompression sickness is difficult to
predict in practice.

# Authorship statement

Most of the work was done side by side on a single computer, so the division
below says who led each part rather than who worked on it alone. Floriane wrote
the two C programs, `src/tissues.c` and `src/bubble.c`. Julie built the Python
workflow around them: the generation of the dive profiles, the execution of the
C programs and the assembly of the result tables, and she carried out the
validation against DecoTengu. Everything else we did together — the model
design, the choice of scenarios, the validation strategy and the report — and
each of us read and corrected the other's code as it was written.

We used Claude (Anthropic) during this project. It explained the decompression
equations and the C constructs we were unfamiliar with and helped us find
errors in `src/tissues.c`. An early version of the Bühlmann model, fully
generated by Claude, was used only as a reference to check our results and was
then removed from the repository. Claude was also used to restructure the
repository, to move the indicator calculations from Python into C, to connect
the bubble model to the leading compartment, to write the test suite and the
figures. All equations, parameters and modelling choices were decided by us,
and every number reported here was produced by the code in this repository.
=======
Effect of the ascent rate and of the safety stop on $\mathrm{gf_{max}}$.

</div>

Panel (d) of Figure <a href="#fig:synthesis" data-reference-type="ref" data-reference="fig:synthesis">1</a> helps explain this difference. Without a safety stop, $\mathrm{gf_{max}}$ increases rapidly as the ascent rate rises from 3 to about 15 m/min, then the curves begin to flatten. At higher rates, the ascent becomes short compared with the half-time of the leading compartment, so increasing the speed further has a smaller effect. When a safety stop is included, the curves are almost flat across the full range. In these scenarios, the stop has a much stronger influence on the final result than the ascent rate.

This also appears in the ascent rate at which a given margin is lost. Without a stop, $\mathrm{gf_{max}} = 0.80$ is already reached at 3 m/min at 18 m, 6.0 m/min at 25 m, 11.2 m/min at 30 m and 17.0 m/min at 40 m. With the stop, that threshold is reached only at 18 m, and only above 11.5 m/min; at 25, 30 and 40 m it is never reached, even at 60 m/min.

At 40 m with a stop the effect of the rate even reverses slightly: 0.662 at 3 m/min against 0.612 at 60 m/min. A slow ascent from 40 m keeps the diver deep for several more minutes, during which the fast compartments, which are the leading ones here, continue to load; the stop then governs the final state either way. The effect is small and should not be read as an argument for fast ascents, but it shows that “slower is always better” is not a property of the dissolved-gas model.

## The two indicators agree, but not perfectly

Across the 32 scenarios the largest bubble radius ranges only from 189.5 to 218.1 $\mu$m, a spread of 15%, while $\mathrm{gf_{max}}$ spans 40%. The Spearman rank correlation between the two indicators is $\rho = 0.79$ (panel e): they broadly rank the profiles the same way, but they disagree on part of the set.

The clearest disagreement is at 40 m without a stop, where going from 5 to 18 m/min raises $\mathrm{gf_{max}}$ from 0.753 to 0.805 while the largest radius *falls* from 208.8 to 196.8 $\mu$m. The dissolved-gas indicator reads the peak supersaturation, which a fast ascent increases; the bubble integrates the supersaturation over time, and a fast ascent shortens the exposure. The two indicators measure genuinely different things, and the proposal’s question, whether they rank profiles in the same order, has a nuanced answer: mostly yes, with systematic exceptions at depth.

The narrow spread of the radii is itself a result and a limitation. Because the model does not deplete the dissolved gas around the bubble, the bubble keeps growing for as long as the tissue remains supersaturated, so after 30 min at the surface all profiles have converged towards similar sizes. The indicator discriminates between profiles mainly through *when* growth starts, not through how large the bubble eventually gets.

## The initial nucleus radius sets a threshold, not a scale

Panel (f) shows the sensitivity to $R_0$, the most uncertain parameter of the bubble model. The behaviour is not a gradual dependence but a threshold. Below a critical radius the Laplace term $2\sigma/R$ makes the pressure inside the bubble larger than the tissue tension, and the bubble never grows at all: that critical radius lies between 1.0 and 1.2 $\mu$m at 18 m, and between 0.5 and 0.8 $\mu$m at 40 m; deeper dives, being more supersaturated, can grow smaller nuclei.

Above the threshold, the final size is almost independent of $R_0$: at 18 m, $R_0$ ranging from 1.2 to 20 $\mu$m, a factor of 17, changes the largest radius only from 217 to 219 $\mu$m. The conclusions drawn from the bubble model therefore do not depend on the exact value chosen for $R_0$, as long as it is above the critical radius; which is a far more comfortable position than a model whose output would scale with it.

## Are these results reasonable?

Several checks help us assess whether the results are reasonable. First, the compartment model agrees with an independent implementation to within $10^{-5}$ bar. This gives us confidence that the dissolved-gas results are not simply due to an implementation error. The no-decompression limits produced by the model (59 min at 18 m, 26 min at 25 m, 16 min at 30 m, 8 min at 40 m) are of the same order as published recreational dive tables [8], which is reassuring given that nothing was tuned to reproduce them. And the direction of every effect matches diving practice: slower ascents and a safety stop both reduce supersaturation, and deeper dives benefit more from the stop; which is why the stop is prescribed.

The bubble results need to be interpreted more cautiously. The predicted radii are around 200 $\mu$m, which is larger than expected for bubbles whose growth is limited by the available dissolved gas. This is a direct consequence of the fact that our model does not include gas depletion. The values should therefore be understood as a way of comparing scenarios, not as realistic predictions of bubble size.

# Conclusion and outlook

In this project, we combined two models to study how the ascent profile affects nitrogen behaviour during recreational dives. The first describes nitrogen uptake and release in the sixteen Bühlmann ZH-L16C tissue compartments, using the exact Haldane and Schreiner solutions. The second follows the growth of a theoretical Epstein-Plesset bubble, driven by the most supersaturated compartment. We used these models to compare 32 dive scenarios, as well as a more detailed range of ascent rates.

Our results suggest that, within the assumptions of the model, the safety stop has a stronger effect on peak supersaturation than reducing the ascent rate. At the recommended ascent rate, adding the stop lowers the gradient factor by around two to three times as much as reducing the ascent rate from 18 to 5 m/min. This difference becomes larger with depth, reaching $-0.159$ at 40 m. We also found that the effect of ascent rate becomes smaller above roughly 15 m/min and is almost negligible when a safety stop is included.

The bubble model gives a broadly similar ranking of the scenarios ($\rho = 0.79$), although the two indicators do not always agree. At greater depths and without a safety stop, they can even rank profiles in opposite ways. This is because they describe different aspects of the process: the gradient factor reflects peak supersaturation, whereas bubble growth depends on how long supersaturation lasts. Finally, the sensitivity analysis suggests that, once the initial nucleus radius is above a critical value (around 0.5 to 1.2 $\mu$m depending on depth), the predicted maximum radius changes very little.

These conclusions should nevertheless be considered in light of several limitations. The bubble model does not account for the depletion of dissolved gas around the bubble. This leads to larger predicted radii and reduces the differences between profiles. A useful next step would be to include gas depletion, or to model a population of nuclei, as in the Varying Permeability Model [9]. We also considered only square profiles using air, whereas real recreational dives often involve several depth levels. The bottom time is set to 80% of the modelled no-decompression limit. As a result, none of our scenarios is a decompression dive, even though ascent rate may have a much greater influence in dives that require decompression stops. Finally, we use a single reference set of physiological parameters and do not account for differences between divers. This is an important limitation, since individual variability is one of the reasons why decompression sickness is difficult to predict in practice.

# Authorship statement

Julie implemented the tissue compartment model in C and carried out its validation against DecoTengu. Floriane implemented the bubble model in C and developed its analytical test cases. We worked together on the overall model design, the choice of scenarios and the validation strategy. We also wrote the report jointly and each reviewed the other’s code.

We used Claude (Anthropic) during this project. It explained the decompression equations and the C constructs we were unfamiliar with and helped us find errors in `src/tissues.c`. An early version of the Bühlmann model, fully generated by Claude, was used only as a reference to check our results and was then removed from the repository. Claude was also used to restructure the repository, to move the indicator calculations from Python into C, to connect the bubble model to the leading compartment, to write the test suite and the figures. All equations, parameters and modelling choices were decided by us, and every number reported here was produced by the code in this repository.
>>>>>>> 6781f46cc5ce0b516413ecf4b8b379b665e4247d

# References

[1]  
Baker, E. C. (1998). *Understanding M-values*. Available at <https://njscuba.net/wp-content/uploads/gear/pdf/deco_m-values.pdf>

[2]  
Bühlmann, A. A., Völlm, E. B., Nussberger, P. (2002). *Tauchmedizin*, 5th ed. Springer, Berlin.

[3]  
Carturan, D., Boussuges, A., Molenat, F., Burnet, H., Fondarai, J., Gardette, B. (2000). Ascent rate and circulating venous bubbles in recreational diving. *International Journal of Sports Medicine*, 21(7), 459–462.

[4]  
Epstein, P. S., Plesset, M. S. (1950). On the stability of gas bubbles in liquid–gas solutions. *Journal of Chemical Physics*, 18(11), 1505–1509.

[5]  
Gernhardt, M. L. (1985). *Tissue gas bubble dynamics during hypobaric exposures*. SAE Technical Paper 851337.

[6]  
Schreiner, H. R., Kelley, P. L. (1971). A pragmatic view of decompression. In Lambertsen, C. J. (ed.), *Underwater Physiology: Proceedings of the Fourth Symposium*, Academic Press, New York, 205–219.

[7]  
Van Liew, H. D., Burkard, M. E. (1993). Density of decompression bubbles and competition for gas among bubbles, tissue, and blood. *Journal of Applied Physiology*, 75(5), 2293–2301.

[8]  
Wienke, B. R. (1992). No-stop time limits, safety stops and ascent rates. *SPUMS Journal*, 22(4), 192–203.

[9]  
Yount, D. E., Hoffman, D. C. (1986). On the use of a bubble formation model to calculate diving tables. *Aviation, Space, and Environmental Medicine*, 57(2), 149–156.

<<<<<<< HEAD
[10] Wróbel, A. *DecoTengu: Dive decompression library*.
https://pypi.org/project/decotengu/
=======
[10]  
Wróbel, A. *DecoTengu: Dive decompression library*. <https://pypi.org/project/decotengu/>
>>>>>>> 6781f46cc5ce0b516413ecf4b8b379b665e4247d
