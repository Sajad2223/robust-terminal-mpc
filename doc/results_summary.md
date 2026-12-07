# Experimental results (actual numbers)

All numbers below are produced by the scripts in `experiments/` with the
fixed seeds in the repository; nothing is fabricated. Figures are in
`plots/`. Scaled areas refer to the coordinates $S_x = \mathrm{diag}(0.2, 20)$.

## Bank (offline design, `design_bank`, `results_table`)

| pair | $\alpha_i$ | area (scaled) | $c_A$ half-axis | $T$ half-axis | $\bar d_{\max}$ | bias $\bar d_e$ | $s^*$ |
|---|---|---|---|---|---|---|---|
| OP330-nom  | 3.214 | 0.0455 | 0.0135 mol/L | 4.65 K | 0.00044 | 0.00230 | 0.193 |
| OP350-nom  | 1.913 | 0.0304 | 0.0139 mol/L | 3.37 K | 0.00079 | 0.00461 | 0.172 |
| OP390-nom  | 1.628 | 0.0239 | 0.0144 mol/L | 2.11 K | 0.00126 | 0.00693 | 0.181 |
| OP350-foul | 0.962 | 0.0187 | 0.0113 mol/L | 2.35 K | 0.00109 | 0.00462 | 0.236 |

Per-frequency mixed-mu peak upper bounds (weighted performance channel,
`mu_crosscheck`): 0.810, 0.919, 0.942, 0.802 (all $< 1$, consistent with
feasibility of the constant-multiplier certificates; upper and lower bounds
coincide to three digits, so the frequency-gridded test is tight and the
remaining conservatism is attributable to the constant-multiplier
restriction). $s^*$ is the hypothesis-granularity design rule: the box
scale at which the within-box equilibrium bias meets the certified RPI
tolerance $\bar d_{\max}$; certified-RPI hypothesis boxes must be about 5x
narrower than the case-study radii (Assumption A5 discussion).

The synthesis-stage mu values reported by `musyn` (2.9 to 6.6) are computed
with the preliminary disturbance weight $1/\sqrt{\hat g_d}$ and overstate
the final test; the certificate and the per-frequency cross-check at the
final $g_d$ are the meaningful quantities.

Monte Carlo validation of the certificates on the true nonlinear plant
(`test_synthesis`, 20000 samples in $\mathcal X_f \times \Theta$): zero
violations of the decrease inequality, zero violations of invariance, zero
input-constraint violations; empirical worst remainder is 0.38 of the
analytic bound.

## E1: terminal sets, feasible regions, uncertainty sweep

Certified terminal-set areas at the nominal radii (OP350, scaled):

| method | area | notes |
|---|---|---|
| (a) proposed mu pair | 0.0304 | $\alpha = 1.913$ |
| (c) unstructured ball, same LMI machinery | 0.0193 | 64 percent of (a) |
| (b) LQR + lumped Lipschitz ball (Chen-Allgower style) | 0 | collapses: no $\kappa_m$ admits a nonempty set at the unstable OP |
| (d) terminal equality | 0 | by definition |

N-step feasible regions (N = 100, 41 x 41 grid over the constraint box,
fraction of grid points with feasible NMPC):

| method | feasible fraction |
|---|---|
| (a) proposed mu pair | 0.664 |
| (c) unstructured ball | 0.660 |
| (d) terminal equality | 0.645 |

With a long horizon (N = 100, one minute) the N-step regions differ only
modestly: the horizon, not the terminal set, dominates the region size at
this N. The terminal-set comparison and the uncertainty sweep are where the
structural difference appears. (b) has no certified set at the nominal
radii, hence no certified region.

Certified-area sweep versus uncertainty level $\rho$ (controllers fixed
from the nominal designs, certificates re-run per $\rho$; OP350):

| $\rho$ | proposed mu | unstructured ball | LQR + ball | bias $\bar d_e$ | $\bar d_{\max}$ mu / unstr |
|---|---|---|---|---|---|
| 0.25 | 0.0258 | 0.0346 | 0.0023 | 0.0011 | 0.0010 / 0.0006 |
| 0.50 | 0.0277 | 0.0312 | 0.0005 | 0.0023 | 0.0010 / 0.0005 |
| 0.75 | 0.0294 | 0.0250 | 0 | 0.0035 | 0.0009 / 0.0004 |
| 1.00 | 0.0304 | 0.0193 | 0 | 0.0046 | 0.0008 / 0.0004 |
| 1.50 | 0.0313 | 0.0096 | 0 | 0.0069 | 0.0008 / 0.0002 |
| 2.00 | 0.0318 | 0.0029 | 0 | 0.0093 | 0.0007 / 0.0001 |
| 2.50 | 0.0322 | 0 | 0 | 0.0116 | 0.0007 / 0 |
| 3.00 | 0.0311 | 0 | 0 | 0.0140 | 0.0007 / 0 |

Reading: the LQR + lumped-ball certificate (the Chen-Allgower style
construction) collapses first, already between $\rho = 0.5$ and $0.75$; the
unstructured-ball certificate decays steadily and collapses between
$\rho = 2.0$ and $2.5$; the structured mu certificate is essentially flat
out to $\rho = 3$, because its limiting factor is the linearization
remainder rather than the parametric radius, which it carries in real
repeated-scalar blocks instead of a norm ball. Honest caveat: at small
uncertainty ($\rho = 0.25$) the unstructured ball certifies a LARGER set
than the structured test (0.0346 vs 0.0258); the structured multiplier
machinery only pays once the parametric contribution is significant, and
the proposed-method curve uses the gain synthesized at $\rho = 1$, which is
suboptimal at small $\rho$. The certified bias tolerance $\bar d_{\max}$
shows the same pattern in the second mechanism: the unstructured
certificate loses its entire bias budget by $\rho = 2.5$ while the
structured one retains a roughly constant tolerance.

## E2: Monte Carlo over Theta and noise

100 runs, 300 steps each, $\theta$ sampled uniformly in the OP350 hypothesis
box, noise uniform at the stated bounds, perturbed starts up to
$\pm 0.08$ mol/L and $\pm 10$ K; proposed scheme (mu pair + supervisor)
against terminal-equality NMPC (`E2_montecarlo`):

| metric | mu + supervisor | terminal equality |
|---|---|---|
| closed-loop cost, median [5, 95 percent] | 2.397 [0.332, 8.653] | 2.397 [0.332, 8.653] |
| constraint-violation steps (of 30000) | 21 | 86 |
| infeasible steps (of 30000) | 61 | 114 |
| mean solve time | 17.9 ms | 15.3 ms |
| true hypothesis falsified (soundness, Prop. 1) | 0 / 100 runs | n/a |
| $\mathcal X_f$ entered / invariance violations | 100 / 100, 0 | n/a |

Observations. (i) The closed-loop cost distributions are identical to the
printed digits: on moderate perturbations both controllers fly the same
trajectories, and the terminal ingredients are rarely active. The value of
the proposed pair is not closed-loop cost on easy runs; it is 4x fewer
constraint-violation steps, half the infeasible steps, the validity of the
certificates, and the survival of the certified set at uncertainty levels
where the alternatives have none (E1). (ii) Soundness holds empirically:
the hypothesis containing the true parameter was never falsified in any
run. (iii) Empirical invariance: every run entered $\mathcal X_f$ and none
left it, although the certified tolerance $\bar d_{\max}$ is exceeded by
the physical bias (the measured conservatism of Assumption A5). (iv) The
residual violation steps (0.07 percent) reflect that state constraints are
not tightened against noise along the horizon in this implementation.

## E3: transition with mid-run fouling step (`E3_transition_drift`)

Scenario: start at the OP330 equilibrium, command OP350 at step 101, true
$UA$ drops 12 percent (fouling step) at step 350; 700 steps, noise at the
stated bounds. Results:

- Switches (step, from, to): (101, OP330, OP350-nom), (351, OP350-nom, OP350-foul).
- The fouling event is reacted to at step 351, one supervisor tick after the
  step: the post-step window is inconsistent with every constant parameter
  vector, so the supervisor enters the declared safe fallback, which selects
  the conservative OP350-foul pair, and re-identifies.
- Re-identification events at steps 351 to 386 (8 events spanning exactly
  the 40-step window straddle), after which OP350-nom is persistently
  falsified (from step 391) and OP350-foul is retained unfalsified.
- Feasibility: 700/700 steps feasible, 8 fallback steps (during the
  straddle), zero constraint violations.
- Final state (0.4999, 349.99) against target (0.5000, 350.00).

## E4: supervisor ablations

Scenario identical to E3 (same noise realization across all modes; 700
steps, transition at 101, fouling step at 350). `E4_ablation`:

| mode | closed-loop cost | violations | infeasible | fallback steps | switches |
|---|---|---|---|---|---|
| supervisor off (fixed pair after command) | 81.158 | 0 | 0 | 0 | 1 |
| oracle (true theta known) | 79.270 | 0 | 0 | 0 | 2 |
| prediction-error selection (MASSC style) | 79.442 | 0 | 0 | 0 | 2 |
| proposed unfalsified selection | 79.270 | 0 | 0 | 8 | 2 |

The unfalsified supervisor reproduces the oracle cost to all printed digits;
its only price is 8 fallback steps during the re-identification transient
while the data window straddles the fouling step. The prediction-error
selector also adapts on this scenario (cost 0.2 percent above oracle) but
carries no soundness guarantee: it can switch on a noise realization,
whereas falsification-based retirement is provably sound (Proposition 1).
The supervisor-off run pays 2.4 percent in cost and, more importantly, runs
permanently on a hypothesis whose certificates do not cover the true plant
after the drift. All modes keep feasibility at every step on this scenario;
the differences at these noise levels are in cost and in which guarantees
remain valid, not in survival.

## Honest assessment (where the method underperforms)

The method's measured advantages are concentrated exactly where its theory
says they should be, and its weaknesses are equally clear. First, with a
long horizon (N = 100) the N-step feasible regions of the proposed,
unstructured, and terminal-equality designs differ by only 2 to 3 percent
of the constraint box: when the horizon does the work, the terminal set
buys little region of attraction, so the headline E1 gain is in the
certified-set area and its survival under uncertainty, not in the feasible
region at this horizon length. Second, at small parametric radius
($\rho = 0.25$) the unstructured-ball certificate actually certifies a 34
percent LARGER set than the structured one: the multiplier machinery has a
fixed price, and structure only pays once the parametric contribution
dominates the remainder (crossover near $\rho \approx 0.6$ here). Third,
the certified bias tolerance $\bar d_{\max}$ of the invariance certificate
is a factor of 5 to 6 below the physical within-box equilibrium bias at the
case-study radii, because the constant bias is covered as an adversarial
time-varying disturbance uncorrelated with the parameter blocks; closed
loops never actually violate invariance in 100 Monte Carlo runs, so this is
measured conservatism, and certified-RPI claims currently require
hypothesis boxes about 5x narrower ($s^* \approx 0.17$ to $0.24$).
Parameter-dependent terminal centers $x^e(\theta)$ are the natural fix and
are left as future work. Fourth, on moderate-perturbation Monte Carlo runs
the closed-loop cost is indistinguishable from plain terminal-equality
NMPC; the differences are in violation and infeasibility counts and in
which guarantees remain valid. Fifth, the quantitative ISS offsets are
weak: the certified disturbance gains $g_d$ are large ($10^4$ to $10^6$ in
scaled units), an artifact of pushing the decrease certificate toward the
feasibility edge to maximize set size. Sixth, several theory-to-code gaps
remain and are flagged in the design document: the horizon-phase
inherent-robustness constants of Theorem 1(ii) are cited, not re-derived;
the switched-ISS dwell-time constants of Theorem 2 are qualitative; three
bound computations are dense-grid-verified with stated safety factors
rather than fully analytic; and drifting parameters are handled by the
re-identification fallback, which lies outside the constant-parameter
mainline theory. Finally, the optional two-mass-spring-damper secondary
example was not implemented in this phase.
