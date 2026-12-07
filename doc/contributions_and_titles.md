# Contributions paragraph and candidate titles

## Contributions paragraph (for the introduction)

The contributions of this paper are fourfold. First, we present the first
systematic design of NMPC terminal ingredients by mixed mu-synthesis: the
linearization of the plant at each operating point is embedded in a linear
fractional family whose block-diagonal uncertainty contains real
repeated-scalar blocks for the physical parameters and one norm-bounded
time-varying block, shaped by an explicit weight $W_{\mathrm{nl},i}$, that
covers the exact linearization remainder on a candidate region
$\mathcal{E}_i$ (Lemma 1); the MPC stage cost is encoded as the robust
performance channel, so a single weighted mixed robust-performance test
$\mu < 1$ simultaneously certifies robust stability, the terminal decrease
condition, and, through a companion multiplier certificate, robust positive
invariance with an explicit disturbance tolerance $\bar d_{\max}$ (Lemmas 2a
to 2c, Corollary 1). Second, we give a constant-multiplier certificate that
recycles the constant $(D,G)$ scalings of the discrete-time mixed-mu upper
bound into one LMI returning the terminal cost matrix $P_i$, together with a
self-consistency iteration on $(\alpha_i, \mathcal{E}_i, W_{\mathrm{nl},i})$
in the spirit of Chen and Allgower but with a structured certificate; the
iteration is implemented as a monotone region bisection with a verified
final pass at fixed $P_i$ \cite{chen1998quasi, young1996mixed}. Third, we
equip the resulting bank of terminal pairs, indexed by operating point and
model hypothesis, with an online unfalsification supervisor in the sense of
Safonov: a moving-window linear-program invalidation test that is provably
sound (the hypothesis containing the true plant is never falsified under
correct noise priors, Proposition 1), feasibility-gated switching that
preserves recursive feasibility, hysteresis and dwell-time rules under which
the switched loop is ISS (Theorems 1 and 2), and a declared safe fallback
with re-identification for the all-falsified event
\cite{safonov1997unfalsified, smith1992model}. Fourth, we provide a complete,
reproducible MATLAB toolchain and a CSTR case study with an open-loop
unstable operating point, demonstrating that the structured certificate
yields a certified terminal set where the classical lumped-ball construction
certifies only the empty set, a measurably larger N-step feasible region
than the unstructured-ball and terminal-equality alternatives, and detection
and accommodation of a heat-transfer fouling event within one invalidation
window, without loss of feasibility.

## Candidate titles

1. Mu-Synthesis Terminal Ingredients for Nonlinear MPC with Unfalsified
   Terminal-Pair Selection
2. Structured Robust Terminal Sets for NMPC: Mixed-Mu Certificates and
   Data-Driven Pair Selection by Model Invalidation
3. From Lipschitz Balls to Mixed Mu: Certified Terminal Ingredients and
   Unfalsified Switching for Nonlinear Model Predictive Control
