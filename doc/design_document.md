# Mu-Synthesis Terminal Ingredients for Nonlinear MPC with Unfalsified Terminal-Pair Selection

## Phase 1 design document: problem statement, theory, algorithms

This document states the problem, the assumptions, all lemmas and theorems with proofs, and the pseudocode of the offline pipeline and the online supervisor, exactly as implemented in the accompanying MATLAB codebase. Every place where the implementation is weaker than the idealized statement is flagged explicitly with the tag **[GAP]**.

Notation. $\|v\|$ is the Euclidean norm, $\|v\|_P^2 = v^\top P v$. For a box $\Theta = \{\theta_c + \mathrm{diag}(\theta_r)\,\nu : \nu \in [-1,1]^{p}\}$ we write $\theta \in \Theta$. Time indices are discrete, $x^+$ denotes the successor state. No em dashes are used in this document.

---

## 1. Problem statement

### 1.1 Plant

The physical plant is the exothermic CSTR benchmark with states $x = (c_A, T)$ (concentration, reactor temperature), input $u = T_c$ (coolant temperature), and continuous-time dynamics

$$
\dot c_A = \tfrac{q}{V}(c_{Af} - c_A) - k_0 e^{-\gamma/T} c_A, \qquad
\dot T = \tfrac{q}{V}(T_f - T) + \nu_H\, k_0 e^{-\gamma/T} c_A + c_U (T_c - T),
$$

with $\gamma = E/R$, $\nu_H = (-\Delta H)/(\rho c_p)$, $c_U = UA/(V\rho c_p)$, parameter values of the standard benchmark instance (`model/cstr_params.m`) \cite{henson1997nonlinear, chen1998quasi}. The uncertain physical parameters are

$$
\theta = (E/R,\; UA,\; c_{Af}) \in \Theta_i,
$$

a compact box per model hypothesis $i$ (Assumption A2 below). The plant is regulated in discrete time with sampling period $T_s$.

**Definition 1 (discrete-time plant).** The discrete-time plant is
$$
x^+ = \phi(x, u, \theta) + w,
$$
where $\phi$ is one explicit RK4 step of the vector field $f$ over $T_s$ (`model/cstr_rk4.m`) and $w$ is process noise with componentwise bound $|w_j| \le \bar w_j$.

The RK4 map *defines* the plant for the entire study: design, certificates, supervisor, and simulation all use the same $\phi$. There is therefore no sampled-data gap inside the paper; the relation between $\phi$ and the continuous-time flow is a modeling step outside the scope of the guarantees and is stated as such (Assumption A6). This resolves the discrete-versus-continuous pitfall by construction.

All analysis is performed in scaled deviation coordinates around an operating point $(x_i^e, u_i^e)$:
$$
\tilde x = S_x^{-1}(x - x_i^e), \qquad \tilde u = S_u^{-1}(u - u_i^e),
$$
with $S_x = \mathrm{diag}(0.2\ \mathrm{mol/L},\ 20\ \mathrm{K})$, $S_u = 20\ \mathrm{K}$. The stage cost is defined in these coordinates,
$$
\ell(\tilde x, \tilde u) = \|\tilde x\|_Q^2 + \|\tilde u\|_R^2, \qquad Q = I_2, \quad R = 0.02 .
$$

### 1.2 Control problem

Regulate the plant to commanded operating points under (i) real parametric uncertainty $\theta \in \Theta$, (ii) the exact nonlinearity of $\phi$, and (iii) bounded noise, with hard constraints $x \in \mathcal X = [0,1] \times [300, 400]$, $u \in \mathcal U = [270, 370]$, using NMPC with horizon $N$ and terminal ingredients $(K_i, P_i, \alpha_i)$ selected online from a bank by an unfalsification supervisor.

### 1.3 Operating points and hypotheses

A model hypothesis is $\mathcal M_i = (x_i^e, u_i^e, \Theta_i, \bar w)$. The bank used in the case study (designed by `synthesis/design_bank.m`):

| $i$ | name | $T^e$ | character | $\Theta_i$ center |
|---|---|---|---|---|
| 1 | OP330-nom | 330 K | stable, low conversion | nominal |
| 2 | OP350-nom | 350 K | open-loop unstable (saddle) | nominal |
| 3 | OP390-nom | 390 K | stable, high conversion | nominal |
| 4 | OP350-foul | 350 K | unstable, fouled heat transfer | $UA = 0.88\,UA_0$ |

Per-hypothesis radii: $E/R$ within $\pm 0.1\%$, $UA$ within $\pm 5\%$, $c_{Af}$ within $\pm 1\%$. Hypotheses 2 and 4 have disjoint $UA$ ranges, so they are mutually falsifiable from data. The multiplicity of steady states of the CSTR (three equilibria at $T_c = 300$ K, verified in `tests/test_model.m`) makes the bank genuinely necessary rather than decorative.

---

## 2. Assumptions

**A1 (smoothness).** $f$ is $C^\infty$ in $(x,u)$ on $\mathcal X \times \mathcal U$ and affine in $(UA, c_{Af})$, smooth in $E/R$. Hence $\phi$ is $C^\infty$.

**A2 (compact parameter set).** $\theta$ is constant (per task epoch) and lies in the box $\Theta_i$ of at least one hypothesis $i$ in the bank.

**A3 (noise bound).** $|w_j(k)| \le \bar w_j$ for all $k$, with $\bar w$ known. The scaled aggregate bound is $\bar w_s = \|S_x^{-1} \bar w\|$.

**A4 (initial feasibility).** The NMPC problem with the initial active pair is feasible at the initial state.

**A5 (bias tolerance).** For each pair $i$ used with a true $\theta \in \Theta_i$, the total scaled disturbance level satisfies $\bar d_i := \bar d_{e,i} + \bar w_s \le \bar d_{\max,i}(\alpha_i)$, where $\bar d_{e,i}$ is the certified equilibrium-bias bound (Section 3.3) and $\bar d_{\max,i}$ the certified bias tolerance of the invariance certificate (Lemma 2b). **[GAP]** At the case-study radii this inequality fails by a factor of about 6 at the unstable OP (certified $\bar d_{\max} = 0.0008$ versus physical bias bound $0.0046$ in scaled units); the certified claims then hold for hypothesis boxes shrunk by that factor, while the experiments show empirically that invariance violations do not occur at the full radii (E2: 0 violations in all runs that enter $\mathcal X_f$). This conservatism is analyzed in Section 7.

**A6 (sampling).** The plant is Definition 1. Properties of the underlying continuous-time system are inherited only insofar as the RK4 map represents it; no claim in this paper depends on that relation.

**A7 (feasibility hypothesis, switched case).** At every step at least one unfalsified hypothesis in the commanded group has a feasible MPC problem at the current state, or the state lies in the certified terminal region of the fallback pair. (Mirrors the standard unfalsified-control assumption \cite{safonov1997unfalsified}; when it fails the algorithm enters the declared fallback of Section 6.3.)

---

## 3. Offline construction

### 3.1 Uncertain linear fractional model

For hypothesis $i$, let $A_d(\theta) = \partial_x \phi(x_i^e, u_i^e, \theta)$, $B_d(\theta) = \partial_u \phi(x_i^e, u_i^e, \theta)$ (exact, by chain rule through the RK4 stages, `model/cstr_rk4_jac.m`), scaled as $A_s = S_x^{-1} A_d S_x$, $B_s = S_x^{-1} B_d S_u$. An affine fit over the normalized box $\nu \in [-1,1]^3$,
$$
A_s(\nu) \approx A_0 + \textstyle\sum_j \nu_j A_j, \qquad B_s(\nu) \approx B_0 + \textstyle\sum_j \nu_j B_j,
$$
is computed by least squares on $\{-1,0,1\}^3$ with the residual bounded on a dense validation grid and inflated by 1.25; truncated singular values of the rank factorizations $[A_j\ B_j] = L_j R_j$ are added to the same residual budget (`model/affine_fit_AB.m`). Each $\nu_j$ enters as a real repeated-scalar block of size $r_j = \operatorname{rank}[A_j\ B_j]$; at the case-study OPs $(r_1, r_2, r_3) = (1, 2, 1)$.

### 3.2 Remainder bound and the shaped LTV block

Let $z = (\tilde x, \tilde u)$ and let $r(z, \theta) = S_x^{-1}\big(\phi(x,u,\theta) - \phi(x_i^e,u_i^e,\theta)\big) - A_s(\theta)\tilde x - B_s(\theta)\tilde u$ be the exact linearization remainder in scaled coordinates. On a candidate region $\mathcal E_i = \{\tilde x : \tilde x^\top P_{E} \tilde x \le \rho_E\}$ with terminal inputs $\tilde u = K\tilde x$, the implementation computes an analytic curvature bound by interval arithmetic on the Arrhenius derivatives (exact monotone envelopes for $k$, $k'$, a fine-grid bound for $k''$) composed through the four RK4 stages with verified stage containment (`model/cstr_interval_bounds.m`, `model/rk4_remainder_gain.m`):
$$
\|r(z, \theta)\| \le \tfrac12 M_\phi(\mathcal E_i)\, \|z\|_{c_K}^2, \qquad \|z\|_{c_K} := \big\|(\tilde x,\ \tilde u / c_K)\big\|,
$$
valid for all $\theta \in \Theta_i$ and all $z$ in the region, where $c_K = \max(1, \|K\|)$ rescales the input direction. The rescaling is essential and exact in spirit: $f$ is affine in $u$, so the input curvature of $\phi$ is $O(T_s^2)$, and an isotropic ball would overcharge the input range of the terminal controller by a factor of about $\|K\|$.

The total nonlinear/residual cover is
$$
\gamma_i = \tfrac12 M_\phi(\mathcal E_i)\, \rho_{\max}(\mathcal E_i, K) + \eta_{\mathrm{fit}}(c_K),
\qquad
W_{\mathrm{nl},i} = \gamma_i\, \mathrm{diag}(I_{n_x},\, 1/c_K),
$$
with $\rho_{\max}$ the maximum of $\|z\|_{c_K}$ over the region. The LTV uncertainty channel is $q_{\mathrm{nl}} = W_{\mathrm{nl},i} z$, $p_{\mathrm{nl}} = \Delta_{\mathrm{nl}}(k)\, q_{\mathrm{nl}}$, $\|\Delta_{\mathrm{nl}}(k)\| \le 1$.

### 3.3 Bias and noise channel

For $\theta \ne \theta_{c,i}$, the operating point is not an equilibrium of $\phi(\cdot,\cdot,\theta)$; the resulting constant offset $d_e(\theta) = S_x^{-1}(\phi(x_i^e, u_i^e, \theta) - x_i^e)$ is bounded over $\Theta_i$ on a dense grid with safety factor 1.1 (`model/bias_bound.m`), giving $\bar d_{e,i}$. Bias and process noise enter the exogenous channel $d$ with $\|d(k)\| \le \bar d_i = \bar d_{e,i} + \bar w_s$.

The complete LFT family (assembled in `synthesis/build_lft.m`) is
$$
\tilde x^+ = A_0 \tilde x + B_0 \tilde u + B_p\, p + d, \qquad
q = C_q \tilde x + D_{qu} \tilde u, \qquad p = \Delta\, q,
$$
$$
\Delta \in \boldsymbol\Delta_i := \big\{\mathrm{diag}(\nu_1 I_{r_1}, \nu_2 I_{r_2}, \nu_3 I_{r_3}, \Delta_{\mathrm{nl}}) : \nu_j(k) \in [-1,1],\ \|\Delta_{\mathrm{nl}}(k)\| \le 1 \big\},
$$
with performance output $z = (Q^{1/2}\tilde x,\ R^{1/2}\tilde u)$. All blocks are allowed to be **arbitrarily time-varying**; this strengthens the coverage (it includes the constant true $\theta$, drifting parameters as in experiment E3, and the time-varying remainder selection of Lemma 1) at the price of the conservatism discussed in Section 7.

---

## 4. Lemma 1: validity of the LFT embedding

**Lemma 1.** Let $\mathcal E_i$, $K$, $\gamma_i$, $\bar d_i$ be as in Section 3, and let the verified bounds hold (analytic curvature bound, fit-residual bound, bias bound). Then every trajectory of the true plant
$$
x^+ = \phi(x, u, \theta) + w, \qquad \theta \in \Theta_i, \quad |w_j| \le \bar w_j,
$$
with $\tilde x(k) \in \mathcal E_i$ and $\tilde u(k) = K \tilde x(k)$ for all $k$, is a trajectory of the LFT family of Section 3.3 for some admissible $\Delta(\cdot) \in \boldsymbol\Delta_i$ and some $d(\cdot)$ with $\|d(k)\| \le \bar d_i$.

*Proof.* Fix $k$ and write $z = (\tilde x, \tilde u)$. Decompose
$$
S_x^{-1}(\phi(x,u,\theta) - x_i^e)
= \underbrace{\Big[A_0 + \sum_j \nu_j A_j\Big]\tilde x + \Big[B_0 + \sum_j \nu_j B_j\Big]\tilde u}_{\text{affine fit at } \nu(\theta)}
+ \underbrace{e_{\mathrm{fit}}(\theta)\, z}_{\text{fit residual}}
+ \underbrace{r(z,\theta)}_{\text{remainder}}
+ \underbrace{d_e(\theta)}_{\text{bias}} .
$$
(i) *Real blocks.* $\theta \in \Theta_i$ gives $\nu(\theta) \in [-1,1]^3$; by the rank factorizations $[A_j\ B_j] = L_j R_j$, the term $\nu_j (A_j \tilde x + B_j \tilde u)$ equals $L_j\, p_j$ with $p_j = \nu_j q_j$, $q_j = R_j z$, a repeated-scalar block of size $r_j$.
(ii) *LTV block.* By the curvature and residual bounds, $\|r(z,\theta) + e_{\mathrm{fit}}(\theta) z\| \le \gamma_i \|z\|_{c_K} = \|W_{\mathrm{nl},i}\, z\|$ on the region. For any vectors $a, b$ with $\|a\| \le \|b\|$, $b \neq 0$, the matrix $\Delta = a b^\top / \|b\|^2$ satisfies $a = \Delta b$ and $\|\Delta\| = \|a\|/\|b\| \le 1$ (take $\Delta = 0$ if $b = 0$, which forces $a=0$). Applying this with $a$ the combined residual and $b = W_{\mathrm{nl},i} z$ produces an admissible $\Delta_{\mathrm{nl}}(k)$ realizing the residual exactly.
(iii) *Exogenous channel.* $d(k) = d_e(\theta) + S_x^{-1} w(k)$ satisfies $\|d(k)\| \le \bar d_{e,i} + \bar w_s = \bar d_i$.
Each term of the true update is thus reproduced by an admissible selection of the LFT family at time $k$; since the selections are allowed to be time-varying, the entire trajectory is reproduced. $\blacksquare$

**Remark 1 (where the rigor lives).** The curvature bound is fully analytic (interval bounds composed through the RK4 stages with verified stage containment). Three quantities are grid-verified with stated safety factors rather than fully analytic: the affine-fit residual (dense grid, factor 1.25), the bias bound (dense grid, factor 1.1), and the $k''$ envelope (1-D fine grid, factor 1.005). These are low-order smooth functions on boxes; the factors are far above the observed grid-refinement error, and all three are validated by independent Monte Carlo in `tests/test_model.m`. **[GAP]** A purist replacement by interval arithmetic is mechanical but not implemented.

---

## 5. Lemma 2: constant-multiplier certificate

Define the multiplier class for the structure $\boldsymbol\Delta_i$:
$$
\boldsymbol D = \{\mathrm{diag}(D_1, D_2, D_3, d_{\mathrm{nl}} I) : D_j = D_j^\top \succ 0 \in \mathbb R^{r_j \times r_j},\ d_{\mathrm{nl}} > 0\}, \quad
\boldsymbol G = \{\mathrm{diag}(G_1, G_2, G_3, 0) : G_j = -G_j^\top\}.
$$

For every $(D, G) \in \boldsymbol D \times \boldsymbol G$ and every admissible pair $(q, p = \Delta q)$ with $\Delta \in \boldsymbol\Delta_i$:
$$
\begin{bmatrix} q \\ p \end{bmatrix}^\top
\begin{bmatrix} D & G \\ G^\top & -D \end{bmatrix}
\begin{bmatrix} q \\ p \end{bmatrix} \ge 0,
\tag{IQC}
$$
because for a real repeated block $p_j = \nu_j q_j$: $q_j^\top D_j q_j - p_j^\top D_j p_j = (1-\nu_j^2) q_j^\top D_j q_j \ge 0$ and $2 q_j^\top G_j p_j = 2\nu_j\, q_j^\top G_j q_j = 0$ by skew-symmetry; for the full LTV block, $d_{\mathrm{nl}}(\|q_{\mathrm{nl}}\|^2 - \|p_{\mathrm{nl}}\|^2) \ge 0$. Note that $q_{\mathrm{nl}}$ and $p_{\mathrm{nl}}$ may have different dimensions; the scalar scaling handles this.

**Lemma 2a (decrease certificate).** Let $K$ be fixed and let $A_{cl} = A_0 + B_0 K$, $C_{q,cl} = C_q + D_{qu}K$, $C_{z,cl} = [Q^{1/2};\ R^{1/2}K]$. Suppose there exist $P \succ 0$, $g_d > 0$, $(D,G) \in \boldsymbol D \times \boldsymbol G$, and a margin $m \in (0,1)$ such that, with $T_m = [A_{cl}\ B_p\ I]$ and $W_m = \big[\begin{smallmatrix} C_{q,cl} & 0 & 0 \\ 0 & I & 0\end{smallmatrix}\big]$,
$$
T_m^\top P\, T_m + \mathrm{blkdiag}\big({-(1-m)P} + C_{z,cl}^\top C_{z,cl},\ 0,\ -g_d I\big) + W_m^\top \begin{bmatrix} D & G \\ G^\top & -D\end{bmatrix} W_m \preceq -\varepsilon I .
\tag{LMI-1}
$$
Then, for every admissible $\Delta(\cdot) \in \boldsymbol\Delta_i$ and every $d$, the closed loop $\tilde x^+ = A_{cl}\tilde x + B_p \Delta C_{q,cl} \tilde x + d$ satisfies
$$
V(\tilde x^+) - V(\tilde x) \le -m V(\tilde x) - \ell(\tilde x, K\tilde x) + g_d \|d\|^2, \qquad V(\tilde x) = \tilde x^\top P \tilde x .
\tag{DEC}
$$

*Proof.* Multiply (LMI-1) from both sides by $\zeta = (\tilde x, p, d)$ with $p = \Delta q$, $q = C_{q,cl}\tilde x$. The first term gives $V(\tilde x^+)$; the second gives $-(1-m)V + \|z\|^2 - g_d\|d\|^2$ with $\|z\|^2 = \ell(\tilde x, K\tilde x)$; the third is the left side of (IQC) and is nonnegative for admissible $(q,p)$. Hence $V(\tilde x^+) - (1-m)V + \ell - g_d\|d\|^2 \le -\varepsilon\|\zeta\|^2 + (\text{IQC} \ge 0 \text{ dropped}) \le 0$. $\blacksquare$

The variable $g_d$ is necessary: the $(d,d)$ block of (LMI-1) reads $P - g_d I \preceq 0$, while the decrease forces $P \succeq$ a Lyapunov solution of magnitude $\gg I$; a fixed unit supply rate is structurally infeasible. $g_d$ is the squared ISS gain of the disturbance channel and is minimized in the implementation.

**Remark 2 (this is the mixed-mu test of contribution C1).** Feasibility of (LMI-1) is exactly the discrete-time constant-scaling upper bound test for mixed robust performance of the interconnection with performance channel $W_d^{-1} d \to z$, $W_d = \sqrt{g_d} I$: by the discrete KYP argument, (LMI-1) is equivalent to the scaled bounded-real condition that for all $|\lambda| = 1$ the scaled transfer matrix has norm less than one, which is the standard constant-$(D,G)$ upper bound $\mu_{\boldsymbol\Delta\cup\Delta_{\mathrm{perf}}} < 1$ \cite{packard1993complex, young1996mixed}. The implementation cross-checks per-frequency mixed-mu bounds with `mussv` on the same weighted channel (`synthesis/mu_crosscheck.m`); at all four designed pairs the per-frequency peak upper bound is in $[0.80, 0.94] < 1$, consistent with feasibility of the constant-multiplier LMI (a necessary condition, since constant multipliers are a subset of frequency-varying ones).

**Lemma 2b (invariance certificate and bias tolerance).** Suppose additionally there exist $(D', G')$ in the same class, $\tau_1 \in (0,1)$ and $\tau_2 > 0$ with
$$
T_m^\top P\, T_m + \mathrm{blkdiag}\big({-\tau_1 P},\ 0,\ -\tau_2 I\big) + W_m^\top \begin{bmatrix} D' & G' \\ G'^\top & -D'\end{bmatrix} W_m \preceq 0 .
\tag{LMI-2}
$$
Then $V(\tilde x^+) \le \tau_1 V(\tilde x) + \tau_2 \|d\|^2$ for all admissible $\Delta$, and consequently $\mathcal X_f = \{V \le \alpha\}$ is robustly positively invariant for every disturbance level
$$
\bar d \le \bar d_{\max}(\alpha) := \sqrt{(1-\tau_1)\,\alpha/\tau_2}.
$$

*Proof.* The quadratic-form argument is identical to Lemma 2a. For invariance: $V \le \alpha$ and $\|d\| \le \bar d$ give $V^+ \le \tau_1\alpha + \tau_2 \bar d^2 \le \alpha$ iff $\tau_2 \bar d^2 \le (1-\tau_1)\alpha$. $\blacksquare$

The implementation line-searches $\tau_1$ on a grid and minimizes $\tau_2$ by an LMI for each value (`synthesis/invariance_lmi.m`); feasibility at $\tau_1 = 1 - m$ with $\tau_2 = g_d$ is implied by Lemma 2a, so $\bar d_{\max} > 0$ whenever the decrease certificate holds. The decoupling matters: the stage-cost contraction rate $\kappa = \lambda_{\min}(P^{-1/2}(Q + K^\top R K)P^{-1/2})$ is orders of magnitude weaker than the true closed-loop contraction, and using it for invariance gives hopeless bias floors; (LMI-2) certifies the true rate directly.

**Lemma 2c (admissibility).** With $h^\top \tilde x \le 1$ the scaled halfspace form of each state constraint and the input constraints expressed through $K$, the level $\alpha$ is admissible iff $\alpha \le 1/(h^\top P^{-1} h)$ for every constraint row and $\alpha \le u_{\mathrm{hw}}^2/(K P^{-1} K^\top)$ for the input headrooms $u_{\mathrm{hw}}$, and $\mathcal X_f \subseteq \mathcal E_i$ iff $\alpha\, \lambda_{\max}(P^{-1/2} P_E P^{-1/2}) \le \rho_E$. All caps are closed-form (`synthesis/alpha_max.m`); the containment $\mathcal X_{f,i} \subseteq \mathcal E_i$ is enforced as a cap, never assumed.

**Corollary 1 (terminal cost dominates the worst-case infinite-horizon cost).** Under (DEC) with $d \equiv 0$, for every admissible $\Delta(\cdot)$ and every $\tilde x_0 \in \mathcal X_f$, the terminal controller yields
$$
\sum_{k=0}^{\infty} \ell(\tilde x_k, K \tilde x_k) \le V(\tilde x_0).
$$
With disturbances, $\sum_{k=0}^{K-1} \ell \le V(\tilde x_0) + g_d \sum_{k=0}^{K-1} \|d_k\|^2$ for every $K$.

*Proof.* Sum (DEC) over $k$, drop $-mV \le 0$, use $V \ge 0$, let $K \to \infty$. $\blacksquare$

This proves, rather than asserts, the implication demanded in the prompt: the performance channel encodes precisely the property that $\beta V_f$ with $\beta = 1$ upper-bounds the worst-case cost-to-go under $K_i$ on $\mathcal X_{f,i}$. No scaling $\beta > 1$ is needed; the implementation uses $\beta = 1$.

---

## 6. Online algorithm and closed-loop guarantees

### 6.1 NMPC with a fixed pair

The NMPC at state $x$ with pair $i$ solves
$$
V_N^i(x) = \min_{\mathbf u} \sum_{k=0}^{N-1} \ell(\tilde x_{k}, \tilde u_k) + V_{f,i}(\tilde x_N)
\quad \text{s.t.} \quad x_{k+1} = \phi(x_k, u_k, \theta_{c,i}),\ x_0 = x,\ x_k \in \mathcal X,\ u_k \in \mathcal U,\ V_{f,i}(\tilde x_N) \le \alpha_i .
$$

**Theorem 1 (fixed pair: recursive feasibility and ISS).** Let pair $i$ satisfy Lemmas 1, 2a, 2b, 2c with margin $m$, and let A1 to A6 hold with the true $\theta \in \Theta_i$. Then:

(i) *Terminal-phase invariance and feasibility.* If $\tilde x(k_0) \in \mathcal X_{f,i}$, then under the terminal controller $u = u_i^e + S_u K_i \tilde x$ the true closed loop satisfies $\tilde x(k) \in \mathcal X_{f,i}$ and all constraints for all $k \ge k_0$, and the NMPC problem is feasible at every such state (the all-terminal-controller candidate is feasible). This part is unconditional given A5 and uses no approximation: the certificate covers the true nonlinear plant by Lemma 1.

(ii) *Recursive feasibility with exact prediction model.* If $\theta = \theta_{c,i}$ and the only mismatch is noise with $\bar w_s \le \bar d_{\max,i}(\alpha_i)$, then feasibility at $x(k)$ implies feasibility at $x(k+1)$ for all noise realizations, provided the standard tube condition holds along the horizon: the shifted candidate $(u_{1|k}, \dots, u_{N-1|k}, u_i^e + S_u K_i \tilde x_{N|k})$ is feasible for the prediction model started at the predicted state, and the terminal step is covered by Lemma 2b. **[GAP]** For the true state $x(k+1) = $ prediction $+\ w$, exact constraint feasibility of the shifted candidate requires either tightened constraints along the horizon or the inherent-robustness argument of \cite{grimm2004examples, limon2009input, yu2014inherent}: for sufficiently small $\bar d_i$ the feasible set of the NMPC is robustly invariant and the value function is an ISS Lyapunov function. We adopt that argument and do not re-derive its constants; the terminal-phase part, which is where the structured uncertainty enters, is covered exactly by our certificates.

(iii) *ISS.* Under (i), (ii) and compactness of the feasible set, there exist $\mathcal K_\infty$ functions and a constant $c > 0$ such that the closed loop satisfies
$$
V_N^i(x(k+1)) - V_N^i(x(k)) \le -\ell(\tilde x(k), \tilde u(k)) + \sigma(\bar d_i),
$$
with $\sigma$ a $\mathcal K$ function built from $g_d$ and the uniform continuity modulus of $V_N^i$ on the feasible set; hence the loop is ISS with respect to $(w, d_e)$ and converges to a neighborhood of $x_i^e$ of size $\mathcal O(\sigma(\bar d_i)/ \kappa_i)$.

*Proof.* (i) Lemma 1 embeds every true trajectory in the LFT family on $\mathcal E_i \supseteq \mathcal X_{f,i}$; Lemma 2b with A5 gives $V^+ \le \alpha_i$; Lemma 2c gives constraint satisfaction inside $\mathcal X_{f,i}$; induction. Feasibility: the constant-terminal-controller input sequence keeps the predicted trajectory (with model $\theta_{c,i}$, a member of the family) inside $\mathcal X_{f,i}$ by the same argument, and the terminal constraint is met. (ii) Standard shifted-candidate argument plus Lemma 2b for the terminal step; the noise transfer to the candidate is the cited inherent-robustness step. (iii) The standard ISS-MPC chain: by optimality and the candidate of (ii), $V_N^i(x^+) \le V_N^i(x) - \ell + [V_{f}\text{-decrease slack covered by (DEC)}] + [\text{mismatch terms}]$; (DEC) makes the terminal slack nonpositive up to $g_d\bar d_i^2$; the mismatch terms are bounded by the continuity modulus on the compact feasible set. Combining with the lower bound $V_N^i \ge \ell \ge \kappa_i V$-type inequalities gives the ISS estimate \cite{jiang2001input, limon2009input}. $\blacksquare$

### 6.2 Invalidation test

Hypothesis $i$ is tested on a moving window $\{(x_t, u_t, x_{t+1})\}_{t=1}^{L}$ by the LP feasibility problem in $\nu \in [-1,1]^3$:
$$
\big| x_{t+1} - \phi(x_t,u_t,\theta_{c,i}) - \Phi_t\, \nu \big| \le \bar w + e_{\max,t} \quad \text{componentwise, } t = 1,\dots,L,
\tag{LP-i}
$$
where $\Phi_t$ collects symmetric secants of $\phi$ in each parameter through the box, and $e_{\max,t}$ bounds the linearization-in-$\theta$ error (corner residuals, factor 1.5). Hypothesis $i$ is falsified iff (LP-i) is infeasible (`supervisor/invalidation_lp.m`).

**Proposition 1 (soundness).** Suppose the true parameter $\theta^\star \in \Theta_i$ is constant on the window, the noise satisfies A3, and $e_{\max,t}$ upper-bounds $|\phi(x_t,u_t,\theta) - \phi(x_t,u_t,\theta_{c,i}) - \Phi_t \nu(\theta)|$ for all $\theta \in \Theta_i$. Then $\nu(\theta^\star)$ is feasible for (LP-i); hypothesis $i$ is never falsified.

*Proof.* For each $t$: $x_{t+1} - \phi(x_t,u_t,\theta_{c,i}) - \Phi_t \nu(\theta^\star) = w_t + [\phi(x_t,u_t,\theta^\star) - \phi(x_t,u_t,\theta_{c,i}) - \Phi_t\nu(\theta^\star)]$, and the two terms are componentwise bounded by $\bar w$ and $e_{\max,t}$ respectively. $\blacksquare$

**Remark 3 (incompleteness, by design).** The test is a sound relaxation, not complete: data consistent with the inflated band may still be inconsistent with every $\theta$ in the box (exact real-block invalidation is NP-hard in general \cite{smith1992model, poolla1994time}). Soundness is the direction needed for the closed-loop guarantees. **[GAP]** $e_{\max,t}$ is corner-based with a 1.5 factor rather than a proven global bound on the box; for $\phi$ near-affine in $\theta$ (verified: the affine fit residual is $10^{-4}$-scale) the margin is large.

### 6.3 Supervisor

Algorithm 2 below. Selection among unfalsified, commanded-group hypotheses is feasibility-gated with cost hysteresis $\epsilon$ and dwell time $\tau_D$; if all hypotheses of the commanded group are falsified, the supervisor (a) declares the event, (b) engages the most conservative pair of the group (smallest $\alpha_i$) as safe fallback, and (c) clears the group flags and restarts falsification on fresh data (re-identification). The all-falsified event proves that the constant-$\theta$ assumption A2 was violated on the window (Proposition 1, contrapositive), so a reset of the monotone logic is the principled response; during drift transients re-identification repeats until windows are regime-consistent (observed in E3: 8 re-identification events spanning exactly the window straddle).

**Theorem 2 (switched scheme).**
(i) *Recursive feasibility.* Under A7, feasibility-gated switching preserves recursive feasibility: a voluntary switch occurs only to a candidate whose MPC problem is verified feasible at the current state; keeping the incumbent preserves feasibility by Theorem 1(ii); mandatory switches (incumbent falsified or infeasible) move to a verified-feasible candidate, or to the declared fallback whose terminal-controller action is always defined.
(ii) *ISS under hysteresis and dwell time.* Suppose each pair satisfies Theorem 1, switching respects dwell time $\tau_D$ and hysteresis $\epsilon$, and the number of falsification-triggered switches is finite (monotone falsification within an epoch: at most $M - 1$, re-identification events excepted). Then the switched closed loop is ISS: there exists $\tau_D^\star$, determined by the equivalence constants $c_1 \|x\|^2 \le V_N^i(x) \le c_2\|x\|^2$ on the common feasible domain, such that for $\tau_D \ge \tau_D^\star$ the multiple-Lyapunov-function argument for switched ISS systems applies \cite{vu2007input, hespanha1999stability}.

*Proof.* (i) is by construction of the algorithm, with Theorem 1 supplying the non-switching steps; the chain never has an undefined control action (fallback case included). (ii) Within a dwell interval each $V_N^{\sigma}$ decreases per Theorem 1(iii) up to $\sigma(\bar d)$; at switches the value jumps by at most the ratio $\mu_V = c_2/c_1$; voluntary switches additionally decrease the value by $\epsilon$, so they cannot occur infinitely often in a bounded sublevel set without the ISS bound being attained; mandatory switches are finitely many per epoch. The standard average-dwell-time computation $\tau_D^\star = \ln \mu_V / \ln(1/\rho)$ with $\rho$ the per-step contraction of the ISS estimate completes the argument. **[GAP]** The constants $c_1, c_2$ are not computed by the toolchain; the statement is therefore of the standard qualitative switched-ISS form, with all problem-specific quantitative content carried by the per-pair certificates. $\blacksquare$

---

## 7. Conservatism: sources and measured magnitudes

1. **Upper bound only.** All certificates are mu upper bounds (constant multipliers); the gap to the per-frequency bound was measured: per-frequency peak mixed-mu upper bounds 0.80 to 0.94 at the four pairs while the constant-multiplier test sits at its feasibility boundary, that is, the constant-multiplier gap consumes the remaining margin.
2. **Time-varying treatment of constant parameters.** Real blocks are certified against arbitrary time variation (quadratic stability). This is what makes drifting-parameter experiments legitimately covered, but for constant $\theta$ dynamic multipliers would be strictly less conservative; with $r_j = 1$ blocks the $G$ scales vanish entirely, so realness is exploited only on the $UA$ block ($r_2 = 2$).
3. **Bias as adversarial disturbance.** The equilibrium offset $d_e(\theta)$ is constant and correlated with the $\delta$ blocks, but is covered as an arbitrary $\|d\| \le \bar d$ signal. Measured price: $\bar d_{\max} = 0.0008$ certified versus $0.0046$ physical at OP350 with the nominal radii (factor about 6), while empirically no invariance violation occurs (E2). A parameter-dependent terminal center $x^e(\theta)$ would remove most of this gap and is the natural extension.
4. **Ellipsoidal sets, quadratic $V_f$.** Standard shape conservatism.
5. **Isotropic curvature aggregation.** The Hessian bound aggregates over the state block isotropically; only the input direction is reshaped ($c_K$). The measured headroom (Monte Carlo worst ratio 0.38 of the bound in `tests/test_model.m`) is a factor of about 2.6.
6. **Static state feedback.** The terminal gain is static by design (mainline). The dynamic output-feedback extension would augment the terminal set with controller states; it is documented as an extension, not implemented.

---

## 8. Algorithms

### Algorithm 1: offline design of pair $i$ (`synthesis/design_pair.m`)

```
Input: hypothesis (x_e, u_e, Theta_i), constraints, Q, R, margin m
 1. Exact RK4 Jacobians at (x_e,u_e); affine fit over Theta_i -> {A_j,B_j,L_j,R_j},
    residual eta_fit; bias bound dbar_e.
 2. K_lqr <- dlqr(A_0,B_0,Q,R); gd_est <- 2 lambda_max(P_lqr).
 3. Mu synthesis (seed region, d-channel weighted by 1/sqrt(gd_est)):
    K_mu <- musyn(LFT with tunable static gain, MixedMU on).
 4. For each candidate K in {K_mu blended toward K_lqr}:
     a. Shape P_E <- P_lqr (normalized); two shape rounds:
     b.   Bisect region size rhoE:
            gamma(E) <- 0.5*Mphi(E)*rho_max(E,K) + eta_fit(c_K)   [analytic]
            feasibility oracle: LMI-1 in (P, g_d, D, G)
          back off 20% from the feasibility edge;
          P_E <- P (self-consistency shape update).
     c. alpha <- min(state caps, input caps, containment cap)      [Lemma 2c]
 5. Keep the candidate maximizing alpha.
 6. Final verification: E_final = {V <= grow*alpha}; recompute gamma on E_final;
    re-verify LMI-1 with P FIXED (multipliers re-optimized, g_d minimized).
 7. Invariance certificate LMI-2 on tau_1 grid -> dbar_max(alpha).
 8. Return (K, P, alpha, gamma, dbar_e, dbar_max, g_d, mu values).
```

The bisection-plus-back-off realizes the self-consistency iteration of contribution C2: grow the region, recompute the remainder weight, re-verify, to a fixed point; the back-off keeps genuine margin so that the final verification with fixed $P$ and the invariance certificate retain feasibility.

### Algorithm 2: online supervisor (`mpc/simulate_cl.m`, `supervisor/invalidation_lp.m`)

```
At every step k:
 1. Eligible set E_k = {i : group(i) = commanded group, not falsified}.
 2. Every T_sup steps, with window of last L transitions:
      falsify hypotheses by LP-i (sound, Proposition 1).
      If E_k empty: declare; engage most conservative pair of the group;
                    clear group flags (re-identification).
 3. Solve incumbent MPC. If infeasible or incumbent not in E_k: mandatory
    switch to the feasible candidate with smallest predicted cost
    (feasibility-gated); if none, terminal-controller fallback (saturated).
 4. Else, if dwell expired and a candidate improves the incumbent's optimal
    cost by more than eps_hyst and is feasible now: voluntary switch.
 5. Apply u_0; advance dwell counter; log.
```

---

## 9. Extension (documented, not mainline): dynamic terminal controllers

A dynamic output-feedback terminal controller $\xi^+ = A_K \xi + B_K y$, $u = C_K \xi + D_K y$ synthesized by unrestricted `musyn` would replace the static gain. The terminal certificate then lives on the augmented state $(x, \xi)$: $V_f(x,\xi) = \|(x,\xi)\|_P^2$, the terminal set is an ellipsoid in the augmented space, and the terminal-time controller state $\xi_N$ becomes a decision variable of the MPC (initialization of the terminal policy). All lemmas carry over verbatim on the augmented LFT; the costs are a larger terminal SDP and a nonconvex coupling between $\xi_N$ and the predicted tail, which is why the mainline uses static gains.

---

## 10. File map

| layer | files |
|---|---|
| model | `cstr_params, cstr_f, cstr_jac_ct, cstr_rk4, cstr_rk4_jac, cstr_equilibria, cstr_op_at_T, cstr_interval_bounds, rk4_remainder_gain, affine_fit_AB, bias_bound` |
| synthesis | `build_lft, synth_musyn, certificate_lmi, invariance_lmi, alpha_max, design_pair, design_bank, mu_crosscheck` |
| baselines | `lqr_lipschitz_pair, term_eq_pair` (unstructured ball = `design_pair` with `lumped`) |
| mpc | `build_nmpc, nmpc_solve, simulate_cl` |
| supervisor | `invalidation_lp` |
| experiments | `E1_terminal_sets, E2_montecarlo, E3_transition_drift, E4_ablation` |
| tests | `smoke_test, test_model, test_uss_musyn, test_synthesis, test_baselines, test_mpc, margin_study` |
