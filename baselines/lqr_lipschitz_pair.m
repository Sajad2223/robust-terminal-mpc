function pair = lqr_lipschitz_pair(p, hyp, opts)
%LQR_LIPSCHITZ_PAIR Baseline (b): discrete-time Chen-Allgower style terminal
%   pair. Nominal LQR gain, P from a kappa_m-margined Lyapunov equation,
%   and ALL uncertainty (parametric family + linearization remainder) lumped
%   into one norm ball ||r|| <= gamma(alpha) ||[x; u/cK]||. The decrease
%   condition is the scalar completion-of-squares argument:
%
%     V+ - V <= -x'Qt x + V(-kappa_m + 2 aP s cz g + s^2 cz^2 g^2 ... )
%
%   with aP = ||P^1/2 Abar P^-1/2||, s = sqrt(lmax(P)),
%   cz = sqrt(lmax(P^-1/2 (I + K'K/cK^2) P^-1/2)), g = gamma(alpha).
%   Feasible iff h(alpha) := 2 aP s cz g + (s cz g)^2 <= kappa_m.
%   alpha maximized by bisection; kappa_m line-searched on a grid.
%
%   Same analytic remainder machinery and the same cK-weighted ball as the
%   proposed method: the ONLY difference is the lumping of the parametric
%   structure and the norm-based (rather than multiplier-based) certificate.
%
%   Returns a pair struct interface-compatible with design_pair.

if nargin < 3, opts = struct(); end
if ~isfield(opts, 'kappa_grid'), opts.kappa_grid = [0.01 0.02 0.05 0.1 0.2 0.3]; end
if ~isfield(opts, 'quiet'), opts.quiet = true; end

op = cstr_op_at_T(p, hyp.Te, hyp.theta_c);
lftd = affine_fit_AB(op.xe, op.ue, hyp.theta_c, hyp.theta_r, p);
dbar_e = bias_bound(op.xe, op.ue, hyp.theta_c, hyp.theta_r, p);

[Klqr, ~] = dlqr(lftd.A0s, lftd.B0s, p.Q, p.R);
K = -Klqr;
cK = max(1, norm(K));
Abar = lftd.A0s + lftd.B0s*K;
Qt = p.Q + K'*p.R*K;
rhoA2 = max(abs(eig(Abar)))^2;

best = struct('alpha', 0, 'P', [], 'kappa_m', NaN, 'kappa_eff', NaN);
for km = opts.kappa_grid
    if 1 - km <= rhoA2, continue; end   % Lyapunov equation must be solvable
    A2 = Abar/sqrt(1 - km);
    P = dlyap(A2', Qt/(1 - km));
    s  = sqrt(max(eig(P)));
    Ph = sqrtm(P);
    aP = norm(Ph*Abar/Ph);
    IKh = [eye(p.nx); K/cK];
    cz = sqrt(max(eig((Ph\(IKh'*IKh))/Ph)));

    % feasibility of the decrease condition at level alpha
    gam_fun = @(alpha) lump_gamma(p, op, lftd, P, alpha, K, cK);
    hfun = @(alpha) 2*aP*s*cz*gam_fun(alpha) + (s*cz*gam_fun(alpha))^2 - km;
    if hfun(1e-8) > 0, continue; end    % even a point set fails
    % bisection on alpha (h is increasing in alpha)
    lo = 1e-8; hi = 1;
    while hfun(hi) <= 0 && hi < 1e6, lo = hi; hi = 10*hi; end
    for it = 1:40
        mid = sqrt(lo*hi);
        if hfun(mid) <= 0, lo = mid; else, hi = mid; end
    end
    alpha_dec = lo;
    % admissibility caps (E = X_f itself: the C-A region is the level set)
    [alpha_cap, caps] = alpha_max(P, K, op, p, P, alpha_dec*1.0001);
    alpha = min(alpha_dec, alpha_cap);
    if alpha > best.alpha
        g = gam_fun(alpha);
        kappa_eff = km - 2*aP*s*cz*g - (s*cz*g)^2;     % leftover margin
        cfac = sqrt(max(1 - km + 2*aP*s*cz*g + (s*cz*g)^2, 0));
        best = struct('alpha', alpha, 'P', P, 'kappa_m', km, ...
                      'kappa_eff', kappa_eff, 'caps', caps, ...
                      'gamma_tot', g, 'cfac', cfac);
    end
end

pair.name = [hyp.name '-LQRlump'];
pair.hyp = hyp; pair.op = op; pair.lftd = lftd;
pair.K = K; pair.P = best.P; pair.alpha = best.alpha;
pair.dbar_e = dbar_e;
pair.beta = 1;
if best.alpha > 0
    pair.gamma_tot = best.gamma_tot;
    pair.caps = best.caps;
    pair.kappa = min(eig(sqrtm(inv(best.P))*Qt*sqrtm(inv(best.P))));
    % bias tolerance from the contraction factor (P-norm argument)
    pair.dbar_max = sqrt(best.alpha)*(1 - best.cfac)/sqrt(max(eig(best.P)));
    pair.kappa_m = best.kappa_m;
else
    pair.P = eye(p.nx); pair.gamma_tot = inf; pair.kappa = 0;
    pair.dbar_max = 0; pair.kappa_m = NaN; pair.caps = struct();
end
pair.rpi_bias_ok = dbar_e <= pair.dbar_max;

if ~opts.quiet
    fprintf('  LQR-lump %s: alpha=%.4g (kappa_m=%.3g, gamma=%.4g, dbar_max=%.5f)\n', ...
        hyp.name, pair.alpha, pair.kappa_m, pair.gamma_tot, pair.dbar_max);
end
end

function gamma_tot = lump_gamma(p, op, lftd, P, alpha, K, cK)
%Lumped uncertainty gain on E = {x'Px <= alpha}: parametric deviation +
%   analytic remainder + fit residual, all in one cK-weighted ball.
PEinv = inv(P);
hw_x = sqrt(alpha*diag(PEinv));
hw_u = sqrt(alpha*(K*PEinv*K'));
box.x_lo = op.xe - p.Sx*hw_x;  box.x_hi = op.xe + p.Sx*hw_x;
box.u_lo = op.ue - p.Su*hw_u;  box.u_hi = op.ue + p.Su*hw_u;
p2 = p; p2.Su = p.Su*cK;
Mphi = rk4_remainder_gain(box, lftd.theta_c, lftd.theta_r, p2);
IKh = [eye(p.nx); K/cK];
PEh = sqrtm(PEinv);
rho_max = sqrt(alpha*max(eig(PEh*(IKh'*IKh)*PEh)));
gamma_tot = 0.5*Mphi*rho_max + lftd.eta_fit_cK(cK) + lftd.gamma_param_cK(cK);
end
