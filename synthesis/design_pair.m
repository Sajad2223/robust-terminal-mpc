function pair = design_pair(p, hyp, opts)
%DESIGN_PAIR Offline design of one terminal pair (K_i, P_i, alpha_i, M_i):
%   mixed mu-synthesis + constant-(D,G) certificate + self-consistency
%   iteration on (alpha_i, E_i, W_nl_i).
%
%   Pipeline:
%   A. Affine-in-theta LFT fit, bias bound, LQR initialization.
%   B. Mixed musyn (d-channel weighted by 1/gamma_d so that mu < 1 is the
%      certificate's weighted robust performance test) -> K_mu.
%   C. Gain refinement: candidates {K_mu, blends toward K_lqr}. musyn
%      optimizes robust performance, not terminal-set volume; the certified
%      alpha selects along this one-parameter family. For each candidate,
%      bisect the validity-region size rhoE (LMI = feasibility oracle),
%      with region shape P_E updated between rounds (self-consistency).
%   D. Final verification pass on the certified set with the winning gain.
%
%   hyp: struct with fields Te, theta_c, theta_r, name.

if nargin < 3, opts = struct(); end
def = struct('quiet', false, 'musyn_display', 'off', 'fixedK', [], ...
             'blends', [0, 0.25, 0.5, 0.75], 'shape_rounds', 2, ...
             'nbisect', 9, 'grow', 1.21, 'skip_musyn', false, ...
             'margin', 0.01, 'lumped', false);
% margin: extra certified contraction (V+ <= (1-margin)V - ell + gd||d||^2).
% Larger margin -> larger certified bias tolerance dbar_max but smaller X_f.
% lumped: baseline (c) mode. The real parametric blocks are removed and the
% whole parametric family is absorbed into the LTV ball together with the
% remainder (single full block => the certificate degenerates to a scaled
% small-gain test). Everything else (bounds, bisection, caps) is identical,
% so the comparison isolates exactly the value of keeping the structure.
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opts, fn{k}), opts.(fn{k}) = def.(fn{k}); end
end

op = cstr_op_at_T(p, hyp.Te, hyp.theta_c);
lftd = affine_fit_AB(op.xe, op.ue, hyp.theta_c, hyp.theta_r, p);
dbar_e = bias_bound(op.xe, op.ue, hyp.theta_c, hyp.theta_r, p);

if opts.lumped
    % destroy the structure: no real blocks, parametric family lumped into
    % the LTV ball (gamma_param added in local_gamma via the lumped flag)
    for j = 1:numel(lftd.blocks)
        lftd.blocks(j) = struct('L', zeros(p.nx,0), 'R', zeros(0,p.nx+p.nu), ...
                                'r', 0, 'trunc', lftd.blocks(j).trunc);
    end
    lftd.lumped = true;
else
    lftd.lumped = false;
end

[Klqr, Plqr] = dlqr(lftd.A0s, lftd.B0s, p.Q, p.R);
Klqr = -Klqr;
gd_est = 2*max(eig(Plqr));

% --- B: synthesis on a moderate seed region ------------------------------
mu_syn = NaN;
if ~isempty(opts.fixedK)
    K_mu = opts.fixedK;
elseif opts.skip_musyn
    K_mu = Klqr;
else
    [gam0, cK0] = local_gamma(p, op, lftd, Plqr, 0.01, Klqr);
    M0 = build_lft(lftd, gam0, p, cK0);
    [K_mu, mu_syn] = synth_musyn(M0, p, Klqr, ...
        struct('display', opts.musyn_display, 'wd', 1/sqrt(gd_est)));
end

% --- C: gain refinement + region bisection -------------------------------
best = struct('alpha', -inf);
cands = arrayfun(@(t) (1-t)*K_mu + t*Klqr, opts.blends, 'UniformOutput', false);
if ~isempty(opts.fixedK), cands = {opts.fixedK}; end
for c = 1:numel(cands)
    K = cands{c};
    P_E = Plqr/max(eig(Plqr));   % normalized initial shape
    res = [];
    for round = 1:opts.shape_rounds
        res = bisect_region(p, op, lftd, K, P_E, opts.nbisect, opts.margin);
        if isempty(res), break; end
        P_E = res.P/max(eig(res.P));   % shape update (self-consistency)
    end
    if isempty(res), continue; end
    if ~opts.quiet
        fprintf('  cand %d (blend %.2f): alpha=%.4f rhoE=%.4g gamma=%.4f |K|=%.1f (binding: %s)\n', ...
            c, opts.blends(min(c, numel(opts.blends))), res.alpha, res.rhoE, ...
            res.gamma_tot, norm(K), res.caps.binding);
    end
    if res.alpha > best.alpha
        best = res; best.K = K;
    end
end
assert(isfinite(best.alpha) && best.alpha > 0, ...
    'design_pair: no candidate gain certified a terminal set');

% --- D: final verification pass with P FIXED from the bisection ----------
% E_final = {x'Px <= grow*alpha} strictly contains X_f; the remainder weight
% is recomputed on E_final and the certificate re-verified for the SAME P
% (multipliers re-optimized, gd minimized). This preserves the certified
% geometry and removes the dependence of validity on the iteration history.
K = best.K;
Pf = []; cert = [];
for grow_try = [opts.grow, 1.1, 1.05, 1.02]
    P_E = best.P; rhoE = grow_try*best.alpha;
    [gamma_tot, cK] = local_gamma(p, op, lftd, P_E, rhoE, K);
    M = build_lft(lftd, gamma_tot, p, cK);
    [Pf, cert] = certificate_lmi(M, K, p, ...
        struct('Pfixed', best.P, 'margin', opts.margin));
    if ~isempty(Pf), break; end
end
assert(~isempty(Pf), 'design_pair: final verification failed');
[alpha_f, caps] = alpha_max(Pf, K, op, p, P_E, rhoE);

% companion invariance certificate (RPI under bias + noise)
invc = invariance_lmi(M, K, Pf, p);
dbar_max = invc.dbar_max_fun(alpha_f);

Qt = p.Q + K'*p.R*K;
kappa = min(eig(sqrtm(inv(Pf))*Qt*sqrtm(inv(Pf))));

pair.name = hyp.name;
pair.hyp = hyp;
pair.op = op;
pair.lftd = lftd;
pair.K = K;
pair.P = Pf;
pair.alpha = alpha_f;
pair.P_E = P_E; pair.rhoE = rhoE;
pair.gamma_tot = gamma_tot;
pair.dbar_e = dbar_e;
pair.kappa = kappa;
pair.gd = cert.gd;
pair.invc = invc;
pair.dbar_max = dbar_max;                       % certified bias tolerance
pair.rpi_bias_ok  = dbar_e <= dbar_max;
pair.rpi_noise_ok = (dbar_e + p.wbar_s) <= dbar_max;
pair.mu_syn = mu_syn;
pair.cert = cert;
pair.caps = caps;
pair.M = M;
pair.beta = 1;

if ~opts.quiet
    fprintf('  FINAL %s: alpha=%.4f kappa=%.4f gd=%.1f mu_syn=%.3f\n', ...
        pair.name, alpha_f, kappa, cert.gd, mu_syn);
    fprintf('         dbar_max=%.4f vs bias %.4f (%s) / bias+noise %.4f (%s)\n', ...
        dbar_max, dbar_e, okstr(pair.rpi_bias_ok), ...
        dbar_e + p.wbar_s, okstr(pair.rpi_noise_ok));
end
end

function s = okstr(ok)
if ok, s = 'RPI ok'; else, s = 'NOT RPI'; end
end

% =========================================================================
function [gamma_tot, cK] = local_gamma(p, op, lftd, P_E, rhoE, K)
%Remainder weight on E = {x' P_E x <= rhoE} with terminal inputs K*E, in the
%   cK-rescaled input coordinates u_hat = u/cK (cK ~ ||K||): the curvature
%   bound is computed with input scale Su*cK, which is tight because the
%   vector field is affine in u. Coverage: ||r|| <= gamma_tot ||[x; u/cK]||.
cK = max(1, norm(K));
PEinv = inv(P_E);
hw_x = sqrt(rhoE*diag(PEinv));
hw_u = sqrt(rhoE*(K*PEinv*K'));
box.x_lo = op.xe - p.Sx*hw_x;  box.x_hi = op.xe + p.Sx*hw_x;
box.u_lo = op.ue - p.Su*hw_u;  box.u_hi = op.ue + p.Su*hw_u;
p2 = p; p2.Su = p.Su*cK;
Mphi = rk4_remainder_gain(box, lftd.theta_c, lftd.theta_r, p2);
IKh = [eye(p.nx); K/cK];
PEh = sqrtm(PEinv);
rho_max = sqrt(rhoE*max(eig(PEh*(IKh'*IKh)*PEh)));
gamma_tot = 0.5*Mphi*rho_max + lftd.eta_fit_cK(cK);
if isfield(lftd, 'lumped') && lftd.lumped
    gamma_tot = gamma_tot + lftd.gamma_param_cK(cK);
end
end

function res = bisect_region(p, op, lftd, K, P_E, nbisect, margin)
%Largest rhoE (log-bisection) such that the certificate LMI is feasible on
%   E = {x'P_E x <= rhoE}; returns the certificate backed off from the edge.
try_rho = @(rho) try_certificate(p, op, lftd, K, P_E, rho, margin);

rho = 0.01;
[ok, out] = try_rho(rho);
if ok
    lo = rho; out_lo = out;
    for k = 1:30
        rho = rho*3;
        [ok, out] = try_rho(rho);
        if ~ok, hi = rho; break; end
        lo = rho; out_lo = out;
        hi = [];
    end
    if isempty(hi), hi = rho*3; end   % capped expansion (constraint caps bind anyway)
else
    hi = rho;
    for k = 1:30
        rho = rho/4;
        [ok, out] = try_rho(rho);
        if ok, lo = rho; out_lo = out; break; end
        hi = rho;
        if rho < 1e-9, res = []; return; end
    end
    if ~ok, res = []; return; end
end
for k = 1:nbisect
    rho = sqrt(lo*hi);
    [ok, out] = try_rho(rho);
    if ok, lo = rho; out_lo = out; else, hi = rho; end
end
% back off the feasibility edge: the final verification re-certifies on an
% inflated region with P fixed, which needs genuine slack to succeed
[ok, out] = try_rho(0.8*lo);
if ok, out_lo = out; end
res = out_lo;
end

function [ok, out] = try_certificate(p, op, lftd, K, P_E, rhoE, margin)
[gamma_tot, cK] = local_gamma(p, op, lftd, P_E, rhoE, K);
M = build_lft(lftd, gamma_tot, p, cK);
[P, cert] = certificate_lmi(M, K, p, struct('margin', margin));
ok = ~isempty(P);
out = [];
if ok
    [alpha, caps] = alpha_max(P, K, op, p, P_E, rhoE);
    out = struct('P', P, 'alpha', alpha, 'caps', caps, 'rhoE', rhoE, ...
                 'P_E', P_E, 'gamma_tot', gamma_tot, 'cert', cert);
end
end
