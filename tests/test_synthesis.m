function test_synthesis()
%TEST_SYNTHESIS Design the OP2 (open-loop unstable) terminal pair and verify
%   the certified properties on the TRUE nonlinear plant by Monte Carlo:
%   robust decrease, robust positive invariance, constraint admissibility.
%   This is the end-to-end validation of the Lemma 1 + Lemma 2 chain.
rng(2, 'twister');
p = cstr_params();

hyp = struct('Te', 350, 'theta_c', p.theta0, 'theta_r', p.theta_rad, ...
             'name', 'OP350-nominal');
fprintf('=== design_pair OP350 (unstable) ===\n');
t0 = tic;
pair = design_pair(p, hyp);
fprintf('design time: %.1f s\n', toc(t0));

fprintf('=== mussv frequency-gridded cross-check ===\n');
[mu_peak, ~, mubnds] = mu_crosscheck(pair.M, pair.K, p, pair.gd);
fprintf('  per-frequency mixed mu: peak upper = %.4f, peak lower = %.4f\n', ...
    mu_peak, max(mubnds(:,2)));
assert(mu_peak < 1, 'per-frequency mu >= 1 contradicts LMI feasibility');

fprintf('=== Monte Carlo validation on the true nonlinear plant ===\n');
P = pair.P; K = pair.K; alpha = pair.alpha;
xe = pair.op.xe; ue = pair.op.ue;
Phalf = sqrtm(P);
nviol_dec = 0; nviol_inv = 0; nviol_u = 0;
worst_dec = -inf; worst_V = 0;
Ntrial = 20000;
for trial = 1:Ntrial
    % sample xs in X_f (uniform direction, biased to the boundary)
    v = randn(p.nx,1); v = v/norm(v);
    s = sqrt(alpha)*rand^(1/4);
    xs = Phalf\(v*s);
    th = p.theta0 + p.theta_rad.*(2*rand(3,1)-1);
    us = K*xs;
    x  = xe + p.Sx*xs;
    u  = ue + p.Su*us;
    if u > p.u_ub || u < p.u_lb, nviol_u = nviol_u + 1; end
    xp = cstr_rk4(x, u, th, p);
    xps = p.Sx\(xp - xe);
    V  = xs'*P*xs; Vp = xps'*P*xps;
    ell = xs'*p.Q*xs + us'*p.R*us;
    d_act = p.Sx\(cstr_rk4(xe, ue, th, p) - xe);
    slack = Vp - V + ell - pair.gd*(d_act'*d_act);   % must be <= 0
    worst_dec = max(worst_dec, slack);
    if slack > 1e-9, nviol_dec = nviol_dec + 1; end
    if V <= alpha && Vp > alpha + 1e-9, nviol_inv = nviol_inv + 1; end
    worst_V = max(worst_V, Vp);
end
fprintf('  trials: %d, decrease violations: %d (worst slack %.3e)\n', ...
    Ntrial, nviol_dec, worst_dec);
fprintf('  invariance violations: %d (max V+ = %.4f vs alpha = %.4f)\n', ...
    nviol_inv, worst_V, alpha);
fprintf('  certified bias tolerance dbar_max = %.4f vs actual bias bound %.4f\n', ...
    pair.dbar_max, pair.dbar_e);
fprintf('  input-constraint violations: %d\n', nviol_u);
assert(nviol_dec == 0, 'certified decrease violated on true plant');
if pair.rpi_bias_ok
    assert(nviol_inv == 0, 'certified invariance violated on true plant');
else
    fprintf('  NOTE: bias exceeds certified dbar_max; invariance not claimed at this theta-radius.\n');
end
assert(nviol_u == 0, 'input admissibility violated');

% physical-units picture of the terminal set
Pinv = inv(P);
fprintf('  X_f half-axes (physical): cA %.4f mol/L, T %.2f K (alpha=%.4f)\n', ...
    sqrt(alpha*Pinv(1,1))*p.Sx(1,1), sqrt(alpha*Pinv(2,2))*p.Sx(2,2), alpha);
area_s = pi*alpha/sqrt(det(P));
fprintf('  area (scaled) = %.4f, K = [%.3f %.3f], gamma_tot = %.4f\n', ...
    area_s, K(1), K(2), pair.gamma_tot);

save(fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'pair_op350.mat'), 'pair');
fprintf('SYNTHESIS TEST PASSED\n');
end
