function E1_terminal_sets()
%E1_TERMINAL_SETS Headline experiment.
%   Part 1: certified terminal sets and N-step feasible regions in the
%           (cA, T) plane at OP350 for (a) proposed mu pair, (c) unstructured
%           ball (same LMI machinery, single full block), (d) terminal
%           equality. Baseline (b) LQR+ball certifies the empty set at the
%           nominal radii (reported).
%   Part 2: certified-set area vs uncertainty level rho (multiples of the
%           nominal per-hypothesis radii), controllers FIXED from the
%           nominal designs; certificates re-run per rho. Shows the lumped
%           certificates collapsing first.
rng(11, 'twister');
p = cstr_params();
bank = design_bank();
root = fileparts(fileparts(mfilename('fullpath')));
N = 100;

hyp350 = struct('Te', 350, 'theta_c', p.theta0, 'theta_r', p.theta_rad, ...
                'name', 'OP350');
prop = bank.pairs{2};
S = load(fullfile(root, 'results', 'baselines_op350.mat'));
unst = S.c; lqrb = S.b;
teq = term_eq_pair(p, hyp350);
area = @(pr) pi*pr.alpha/sqrt(det(pr.P));

fprintf('=== E1 part 1: N-step feasible regions (N = %d, grid) ===\n', N);
methods = {prop, unst, teq};
mnames = {'mu-structured', 'unstructured', 'terminal-eq'};
cag = linspace(p.x_lb(1) + 0.01, p.x_ub(1) - 0.01, 41);
Tg  = linspace(p.x_lb(2) + 1,    p.x_ub(2) - 1,    41);
FEAS = false(numel(cag), numel(Tg), numel(methods));
for m = 1:numel(methods)
    pr = methods{m};
    pr.prob = build_nmpc(p, pr, N);
    t0 = tic;
    nf = 0;
    for ia = 1:numel(cag)
        for it = 1:numel(Tg)
            out = nmpc_solve(pr.prob, [cag(ia); Tg(it)]);
            FEAS(ia, it, m) = out.feasible;
            nf = nf + out.feasible;
        end
    end
    ar = nf/numel(FEAS(:,:,m));
    fprintf('  %-14s: feasible fraction %.3f (%.1f s)\n', mnames{m}, ar, toc(t0));
end

fprintf('=== E1 part 2: certified area vs uncertainty level ===\n');
rho_grid = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0];
areas = zeros(numel(rho_grid), 3);   % [proposed, unstructured, lqr-ball]
dbm   = zeros(numel(rho_grid), 3);   % certified bias tolerance
dbe   = zeros(numel(rho_grid), 1);   % actual bias bound
for r = 1:numel(rho_grid)
    rho = rho_grid(r);
    hyp = hyp350; hyp.theta_r = rho*p.theta_rad;
    % (a) proposed, K fixed from nominal design
    try
        pa = design_pair(p, hyp, struct('quiet', true, 'fixedK', prop.K));
        areas(r,1) = area(pa); dbm(r,1) = pa.dbar_max;
    catch, areas(r,1) = 0; end
    % (c) unstructured, K fixed from nominal lumped design
    try
        pc = design_pair(p, hyp, struct('quiet', true, 'fixedK', unst.K, ...
                                        'lumped', true));
        areas(r,2) = area(pc); dbm(r,2) = pc.dbar_max;
    catch, areas(r,2) = 0; end
    % (b) LQR + ball
    pb = lqr_lipschitz_pair(p, hyp);
    if pb.alpha > 0, areas(r,3) = area(pb); dbm(r,3) = pb.dbar_max; end
    dbe(r) = bias_bound(prop.op.xe, prop.op.ue, hyp.theta_c, hyp.theta_r, p);
    fprintf('  rho=%.2f: area mu=%.4f unstr=%.4f lqr=%.4f | bias=%.4f dbarmax=[%.4f %.4f %.4f]\n', ...
        rho, areas(r,1), areas(r,2), areas(r,3), dbe(r), dbm(r,1), dbm(r,2), dbm(r,3));
end

save(fullfile(root, 'results', 'E1.mat'), 'FEAS', 'cag', 'Tg', 'areas', ...
    'dbm', 'dbe', 'rho_grid', 'mnames');

% ---- figures -------------------------------------------------------------
fig = figure('Visible', 'off', 'Position', [0 0 1100 450]);
subplot(1,2,1); hold on
cols = lines(4);
% feasible-region boundaries
for m = 1:numel(methods)
    Fm = squeeze(FEAS(:,:,m))';
    contour(cag, Tg, double(Fm), [0.5 0.5], 'Color', cols(m,:), 'LineWidth', 1.4);
end
pts = ellipse_pts(prop.P, prop.alpha, prop.op.xe, p.Sx);
fill(pts(1,:), pts(2,:), cols(1,:), 'FaceAlpha', 0.35, 'EdgeColor', cols(1,:));
pts = ellipse_pts(unst.P, unst.alpha, unst.op.xe, p.Sx);
fill(pts(1,:), pts(2,:), cols(2,:), 'FaceAlpha', 0.35, 'EdgeColor', cols(2,:));
plot(prop.op.xe(1), prop.op.xe(2), 'k+', 'MarkerSize', 8);
xlabel('c_A [mol/L]'); ylabel('T [K]');
title('terminal sets and N-step feasible regions (OP350)');
legend([mnames, {'X_f mu', 'X_f unstructured'}], 'Location', 'best');
subplot(1,2,2); hold on
plot(rho_grid, areas(:,1), '-o', 'Color', cols(1,:), 'LineWidth', 1.5);
plot(rho_grid, areas(:,2), '-s', 'Color', cols(2,:), 'LineWidth', 1.5);
plot(rho_grid, areas(:,3), '-^', 'Color', cols(3,:), 'LineWidth', 1.5);
xlabel('uncertainty level \rho (multiples of nominal radii)');
ylabel('certified terminal-set area (scaled)');
legend({'proposed \mu', 'unstructured ball', 'LQR + ball'});
title('certified area vs uncertainty level');
grid on
exportgraphics(fig, fullfile(root, 'plots', 'E1_sets_and_sweep.png'), 'Resolution', 160);
fprintf('E1 done; figure saved to plots/E1_sets_and_sweep.png\n');
end
