function E2_montecarlo()
%E2_MONTECARLO Monte Carlo over Theta and noise at OP350.
%   Proposed scheme (mu pair + supervisor) vs terminal-equality MPC:
%   closed-loop cost distribution, constraint-violation rate, solver
%   statistics, soundness check (true hypothesis never falsified), and
%   empirical terminal-set invariance.
rng(21, 'twister');
p = cstr_params();
bank = design_bank();
root = fileparts(fileparts(mfilename('fullpath')));
N = 100; T = 300; Nmc = 100;

pairs = bank.pairs;
for i = 1:numel(pairs)
    pairs{i}.prob = build_nmpc(p, pairs{i}, N);
end
hyp350 = struct('Te', 350, 'theta_c', p.theta0, 'theta_r', p.theta_rad, ...
                'name', 'OP350');
teq = term_eq_pair(p, hyp350);
teq.prob = build_nmpc(p, teq, N);
pairs_teq = {teq};

prop = pairs{2};
Phalf = prop.P; alf = prop.alpha;

res = struct('Jcl', nan(Nmc,2), 'viol', zeros(Nmc,2), 'infeas', zeros(Nmc,2), ...
    'tsolve', nan(Nmc,2), 'false_true_hyp', zeros(Nmc,1), ...
    'inv_viol', zeros(Nmc,1), 'entered', zeros(Nmc,1), 'nreident', zeros(Nmc,1));

for mc = 1:Nmc
    th = p.theta0 + p.theta_rad.*(2*rand(3,1) - 1);    % true theta in box
    W = (2*rand(p.nx, T) - 1).*p.w_max;
    x0 = prop.op.xe + [0.08*(2*rand-1); 10*(2*rand-1)];

    scen = struct('Tsim', T, 'x_init', x0, 'theta_fun', @(k) th, 'W', W, ...
        'groups', [1 2 3 2], 'cmd', 2*ones(1,T), 'mode', 'unfalsified', ...
        'sigma0', 2);
    lg = simulate_cl(p, pairs, scen);
    res.Jcl(mc,1) = sum(lg.ell);
    res.viol(mc,1) = nnz(lg.viol);
    res.infeas(mc,1) = T - nnz(lg.feasible);
    res.tsolve(mc,1) = mean(lg.t_solve(lg.feasible));
    % soundness of Proposition 1: the true hypothesis (2) must never be
    % falsified. A re-identification event implies hypothesis 2 was flagged
    % (it fires only when ALL of group {2,4} are falsified), so it counts
    % as a violation even though the flag was cleared before logging.
    res.false_true_hyp(mc) = any(lg.falsified(2,:)) || ~isempty(lg.reident);
    res.nreident(mc) = numel(lg.reident);
    % empirical invariance of X_f under the true closed loop
    Vtraj = sum((p.Sx\(lg.X - prop.op.xe)).*(prop.P*(p.Sx\(lg.X - prop.op.xe))), 1);
    kin = find(Vtraj <= alf, 1);
    if ~isempty(kin)
        res.entered(mc) = 1;
        res.inv_viol(mc) = any(Vtraj(kin:end) > alf*(1 + 1e-6));
    end

    scen.mode = 'off'; scen.sigma0 = 1; scen.groups = 1; scen.cmd = ones(1,T);
    lg2 = simulate_cl(p, pairs_teq, scen);
    res.Jcl(mc,2) = sum(lg2.ell);
    res.viol(mc,2) = nnz(lg2.viol);
    res.infeas(mc,2) = T - nnz(lg2.feasible);
    res.tsolve(mc,2) = mean(lg2.t_solve(lg2.feasible));
    if mod(mc, 10) == 0, fprintf('  mc %d/%d\n', mc, Nmc); end
end

fprintf('\n=== E2 summary (%d runs, %d steps each) ===\n', Nmc, T);
fprintf('closed-loop cost  : mu+supervisor median %.3f [%.3f, %.3f] | term-eq median %.3f [%.3f, %.3f]\n', ...
    median(res.Jcl(:,1)), quantile(res.Jcl(:,1), 0.05), quantile(res.Jcl(:,1), 0.95), ...
    median(res.Jcl(:,2)), quantile(res.Jcl(:,2), 0.05), quantile(res.Jcl(:,2), 0.95));
fprintf('violation steps   : %d | %d (totals)\n', sum(res.viol(:,1)), sum(res.viol(:,2)));
fprintf('infeasible steps  : %d | %d (totals)\n', sum(res.infeas(:,1)), sum(res.infeas(:,2)));
fprintf('mean solve time   : %.1f ms | %.1f ms\n', 1e3*mean(res.tsolve(:,1)), 1e3*mean(res.tsolve(:,2)));
fprintf('true hyp falsified: %d/%d runs (soundness check, expect 0)\n', ...
    sum(res.false_true_hyp), Nmc);
fprintf('X_f entered/invariance violated: %d/%d entered, %d violations\n', ...
    sum(res.entered), Nmc, sum(res.inv_viol));

save(fullfile(root, 'results', 'E2.mat'), 'res');

fig = figure('Visible', 'off', 'Position', [0 0 900 350]);
subplot(1,2,1)
histogram(res.Jcl(:,1), 20); hold on; histogram(res.Jcl(:,2), 20);
legend({'\mu + supervisor', 'terminal equality'}); xlabel('closed-loop cost');
title('E2: cost distribution');
subplot(1,2,2)
histogram(1e3*res.tsolve(:,1), 15); hold on; histogram(1e3*res.tsolve(:,2), 15);
legend({'\mu + supervisor', 'terminal equality'}); xlabel('mean solve time [ms]');
title('solver statistics');
exportgraphics(fig, fullfile(root, 'plots', 'E2_montecarlo.png'), 'Resolution', 160);
fprintf('E2 done; figure saved to plots/E2_montecarlo.png\n');
end
