function E4_ablation()
%E4_ABLATION Supervisor ablations on the E3 scenario (transition + fouling
%   step): (i) supervisor off with the worst-case fixed pair (OP350-nominal,
%   wrong after the drift), (ii) oracle selection (true theta known),
%   (iii) prediction-error-only selection (multi-model MASSC style),
%   (iv) proposed unfalsified selection.
rng(41, 'twister');
p = cstr_params();
bank = design_bank();
root = fileparts(fileparts(mfilename('fullpath')));
N = 100; T = 700;

pairs = bank.pairs;
for i = 1:numel(pairs)
    pairs{i}.prob = build_nmpc(p, pairs{i}, N);
end

UAf = 0.88*p.theta0(2);
k_drift = 350;
theta_fun = @(k) p.theta0 + [0; (UAf - p.theta0(2))*(k >= k_drift); 0];
cmd = [ones(1, 100), 2*ones(1, T-100)];
W = (2*rand(p.nx, T) - 1).*p.w_max;     % same realization for all modes

base = struct('Tsim', T, 'x_init', pairs{1}.op.xe, 'theta_fun', theta_fun, ...
    'W', W, 'groups', [1 2 3 2], 'cmd', cmd, 'sigma0', 1);

modes = {'off', 'oracle', 'prederr', 'unfalsified'};
logs = cell(1, 4);
fprintf('=== E4 ablations ===\n');
fprintf('%-12s %10s %6s %9s %9s %9s\n', 'mode', 'cost', 'viol', 'infeas', 'fallback', 'switches');
for m = 1:numel(modes)
    scen = base; scen.mode = modes{m};
    logs{m} = simulate_cl(p, pairs, scen);
    lg = logs{m};
    fprintf('%-12s %10.3f %6d %9d %9d %9d\n', modes{m}, sum(lg.ell), ...
        nnz(lg.viol), T - nnz(lg.feasible), nnz(lg.fallback), size(lg.switches,1));
end

save(fullfile(root, 'results', 'E4.mat'), 'logs', 'modes');

fig = figure('Visible', 'off', 'Position', [0 0 1000 420]);
tax = (0:T-1)*p.Ts;
subplot(2,1,1); hold on
for m = 1:4, plot(tax, cumsum(logs{m}.ell), 'LineWidth', 1.2); end
xline(k_drift*p.Ts, 'r--');
legend([modes, {'drift'}], 'Location', 'northwest'); ylabel('cumulative cost');
title('E4: supervisor ablations (same noise realization)');
subplot(2,1,2); hold on
for m = 1:4, stairs(tax, logs{m}.sigma + 0.04*m, 'LineWidth', 1.1); end
xline(k_drift*p.Ts, 'r--');
ylabel('\sigma(k)'); xlabel('time [min]'); yticks(1:4); ylim([0.5 4.7]);
exportgraphics(fig, fullfile(root, 'plots', 'E4_ablation.png'), 'Resolution', 160);
fprintf('E4 done; figure saved to plots/E4_ablation.png\n');
end
