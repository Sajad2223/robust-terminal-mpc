function E3_transition_drift()
%E3_TRANSITION_DRIFT Setpoint transition OP330 -> OP350 with a mid-run
%   UA fouling step (12% drop). Shows the falsification timeline, the
%   switching signal, the re-identification fallback, and that the loop
%   never loses both feasibility and fallback.
rng(31, 'twister');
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
cmd = [ones(1, 100), 2*ones(1, T-100)];     % command OP350 from step 101
W = (2*rand(p.nx, T) - 1).*p.w_max;

scen = struct('Tsim', T, 'x_init', pairs{1}.op.xe, 'theta_fun', theta_fun, ...
    'W', W, 'groups', [1 2 3 2], 'cmd', cmd, 'mode', 'unfalsified', ...
    'sigma0', 1);
lg = simulate_cl(p, pairs, scen);

fprintf('=== E3 summary ===\n');
fprintf('switches (step, from, to): %s\n', mat2str(lg.switches));
fprintf('re-identification events: %s\n', mat2str(lg.reident));
k2 = find(lg.falsified(2,:), 1);
fprintf('OP350-nominal falsified first at step %s (drift at %d)\n', mat2str(k2), k_drift);
fprintf('feasible: %d/%d, fallback: %d, violations: %d\n', ...
    nnz(lg.feasible), T, nnz(lg.fallback), nnz(lg.viol));
fprintf('every step has control: %d (feasible or fallback)\n', ...
    all(lg.feasible | lg.fallback));
xT = lg.X(:, end);
fprintf('final state [%.4f %.2f] (target OP350 [%.4f %.2f])\n', ...
    xT(1), xT(2), pairs{2}.op.xe(1), pairs{2}.op.xe(2));

save(fullfile(root, 'results', 'E3.mat'), 'lg', 'k_drift', 'cmd');

tax = (0:T)*p.Ts;
fig = figure('Visible', 'off', 'Position', [0 0 1000 700]);
subplot(4,1,1)
plot(tax, lg.X(2,:), 'LineWidth', 1.2); hold on
yline(350, ':'); yline(330, ':'); xline(k_drift*p.Ts, 'r--');
ylabel('T [K]'); title('E3: transition OP330 \rightarrow OP350 with UA fouling step');
subplot(4,1,2)
plot(tax(1:end-1), lg.U, 'LineWidth', 1.2); hold on; xline(k_drift*p.Ts, 'r--');
ylabel('T_c [K]');
subplot(4,1,3)
stairs(tax(1:end-1), lg.sigma, 'LineWidth', 1.4); hold on; xline(k_drift*p.Ts, 'r--');
ylim([0.5 4.5]); ylabel('\sigma(k)'); yticks(1:4);
yticklabels({'OP330', 'OP350', 'OP390', 'OP350f'});
subplot(4,1,4)
imagesc(tax(1:end-1), 1:4, lg.falsified); colormap(gray);
ylabel('falsified'); yticks(1:4); yticklabels({'1','2','3','4'});
xlabel('time [min]');
exportgraphics(fig, fullfile(root, 'plots', 'E3_transition.png'), 'Resolution', 160);
fprintf('E3 done; figure saved to plots/E3_transition.png\n');
end
