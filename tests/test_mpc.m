function test_mpc()
%TEST_MPC NMPC regulation at the unstable OP350 with the designed mu pair:
%   convergence from a perturbed start, terminal constraint reached, and a
%   supervisor smoke test (UA fouling drift falsifies the nominal hypothesis).
rng(4, 'twister');
p = cstr_params();
bank = design_bank();
pairs = bank.pairs;
N = 100;

fprintf('=== building NMPC problems ===\n');
for i = 1:numel(pairs)
    pairs{i}.prob = build_nmpc(p, pairs{i}, N);
end

fprintf('=== regulation at OP350 (mu pair), perturbed start ===\n');
i350 = 2;
x0 = pairs{i350}.op.xe + [0.06; -8];      % 8 K cold, off-spec concentration
T = 300;
scen.Tsim = T; scen.x_init = x0;
scen.theta_fun = @(k) p.theta0 + p.theta_rad.*[0.5; -0.5; 0.3];  % fixed in-box theta
scen.W = (2*rand(p.nx, T) - 1).*p.w_max;
scen.groups = [1 2 3 2];                   % pair 4 competes at OP350
scen.cmd = 2*ones(1, T);
scen.mode = 'unfalsified';
scen.sigma0 = i350;
t0 = tic;
log = simulate_cl(p, pairs, scen);
fprintf('  sim time %.1f s, mean solve %.1f ms, max iters %d\n', ...
    toc(t0), 1e3*mean(log.t_solve(log.feasible)), max(log.iters));
fprintf('  feasible steps: %d/%d, fallbacks: %d, violations: %d\n', ...
    nnz(log.feasible), T, nnz(log.fallback), nnz(log.viol));
xT = log.X(:, end);
xsT = p.Sx\(xT - pairs{i350}.op.xe);
fprintf('  final |xs| = %.4f (x = [%.4f %.2f])\n', norm(xsT), xT(1), xT(2));
assert(all(log.feasible), 'MPC lost feasibility during regulation');
assert(norm(xsT) < 0.1, 'did not converge to OP350 neighborhood');
assert(~any(log.falsified(2, :)), 'true hypothesis was falsified (unsound)');

fprintf('=== supervisor smoke: UA fouling drift ===\n');
% start near OP350, true UA drifts from nominal to 88%% of nominal
UAf = 0.88*p.theta0(2);
drift = @(k) p.theta0 + [0; (UAf - p.theta0(2))*min(1, max(0, (k-80)/40)); 0];
scen2 = scen;
scen2.Tsim = 400;
scen2.x_init = pairs{i350}.op.xe + [0.02; -3];
scen2.theta_fun = drift;
scen2.W = (2*rand(p.nx, 400) - 1).*p.w_max;
scen2.cmd = 2*ones(1, 400);
log2 = simulate_cl(p, pairs, scen2);
kf = find(log2.falsified(2, :), 1);
fprintf('  nominal OP350 hypothesis falsified at step %s\n', mat2str(kf));
fprintf('  switches: %s, re-identifications: %s\n', ...
    mat2str(log2.switches), mat2str(log2.reident));
fprintf('  fallbacks: %d, final sigma = %d\n', nnz(log2.fallback), log2.sigma(end));
assert(~isempty(kf), 'drift was never detected');
assert(log2.sigma(end) == 4, 'did not switch to the fouled-UA pair');
assert(~log2.falsified(4, end), 'fouled hypothesis falsified at steady state');
assert(log2.falsified(2, end), 'nominal hypothesis should stay falsified post-drift');
assert(all(log2.feasible | log2.fallback), 'lost both feasibility and fallback');

save(fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'test_mpc.mat'), ...
    'log', 'log2');
fprintf('MPC + SUPERVISOR TESTS PASSED\n');
end
