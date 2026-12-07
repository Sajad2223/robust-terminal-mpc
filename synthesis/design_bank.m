function bank = design_bank(force)
%DESIGN_BANK Offline design of the full terminal-pair bank
%   {(K_i, P_i, alpha_i, M_i)}. Caches to results/bank.mat.
%
%   Hypotheses:
%     1. OP330-nominal   (stable, low conversion)
%     2. OP350-nominal   (open-loop unstable, the classic benchmark OP)
%     3. OP390-nominal   (stable, high conversion)
%     4. OP350-fouledUA  (same setpoint as 2, heat-transfer fouling:
%                         UA centered at 88% of nominal, disjoint UA box ->
%                         falsifiable against hypothesis 2)
rng(7, 'twister');
root = fileparts(fileparts(mfilename('fullpath')));
cachef = fullfile(root, 'results', 'bank.mat');
if nargin < 1, force = false; end
if ~force && exist(cachef, 'file')
    S = load(cachef); bank = S.bank;
    fprintf('design_bank: loaded cache (%d pairs)\n', numel(bank.pairs));
    return
end

p = cstr_params();
UAf = 0.88*p.theta0(2);
hyps = {
  struct('Te', 330, 'theta_c', p.theta0, 'theta_r', p.theta_rad, 'name', 'OP330-nom')
  struct('Te', 350, 'theta_c', p.theta0, 'theta_r', p.theta_rad, 'name', 'OP350-nom')
  struct('Te', 390, 'theta_c', p.theta0, 'theta_r', p.theta_rad, 'name', 'OP390-nom')
  struct('Te', 350, 'theta_c', [p.theta0(1); UAf; p.theta0(3)], ...
         'theta_r', [p.theta_rad(1); 0.05*UAf; p.theta_rad(3)], 'name', 'OP350-foul')
};

pairs = cell(numel(hyps), 1);
for i = 1:numel(hyps)
    fprintf('=== designing pair %d: %s ===\n', i, hyps{i}.name);
    t0 = tic;
    pairs{i} = design_pair(p, hyps{i});
    pairs{i}.design_time = toc(t0);
    % frequency-gridded cross-check (conservatism gap report)
    [mu_pk, ~, mubnds] = mu_crosscheck(pairs{i}.M, pairs{i}.K, p, pairs{i}.gd);
    pairs{i}.mu_freq_peak = mu_pk;
    pairs{i}.mu_freq_lower = max(mubnds(:,2));
end

bank.p = p;
bank.pairs = pairs;
bank.M = numel(pairs);
save(cachef, 'bank');

fprintf('\n%-12s %8s %8s %9s %9s %9s %8s %8s\n', 'pair', 'alpha', 'area_s', ...
    'dbar_max', 'dbar_e', 'mu_syn', 'mu_freq', 'time[s]');
for i = 1:bank.M
    pr = pairs{i};
    area = pi*pr.alpha/sqrt(det(pr.P));
    fprintf('%-12s %8.3f %8.4f %9.5f %9.5f %9.3f %8.3f %8.1f\n', pr.name, ...
        pr.alpha, area, pr.dbar_max, pr.dbar_e, pr.mu_syn, pr.mu_freq_peak, ...
        pr.design_time);
end
end
