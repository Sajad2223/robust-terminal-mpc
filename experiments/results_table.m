function results_table()
%RESULTS_TABLE Consolidated numbers for the results summary: bank table with
%   certified quantities, the hypothesis-granularity design rule (largest
%   box scale s* with s*-scaled bias within the certified tolerance), and
%   physical set sizes.
p = cstr_params();
bank = design_bank();
fprintf('%-12s %7s %8s %9s %10s %9s %8s %7s\n', 'pair', 'alpha', 'area_s', ...
    'cA_hw', 'T_hw[K]', 'dbar_max', 'bias', 's*');
for i = 1:bank.M
    pr = bank.pairs{i};
    Pinv = inv(pr.P);
    hw = sqrt(pr.alpha*diag(Pinv));
    area = pi*pr.alpha/sqrt(det(pr.P));
    % design rule: bias scales ~linearly with the box radius scale s;
    % certified RPI holds for boxes scaled by s* = dbar_max/bias (noise
    % budget excluded; with noise: (dbar_max - wbar_s)/bias)
    sstar = pr.dbar_max/pr.dbar_e;
    fprintf('%-12s %7.3f %8.4f %9.4f %10.2f %9.5f %8.5f %7.3f\n', pr.name, ...
        pr.alpha, area, hw(1)*p.Sx(1,1), hw(2)*p.Sx(2,2), pr.dbar_max, ...
        pr.dbar_e, sstar);
end
fprintf('\nmu values (synthesis / per-frequency peak upper / lower):\n');
for i = 1:bank.M
    pr = bank.pairs{i};
    fprintf('  %-12s %6.3f / %6.3f / %6.3f   gd=%.0f  kappa=%.4f  |K|=%.1f\n', ...
        pr.name, pr.mu_syn, pr.mu_freq_peak, pr.mu_freq_lower, pr.gd, ...
        pr.kappa, norm(pr.K));
end
end
