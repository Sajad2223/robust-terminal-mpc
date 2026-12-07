function test_baselines()
%TEST_BASELINES Certified terminal sets of the three baselines at OP350,
%   against the proposed mu pair (loaded from the bank cache).
rng(5, 'twister');
p = cstr_params();
hyp = struct('Te', 350, 'theta_c', p.theta0, 'theta_r', p.theta_rad, ...
             'name', 'OP350');
bank = design_bank();
prop = bank.pairs{2};
area = @(pr) pi*pr.alpha/sqrt(det(pr.P));

fprintf('=== (b) LQR + lumped Lipschitz ball (Chen-Allgower style) ===\n');
b = lqr_lipschitz_pair(p, hyp, struct('quiet', false));
fprintf('=== (c) unstructured ball, same LMI machinery, single full block ===\n');
c = design_pair(p, hyp, struct('quiet', true, 'lumped', true));
fprintf('  lumped-LMI: alpha=%.4f area=%.4f gamma=%.4f\n', c.alpha, area(c), c.gamma_tot);
fprintf('=== (d) terminal equality ===\n');
d = term_eq_pair(p, hyp);

fprintf('\ncertified terminal-set areas (scaled coordinates):\n');
fprintf('  proposed mu pair : %.4f (alpha=%.3f)\n', area(prop), prop.alpha);
fprintf('  (c) unstructured : %.4f (alpha=%.3f)\n', area(c), c.alpha);
fprintf('  (b) LQR+ball     : %.4f (alpha=%.4g)\n', ...
    ternary(b.alpha > 0, area(b), 0), b.alpha);
fprintf('  (d) terminal eq  : 0 (by definition)\n');

assert(area(prop) > area(c), 'structured certificate should beat lumped');
save(fullfile(fileparts(mfilename('fullpath')), '..', 'results', ...
    'baselines_op350.mat'), 'b', 'c', 'd');
fprintf('BASELINE TESTS PASSED\n');
end

function out = ternary(cnd, a, bb)
if cnd, out = a; else, out = bb; end
end
