function test_model()
%TEST_MODEL Unit tests for the model layer. Validates equilibria, exact RK4
%   Jacobians, the analytic remainder bound, the affine LFT fit, and the
%   bias bound. Fixed seed.
rng(1, 'twister');
p = cstr_params();

fprintf('=== Equilibria at Tc = 300 ===\n');
eqs = cstr_equilibria(p, 300);
for ii = 1:numel(eqs)
    fprintf('  xe = [%.4f, %.2f], max Re(eig) = %+.4f  (%s)\n', ...
        eqs(ii).xe(1), eqs(ii).xe(2), max(real(eqs(ii).eig)), ...
        ternary(max(real(eqs(ii).eig)) < 0, 'stable', 'UNSTABLE'));
end
assert(numel(eqs) >= 3, 'expected >= 3 equilibria at Tc=300 (S-curve)');

fprintf('=== Operating points by target temperature ===\n');
Te_list = [330, 350, 390];
for Te = Te_list
    op = cstr_op_at_T(p, Te);
    fres = norm(cstr_f(op.xe, op.ue, p.theta0, p));
    fprintf('  Te=%g: xe=[%.4f %.2f], ue=%.2f, |f|=%.1e, eig_ct=[%+.3f %+.3f], |eig_dt|=[%.4f %.4f]\n', ...
        Te, op.xe(1), op.xe(2), op.ue, fres, real(op.eig_ct), abs(op.eig_dt));
    assert(fres < 1e-9, 'OP residual too large');
    assert(op.ue > p.u_lb && op.ue < p.u_ub, 'OP input out of bounds');
end
op2 = cstr_op_at_T(p, 350);
assert(max(real(op2.eig_ct)) > 0, 'OP2 should be open-loop unstable');

fprintf('=== Exact RK4 Jacobians vs central finite differences ===\n');
maxerr = 0;
for trial = 1:20
    x = [0.1 + 0.8*rand; 315 + 70*rand];
    u = 275 + 90*rand;
    th = p.theta0 + p.theta_rad.*(2*rand(3,1)-1);
    [Ad, Bd] = cstr_rk4_jac(x, u, th, p);
    J = zeros(2,3);
    hfd = 1e-6;
    base = [x; u];
    sc = max(abs(base), 1);
    for j = 1:3
        zp = base; zm = base;
        zp(j) = zp(j) + hfd*sc(j); zm(j) = zm(j) - hfd*sc(j);
        J(:,j) = (cstr_rk4(zp(1:2), zp(3), th, p) - cstr_rk4(zm(1:2), zm(3), th, p)) ...
                 /(2*hfd*sc(j));
    end
    err = norm([Ad, Bd] - J)/norm(J);
    maxerr = max(maxerr, err);
end
fprintf('  max rel error = %.2e\n', maxerr);
assert(maxerr < 1e-6, 'RK4 Jacobian mismatch');

fprintf('=== Analytic remainder bound (Lagrange/Hessian through RK4) ===\n');
xe = op2.xe; ue = op2.ue;
rx = [0.1; 10];   ru = 10;     % physical half-widths around OP2
box.x_lo = xe - rx; box.x_hi = xe + rx;
box.u_lo = ue - ru; box.u_hi = ue + ru;
[Mphi, binfo] = rk4_remainder_gain(box, p.theta0, p.theta_rad, p);
fprintf('  Mphi (scaled) = %.4f  (MF=%.3f, LF=%.3f)\n', ...
    Mphi, binfo.MF, binfo.LF);
worst = 0;
for trial = 1:5000
    xt = xe + rx.*(2*rand(2,1)-1);
    ut = ue + ru*(2*rand-1);
    th = p.theta0 + p.theta_rad.*(2*rand(3,1)-1);
    [Adt, Bdt] = cstr_rk4_jac(xe, ue, th, p);
    r_phys = cstr_rk4(xt, ut, th, p) - cstr_rk4(xe, ue, th, p) ...
           - Adt*(xt - xe) - Bdt*(ut - ue);
    zs = [p.Sx\(xt - xe); (ut - ue)/p.Su];
    ratio = norm(p.Sx\r_phys) / (0.5*Mphi*norm(zs)^2);
    worst = max(worst, ratio);
end
fprintf('  empirical worst ||r|| / bound = %.4f  (must be <= 1)\n', worst);
assert(worst <= 1, 'remainder bound violated empirically');

fprintf('=== Affine-in-theta LFT fit ===\n');
lftd = affine_fit_AB(xe, ue, p.theta0, p.theta_rad, p);
fprintf('  eta_fit = %.3e (grid residual %.3e), block ranks = [%d %d %d]\n', ...
    lftd.eta_fit, lftd.res_grid, lftd.blocks(1).r, lftd.blocks(2).r, lftd.blocks(3).r);
worstf = 0;
for trial = 1:2000
    d = 2*rand(3,1)-1;
    th = p.theta0 + p.theta_rad.*d;
    [Adt, Bdt] = cstr_rk4_jac(xe, ue, th, p);
    As = p.Sx\Adt*p.Sx; Bs = p.Sx\Bdt*p.Su;
    Afit = lftd.A0s + d(1)*lftd.Aj{1} + d(2)*lftd.Aj{2} + d(3)*lftd.Aj{3};
    Bfit = lftd.B0s + d(1)*lftd.Bj{1} + d(2)*lftd.Bj{2} + d(3)*lftd.Bj{3};
    worstf = max(worstf, norm([As-Afit, Bs-Bfit], 2));
end
fprintf('  MC max fit residual = %.3e (bound %.3e)\n', worstf, lftd.eta_fit);
assert(worstf <= lftd.eta_fit, 'fit residual bound violated');
% factorization consistency: truncation must be recorded and covered
for j = 1:3
    M = [lftd.Aj{j}, lftd.Bj{j}];
    err = norm(M - lftd.blocks(j).L*lftd.blocks(j).R);
    assert(err <= lftd.blocks(j).trunc*1.01 + 1e-12, ...
        'rank factorization truncation not covered: %g > %g', err, lftd.blocks(j).trunc);
end

fprintf('=== Equilibrium bias bound ===\n');
dbar = bias_bound(xe, ue, p.theta0, p.theta_rad, p);
fprintf('  dbar_e (scaled) = %.4f ; scaled noise wbar_s = %.4f\n', dbar, p.wbar_s);
worstb = 0;
for trial = 1:2000
    th = p.theta0 + p.theta_rad.*(2*rand(3,1)-1);
    worstb = max(worstb, norm(p.Sx\(cstr_rk4(xe, ue, th, p) - xe)));
end
fprintf('  MC max bias = %.4f (bound %.4f)\n', worstb, dbar);
assert(worstb <= dbar, 'bias bound violated');

fprintf('ALL MODEL TESTS PASSED\n');
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
