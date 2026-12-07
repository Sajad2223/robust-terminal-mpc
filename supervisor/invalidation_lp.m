function [falsified, margin] = invalidation_lp(p, hyp, Xw, Uw, Xpw)
%INVALIDATION_LP Moving-window convex model-invalidation test for one
%   hypothesis (sound relaxation; Proposition 1).
%
%   Data model: x+ = phi(x, u, theta) + w, |w_i| <= w_max(i),
%   theta = theta_c + diag(theta_r) nu, nu in [-1,1]^3.
%   phi is linearized in theta by symmetric secants through the box; the
%   linearization error is bounded per sample by the corner residual
%   (x1.5 safety) and ADDED to the noise budget, so any theta in the box
%   consistent with the data remains feasible: the test is sound (never
%   falsifies the true hypothesis under correct priors) but not complete.
%
%   Feasibility of the resulting LP in nu decides: infeasible => falsified.
%   margin: max componentwise constraint violation at the LP solution
%   (<= 0 when unfalsified; > 0 quantifies how strongly the data refutes).

L = size(Xw, 2);
A = []; b = [];
for t = 1:L
    x = Xw(:,t); u = Uw(:,t); xp = Xpw(:,t);
    phi0 = cstr_rk4(x, u, hyp.theta_c, p);
    % secant linearization in normalized nu
    Phi = zeros(p.nx, 3);
    for j = 1:3
        thp = hyp.theta_c; thp(j) = thp(j) + hyp.theta_r(j);
        thm = hyp.theta_c; thm(j) = thm(j) - hyp.theta_r(j);
        Phi(:,j) = (cstr_rk4(x, u, thp, p) - cstr_rk4(x, u, thm, p))/2;
    end
    % corner bound on the linearization-in-theta error
    emax = zeros(p.nx, 1);
    corners = dec2bin(0:7) - '0';
    for cidx = 1:8
        nu = 2*corners(cidx,:)' - 1;
        th = hyp.theta_c + hyp.theta_r.*nu;
        emax = max(emax, abs(cstr_rk4(x, u, th, p) - phi0 - Phi*nu));
    end
    emax = 1.5*emax;
    res = xp - phi0;
    % |res - Phi nu| <= w_max + emax  (componentwise)
    A = [A;  Phi; -Phi];                          %#ok<AGROW>
    b = [b;  (p.w_max + emax) + res;              %#ok<AGROW>
             (p.w_max + emax) - res];
    % constraints read: -(wmax+emax) <= res - Phi nu <= wmax + emax
    % i.e.  Phi nu <= res + wmax + emax  and  -Phi nu <= -(res) + wmax + emax
end
lb = -ones(3,1); ub = ones(3,1);
lopts = optimoptions('linprog', 'Display', 'none');
[~, ~, exitflag] = linprog(zeros(3,1), A, b, [], [], lb, ub, lopts);
falsified = (exitflag == -2);
if nargout > 1
    % LP measuring minimal budget inflation needed for consistency
    f = [zeros(3,1); 1];
    As = [A, -ones(size(A,1),1)];
    [zopt, fval, ef2] = linprog(f, As, b, [], [], [lb; -inf], [ub; inf], lopts); %#ok<ASGLU>
    if ef2 == 1, margin = fval; else, margin = inf; end
end
end
