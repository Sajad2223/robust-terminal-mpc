function lftd = affine_fit_AB(xe, ue, theta_c, theta_r, p)
%AFFINE_FIT_AB Affine-in-delta fit of the exact discrete-time Jacobians
%   (Ad, Bd) of the RK4 map over the parameter box, in SCALED coordinates,
%   with a numerically verified residual bound.
%
%   theta = theta_c + diag(theta_r) * delta,  delta in [-1,1]^3
%   [As(delta), Bs(delta)] ~ [A0s, B0s] + sum_j delta_j [Ajs, Bjs]
%   eta_fit: verified (dense-grid + safety factor) bound on the 2-norm of the
%   residual [As - Asfit, Bs - Bsfit]; folded into the LTV uncertainty block.
%
%   Each [Ajs, Bjs] is rank-factored as Lj*Rj so that delta_j enters as a
%   repeated-scalar block of size r_j.

Sx = p.Sx; Su = p.Su;
scAB = @(A, B) deal(Sx\A*Sx, Sx\B*Su);

% --- fit grid: {-1,0,1}^3 ------------------------------------------------
[g1, g2, g3] = ndgrid([-1 0 1]);
D = [g1(:), g2(:), g3(:)];
m = size(D,1);
Phi = [ones(m,1), D];                     % regression matrix
Yab = zeros(m, p.nx*(p.nx+p.nu));
for ii = 1:m
    th = theta_c + theta_r.*D(ii,:)';
    [Ad, Bd] = cstr_rk4_jac(xe, ue, th, p);
    [As, Bs] = scAB(Ad, Bd);
    Yab(ii,:) = reshape([As, Bs], 1, []);
end
C = Phi \ Yab;                            % least squares fit
unpack = @(row) reshape(row, p.nx, p.nx+p.nu);
M0 = unpack(C(1,:)); A0s = M0(:,1:p.nx); B0s = M0(:,p.nx+1:end);
Aj = cell(3,1); Bj = cell(3,1);
for j = 1:3
    Mj = unpack(C(1+j,:));
    Aj{j} = Mj(:,1:p.nx); Bj{j} = Mj(:,p.nx+1:end);
end

% --- residual validation on dense grid -----------------------------------
gl = linspace(-1, 1, 7);
[v1, v2, v3] = ndgrid(gl);
Dv = [v1(:), v2(:), v3(:)];
res = 0; resA = 0; resB = 0; devA = 0; devB = 0;
for ii = 1:size(Dv,1)
    d = Dv(ii,:)';
    th = theta_c + theta_r.*d;
    [Ad, Bd] = cstr_rk4_jac(xe, ue, th, p);
    [As, Bs] = scAB(Ad, Bd);
    Afit = A0s + d(1)*Aj{1} + d(2)*Aj{2} + d(3)*Aj{3};
    Bfit = B0s + d(1)*Bj{1} + d(2)*Bj{2} + d(3)*Bj{3};
    res = max(res, norm([As - Afit, Bs - Bfit], 2));
    resA = max(resA, norm(As - Afit, 2));   % separate A/B parts: the
    resB = max(resB, norm(Bs - Bfit, 2));   % B part rescales with c_K
    devA = max(devA, norm(As - A0s, 2));    % LUMPED parametric deviation
    devB = max(devB, norm(Bs - B0s, 2));    % (used only by the baselines)
end
eta_fit = 1.25*res;   % safety factor on the dense-grid maximum

% --- rank factorization: [Ajs Bjs] = Lj * Rj + truncation ----------------
% Dropped singular values are NOT covered by the repeated-scalar blocks, so
% their worst-case contribution (|delta_j| <= 1) is added to eta_fit and
% covered by the LTV block instead.
blocks = struct('L', {}, 'R', {}, 'r', {}, 'trunc', {});
eta_trunc = 0;
for j = 1:3
    M = [Aj{j}, Bj{j}];
    [U, S, V] = svd(M);
    sv = diag(S);
    r = sum(sv > max(1e-8, 1e-4*max(sv)));
    if r == 0
        % parameter does not affect the linearization (enters only via bias)
        blocks(j) = struct('L', zeros(p.nx,0), 'R', zeros(0,p.nx+p.nu), ...
                           'r', 0, 'trunc', max([sv; 0]));
    else
        sq = sqrt(sv(1:r));
        blocks(j) = struct('L', U(:,1:r)*diag(sq), ...
                           'R', diag(sq)*V(:,1:r)', 'r', r, ...
                           'trunc', max([sv(r+1:end); 0]));
    end
    eta_trunc = eta_trunc + blocks(j).trunc;
end

lftd.theta_c = theta_c; lftd.theta_r = theta_r;
lftd.A0s = A0s; lftd.B0s = B0s;
lftd.Aj = Aj; lftd.Bj = Bj;
lftd.blocks = blocks;
lftd.eta_fit = eta_fit + eta_trunc;
lftd.eta_trunc = eta_trunc;
lftd.res_grid = res;
lftd.resA = 1.25*resA; lftd.resB = 1.25*resB;
% c_K-rescaled fit residual: covers (dA)x + (dB)u by gamma*||[x; u/cK]||
lftd.eta_fit_cK = @(cK) sqrt(lftd.resA^2 + (cK*lftd.resB)^2) + cK*eta_trunc;
% Lumped parametric deviation (baselines (b),(c) only): the whole parametric
% family is covered by one norm ball, destroying the real-block structure
lftd.devA = 1.05*devA; lftd.devB = 1.05*devB;
lftd.gamma_param_cK = @(cK) sqrt(lftd.devA^2 + (cK*lftd.devB)^2);
end
