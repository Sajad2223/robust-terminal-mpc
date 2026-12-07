function M = build_lft(lftd, gamma_tot, p, cK)
%BUILD_LFT Numeric LFT data of the uncertain linearized model around an OP,
%   in scaled deviation coordinates.
%
%   x+ = A x + Bu u + Bp p + d          (d: exogenous disturbance channel)
%   q  = Cq x + Dqu u
%   p  = Delta q,  Delta = blkdiag(delta_1 I_{r1}, ..., Delta_nl),
%       delta_j in [-1,1] (real, possibly time-varying), ||Delta_nl|| <= 1 (LTV)
%   z  = Cz x + Dzu u                   (stage-cost performance output)
%
%   The LTV block input is the SHAPED signal q_nl = W_nl [x; u] with
%   W_nl = gamma_tot * diag(I_nx, 1/cK); its output p_nl enters the state
%   equation directly, so it covers any residual with
%   ||residual|| <= gamma_tot ||[x; u/cK]||. The input rescaling cK ~ ||K||
%   reflects that the vector field is affine in u (input curvature of the
%   RK4 map is O(h^2)); without it the remainder weight overcharges the
%   terminal controller's input range by a factor ~||K||.

if nargin < 4, cK = 1; end
nx = p.nx; nu = p.nu;

M.A  = lftd.A0s;
M.Bu = lftd.B0s;

Bp = []; Cq = []; Dqu = [];
np_list = []; nq_list = []; real_ranks = [];
for j = 1:numel(lftd.blocks)
    bj = lftd.blocks(j);
    if bj.r == 0, continue; end
    Bp  = [Bp, bj.L];                  %#ok<AGROW>
    Cq  = [Cq;  bj.R(:, 1:nx)];        %#ok<AGROW>
    Dqu = [Dqu; bj.R(:, nx+1:end)];    %#ok<AGROW>
    np_list(end+1) = bj.r;             %#ok<AGROW>
    nq_list(end+1) = bj.r;             %#ok<AGROW>
    real_ranks(end+1) = bj.r;          %#ok<AGROW>
end
% LTV remainder block: q_nl = gamma_tot [x; u/cK] (R^{nx+nu}), p_nl in R^{nx}
Bp  = [Bp, eye(nx)];
Cq  = [Cq;  gamma_tot*[eye(nx); zeros(nu, nx)]];
Dqu = [Dqu; gamma_tot*[zeros(nx, nu); eye(nu)/cK]];
np_list(end+1) = nx;
nq_list(end+1) = nx + nu;

M.Bp = Bp; M.Cq = Cq; M.Dqu = Dqu;
M.np_list = np_list; M.nq_list = nq_list;
M.real_ranks = real_ranks;             % sizes of the repeated real blocks
M.np = sum(np_list); M.nq = sum(nq_list);

% Performance (stage cost) channel
M.Cz  = [sqrtm(p.Q); zeros(nu, nx)];
M.Dzu = [zeros(nx, nu); sqrtm(p.R)];
M.nz  = nx + nu;

% Exogenous channel (unscaled identity; ||d|| <= dbar handled by the user)
M.Bd = eye(nx);
M.nd = nx;
M.gamma_tot = gamma_tot;
M.cK = cK;
end
