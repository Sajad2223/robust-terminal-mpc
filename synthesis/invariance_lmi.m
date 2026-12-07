function inv = invariance_lmi(M, K, P, p, tau1_grid)
%INVARIANCE_LMI Companion robust-invariance certificate, same structured
%   constant-multiplier class as certificate_lmi but decoupled from the
%   stage-cost decrease rate:
%
%       V(x+) <= tau1 * V(x) + tau2 * ||d||^2     for all admissible Delta.
%
%   Then X_f = {V <= alpha} is robustly positively invariant for all
%   disturbance levels  dbar <= dbar_max(alpha) = sqrt((1-tau1) alpha / tau2).
%
%   Rationale: the decrease certificate only contracts at the stage-cost
%   rate kappa = lambda_min(P^-1/2 Qt P^-1/2), which is orders of magnitude
%   weaker than the true closed-loop contraction; using it for RPI against
%   the equilibrium-shift bias gives hopeless disturbance floors. This LMI
%   certifies the true contraction rate directly. tau1 is line-searched on a
%   grid (the problem is linear in the multipliers and tau2 for fixed tau1).
%
%   Returns inv.tau1, inv.tau2 (vectors over the grid, NaN if infeasible)
%   and inv.dbar_max_fun(alpha) = best certified bias tolerance.

if nargin < 5, tau1_grid = [0.9, 0.95, 0.97, 0.985, 0.99, 0.995, 0.999]; end
% (0.99 = 1 - default certificate margin: feasibility there is implied by
% the decrease certificate, so at least one grid point must succeed)

nx = p.nx;
Acl  = M.A  + M.Bu*K;
Cqcl = M.Cq + M.Dqu*K;
np = M.np; nq = M.nq; nd = M.nd;
nreal = numel(M.real_ranks);

tau2v = nan(size(tau1_grid));
for kk = 1:numel(tau1_grid)
    tau1 = tau1_grid(kk);
    Dq_blocks = cell(1, nreal+1); Dp_blocks = cell(1, nreal+1);
    G_blocks  = cell(1, nreal+1);
    Fcons = [];
    for j = 1:nreal
        rj = M.real_ranks(j);
        Dj = sdpvar(rj, rj, 'symmetric');
        Dq_blocks{j} = Dj; Dp_blocks{j} = Dj;
        Fcons = [Fcons, Dj >= 1e-8*eye(rj)]; %#ok<AGROW>
        if rj > 1
            G_blocks{j} = sdpvar(rj, rj, 'skew');
        else
            G_blocks{j} = zeros(1,1);
        end
    end
    dnl = sdpvar(1);
    Fcons = [Fcons, dnl >= 1e-8];
    Dq_blocks{nreal+1} = dnl*eye(nx+p.nu);
    Dp_blocks{nreal+1} = dnl*eye(nx);
    G_blocks{nreal+1}  = zeros(nx+p.nu, nx);
    Pi = [blkdiag(Dq_blocks{:}), blkdiag(G_blocks{:});
          blkdiag(G_blocks{:})', -blkdiag(Dp_blocks{:})];

    tau2 = sdpvar(1);
    T = [Acl, M.Bp, M.Bd];
    W = [Cqcl, zeros(nq, np), zeros(nq, nd);
         zeros(np, nx), eye(np), zeros(np, nd)];
    LHS = T'*P*T + blkdiag(-tau1*P, zeros(np), -tau2*eye(nd)) + W'*Pi*W;
    Fcons = [Fcons, tau2 >= 1e-9, LHS <= 0];

    sopts = sdpsettings('solver', 'sedumi', 'verbose', 0);
    diag_ = optimize(Fcons, tau2, sopts);
    if diag_.problem == 0 || diag_.problem == 4
        LHSv = value(LHS);
        tol = 1e-9*(1 + norm(LHSv));   % scale-aware acceptance
        if max(eig(LHSv)) <= tol && value(tau2) > 0
            tau2v(kk) = value(tau2);
        end
    end
end

inv.tau1 = tau1_grid;
inv.tau2 = tau2v;
inv.dbar_max_fun = @(alpha) max([sqrt((1 - tau1_grid).*alpha./tau2v), 0], [], 'omitnan');
inv.feasible = any(~isnan(tau2v));
end
