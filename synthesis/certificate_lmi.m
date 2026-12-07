function [P, cert] = certificate_lmi(M, K, p, opts)
%CERTIFICATE_LMI Constant-multiplier (D,G) certificate.
%
%   Finds P > 0, ISS gain gd = gamma_d^2 > 0, and structured constant
%   multipliers (D, G) such that, for the closed loop
%   x+ = (A + Bu K) x + Bp p + d, q = (Cq + Dqu K) x, p = Delta q,
%   for ALL Delta = blkdiag(delta_1 I_{r1}, ..., Delta_nl) with
%   delta_j(t) in [-1,1] (arbitrarily time-varying) and ||Delta_nl(t)|| <= 1:
%
%       V(x+) - V(x) <= -||z||^2 + gd*||d||^2,   V(x) = x' P x,
%       z = (Cz + Dzu K) x.
%
%   gd must be a variable: the (d,d) block reads Bd'P Bd - gd*I <= 0, so a
%   fixed gd = 1 would force P <= I, contradicting P >= Q + K'RK from the
%   decrease condition. gd is the squared ISS gain from the disturbance to
%   the terminal cost; it is minimized jointly with trace(P).
%
%   This is the discrete-time mixed-mu robust performance upper bound with
%   constant scalings, recycled as a dissipation LMI. The multiplier class:
%     real repeated-scalar block j: D_j = D_j' > 0 (r_j x r_j), G_j = -G_j'
%     LTV full block:               d_nl > 0 scalar, G = 0
%   For every admissible (q, p = Delta q): q'Dq q + 2 q'G p - p'Dp p >= 0.
%
%   Returns P (or [] if infeasible) and diagnostics in cert.

if nargin < 4, opts = struct(); end
if ~isfield(opts, 'epsm'), opts.epsm = 1e-7; end
if ~isfield(opts, 'verbose'), opts.verbose = 0; end
if ~isfield(opts, 'margin'), opts.margin = 0.01; end
if ~isfield(opts, 'Pfixed'), opts.Pfixed = []; end
% Pfixed: re-verify an existing P (multipliers and gd re-optimized, gd
% minimized). Used by the final verification pass so that the certified
% (P, alpha) geometry from the region bisection is preserved exactly.
% margin m strengthens the decrease to V+ - V <= -m V - ||z||^2 + gd||d||^2.
% Without it the region bisection drives the design to the feasibility edge
% where the certified contraction degenerates to the (tiny) stage-cost rate
% and the invariance certificate loses all bias tolerance.

nx = p.nx;
Acl  = M.A  + M.Bu*K;
Cqcl = M.Cq + M.Dqu*K;
Czcl = M.Cz + M.Dzu*K;
np = M.np; nq = M.nq; nd = M.nd;
nreal = numel(M.real_ranks);

% Multiplier variables
Dq_blocks = cell(1, nreal+1); Dp_blocks = cell(1, nreal+1);
G_blocks  = cell(1, nreal+1);
Fcons = [];
for j = 1:nreal
    rj = M.real_ranks(j);
    Dj = sdpvar(rj, rj, 'symmetric');
    Dq_blocks{j} = Dj; Dp_blocks{j} = Dj;
    Fcons = [Fcons, Dj >= 1e-8*eye(rj)]; %#ok<AGROW>
    if rj > 1
        Gj = sdpvar(rj, rj, 'skew');
        G_blocks{j} = Gj;
    else
        G_blocks{j} = zeros(1,1);
    end
end
dnl = sdpvar(1);
Fcons = [Fcons, dnl >= 1e-8];
Dq_blocks{nreal+1} = dnl*eye(nx+p.nu);     % q_nl has dim nx+nu
Dp_blocks{nreal+1} = dnl*eye(nx);          % p_nl has dim nx
G_blocks{nreal+1}  = zeros(nx+p.nu, nx);

Dq = blkdiag(Dq_blocks{:});
Dp = blkdiag(Dp_blocks{:});
G  = blkdiag(G_blocks{:});
Pi = [Dq, G; G', -Dp];

if isempty(opts.Pfixed)
    Pv = sdpvar(nx, nx, 'symmetric');
else
    Pv = opts.Pfixed;
end
gd = sdpvar(1);                     % squared ISS gain of the d channel

% zeta = [x; p; d]
T = [Acl, M.Bp, M.Bd];
W = [Cqcl, zeros(nq, np), zeros(nq, nd);
     zeros(np, nx), eye(np), zeros(np, nd)];
LHS = T'*Pv*T ...
    + blkdiag(-(1 - opts.margin)*Pv + Czcl'*Czcl, zeros(np), -gd*eye(nd)) ...
    + W'*Pi*W;

nzeta = nx + np + nd;
Fcons = [Fcons, gd >= 1e-6, LHS <= -opts.epsm*eye(nzeta)];
if isempty(opts.Pfixed)
    tmax = sdpvar(1);   % lambda_max(P) surrogate: keeps P well conditioned
    Fcons = [Fcons, Pv >= 1e-6*eye(nx), Pv <= tmax*eye(nx)];
    objective = tmax + gd;
else
    objective = gd;
end

sopts = sdpsettings('solver', 'sedumi', 'verbose', opts.verbose);
diag_ = optimize(Fcons, objective, sopts);

cert.problem = diag_.problem;
cert.info = diag_.info;
if diag_.problem ~= 0 && diag_.problem ~= 4
    P = [];
    return
end
if isempty(opts.Pfixed), P = value(Pv); else, P = opts.Pfixed; end
cert.gd = value(gd);
cert.D = value(Dq);
cert.G = value(G);
cert.dnl = value(dnl);
LHSv = value(LHS);
cert.lmi_eig_max = max(eig(LHSv));
% sanity: accept solver code 4 (numerical problems) only if LMI truly holds
% (scale-aware tolerance: the gd-minimization drives the LMI active)
if cert.lmi_eig_max > 1e-9*(1 + norm(LHSv)) || any(eig(P) <= 0)
    P = [];
end
end
