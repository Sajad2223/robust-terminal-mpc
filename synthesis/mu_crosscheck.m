function [mu_peak, wgrid, mubnds] = mu_crosscheck(M, K, p, gd, nw)
%MU_CROSSCHECK Frequency-gridded mixed-mu robust performance bound of the
%   certified closed loop, with the SAME 1/gamma_d-weighted disturbance
%   channel as the certificate (gd = gamma_d^2). Per-frequency scalings are
%   a LOWER requirement than the constant-multiplier LMI: per-frequency
%   mu < 1 is necessary for the constant-(D,G) certificate to exist.
%   Reported for the conservatism discussion.
if nargin < 5, nw = 120; end
Acl  = M.A  + M.Bu*K;
Cqcl = M.Cq + M.Dqu*K;
Czcl = M.Cz + M.Dzu*K;
sys = ss(Acl, [M.Bp, M.Bd/sqrt(gd)], [Cqcl; Czcl], 0, p.Ts);

wgrid = logspace(-2, log10(pi/p.Ts*0.999), nw);
H = freqresp(sys, wgrid);

blk = [];
for j = 1:numel(M.real_ranks)
    blk = [blk; -M.real_ranks(j), 0]; %#ok<AGROW>
end
blk = [blk; p.nx, p.nx+p.nu];   % LTV remainder block (treated complex here)
blk = [blk; M.nd, M.nz];        % performance block

mubnds = zeros(numel(wgrid), 2);
for k = 1:numel(wgrid)
    b = mussv(H(:,:,k), blk, 's');
    mubnds(k,:) = [b(1), b(2)];
end
mu_peak = max(mubnds(:,1));
end
