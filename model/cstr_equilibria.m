function eqs = cstr_equilibria(p, Tc, theta)
%CSTR_EQUILIBRIA All equilibria of the CT dynamics for fixed coolant temp Tc.
%   Eliminates cA via cA(T) = (q/V)cAf/((q/V)+k(T)) and scans the scalar
%   heat-balance residual g(T) over a temperature grid.
%   Returns struct array with fields xe, ue, Ac, eig.
if nargin < 3, theta = p.theta0; end
gam = theta(1); UA = theta(2); cAf = theta(3);
qV = p.q/p.V; cU = UA/p.VRC;

kfun  = @(T) p.k0*exp(-gam./T);
cAfun = @(T) qV*cAf./(qV + kfun(T));
g     = @(T) qV*(p.Tf - T) + p.nuH*kfun(T).*cAfun(T) + cU*(Tc - T);

Tgrid = 280:0.05:480;
gv = g(Tgrid);
idx = find(gv(1:end-1).*gv(2:end) < 0);
eqs = struct('xe', {}, 'ue', {}, 'Ac', {}, 'eig', {});
for ii = 1:numel(idx)
    Tstar = fzero(g, [Tgrid(idx(ii)), Tgrid(idx(ii)+1)]);
    xe = [cAfun(Tstar); Tstar];
    [Ac, ~] = cstr_jac_ct(xe, Tc, theta, p);
    eqs(end+1) = struct('xe', xe, 'ue', Tc, 'Ac', Ac, 'eig', eig(Ac)); %#ok<AGROW>
end
end
