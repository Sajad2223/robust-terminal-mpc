function op = cstr_op_at_T(p, Te, theta)
%CSTR_OP_AT_T Closed-form equilibrium (xe, ue) for a target reactor temp Te.
%   From f1 = 0: cAe = (q/V)cAf / ((q/V) + k(Te)).
%   From f2 = 0: Tc  = Te - [ (q/V)(Tf-Te) + nu k cAe ] / cU.
if nargin < 3, theta = p.theta0; end
gam = theta(1); UA = theta(2); cAf = theta(3);
qV = p.q/p.V; cU = UA/p.VRC;
k   = p.k0*exp(-gam/Te);
cAe = qV*cAf/(qV + k);
Tce = Te - (qV*(p.Tf - Te) + p.nuH*k*cAe)/cU;
op.xe = [cAe; Te];
op.ue = Tce;
[op.Ac, op.Bc] = cstr_jac_ct(op.xe, op.ue, theta, p);
op.eig_ct = eig(op.Ac);
% Exact discrete-time Jacobians of the RK4 map at the OP
[op.Ad, op.Bd] = cstr_rk4_jac(op.xe, op.ue, theta, p);
op.eig_dt = eig(op.Ad);
end
