function [A, B] = cstr_jac_ct(x, u, theta, p) %#ok<INUSD>
%CSTR_JAC_CT Analytic continuous-time Jacobians of cstr_f w.r.t. (x,u).
gam = theta(1); UA = theta(2);
cA = x(1); T = x(2);
k   = p.k0 * exp(-gam / T);
kp  = k * gam / T^2;          % dk/dT
cU  = UA / p.VRC;
A = [ -(p.q/p.V) - k,        -kp*cA;
       p.nuH*k,               -(p.q/p.V) + p.nuH*kp*cA - cU ];
B = [ 0; cU ];
end
