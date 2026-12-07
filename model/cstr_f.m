function dx = cstr_f(x, u, theta, p)
%CSTR_F Continuous-time CSTR vector field. Works with numeric and CasADi types.
%   x = [cA; T], u = Tc, theta = [E/R; UA; cAf]
gam = theta(1); UA = theta(2); cAf = theta(3);
cA = x(1); T = x(2);
k  = p.k0 * exp(-gam / T);
cU = UA / p.VRC;
dx = [ (p.q/p.V)*(cAf - cA) - k*cA;
       (p.q/p.V)*(p.Tf - T) + p.nuH*k*cA + cU*(u - T) ];
end
