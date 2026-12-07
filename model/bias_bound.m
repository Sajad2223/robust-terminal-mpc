function dbar = bias_bound(xe, ue, theta_c, theta_r, p)
%BIAS_BOUND Bound on the scaled equilibrium-offset bias
%   d_e(theta) = Sx^{-1} ( phi(xe, ue, theta) - xe ),
%   i.e. the constant disturbance induced by parameters theta differing from
%   the value at which (xe, ue) is an equilibrium. Dense-grid max + safety.
gl = linspace(-1, 1, 7);
[v1, v2, v3] = ndgrid(gl);
Dv = [v1(:), v2(:), v3(:)];
dmax = 0;
for ii = 1:size(Dv,1)
    th = theta_c + theta_r.*Dv(ii,:)';
    dmax = max(dmax, norm(p.Sx\(cstr_rk4(xe, ue, th, p) - xe)));
end
dbar = 1.1*dmax;
end
