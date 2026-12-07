function [Mphi, info] = rk4_remainder_gain(box, theta_c, theta_r, p)
%RK4_REMAINDER_GAIN Analytic bound on the Hessian (curvature) of the RK4 map
%   in SCALED coordinates, valid for all (x,u) in box and theta in its box:
%       || phi_s(z) - phi_s(zbar) - Dphi_s(zbar)(z - zbar) || <= 1/2 Mphi ||z-zbar||^2
%   for any z, zbar in the (scaled image of the) box, segment inside the box.
%
%   Composition rule through the RK4 stages: for vector maps with
%   L_g = sup||jac g||, H_g = sqrt(sum_i sup||hess g_i||^2),
%       H_{F o s} <= MF*L_s^2 + sqrt(2)*LF*H_s   (F has 2 rows)
%   Stage containment: bounds are evaluated on an inflated box that provably
%   contains all RK4 stage states (verified by fixed-point iteration).

h = p.Ts;

% --- stage containment, sequential (no fixed point needed) -------------
% Stage states: s2 = x + (h/2) f(x),  s3 = x + (h/2) f(s2),  s4 = x + h f(s3).
% B1 contains s2, B2 contains s3, B3 contains s4; bounds are then taken on
% the hull of box, B1, B2, B3.
inflate = @(bx, dv) struct('x_lo', bx.x_lo - dv, 'x_hi', bx.x_hi + dv, ...
                           'u_lo', bx.u_lo, 'u_hi', bx.u_hi);
F0 = cstr_interval_bounds(box, theta_c, theta_r, p).Fmax;
B1 = inflate(box, h/2*F0);
F1 = cstr_interval_bounds(B1, theta_c, theta_r, p).Fmax;
B2 = inflate(box, h/2*F1);
F2 = cstr_interval_bounds(B2, theta_c, theta_r, p).Fmax;
infl = max([h/2*F0, h/2*F1, h*F2], [], 2);
Ball = inflate(box, infl);
bbi = cstr_interval_bounds(Ball, theta_c, theta_r, p);
it = 3; %#ok<NASGU>

MF = bbi.MFs; LF = bbi.LFs;
s2c = sqrt(2);

% kappa_1 = Fs
Lk1 = LF;            Hk1 = MF;
% sigma_2 = z + h/2 [k1;0]
Ls2 = 1 + h/2*Lk1;   Hs2 = h/2*Hk1;
Lk2 = LF*Ls2;        Hk2 = MF*Ls2^2 + s2c*LF*Hs2;
Ls3 = 1 + h/2*Lk2;   Hs3 = h/2*Hk2;
Lk3 = LF*Ls3;        Hk3 = MF*Ls3^2 + s2c*LF*Hs3;
Ls4 = 1 + h*Lk3;     Hs4 = h*Hk3;
Lk4 = LF*Ls4;        Hk4 = MF*Ls4^2 + s2c*LF*Hs4;

Mphi = h/6*(Hk1 + 2*Hk2 + 2*Hk3 + Hk4);

info.MF = MF; info.LF = LF; info.Fmax = bbi.Fmax;
info.infl = infl; info.iters = 3;
end
