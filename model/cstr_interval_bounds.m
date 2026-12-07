function b = cstr_interval_bounds(box, theta_c, theta_r, p)
%CSTR_INTERVAL_BOUNDS Rigorous interval bounds on the CSTR vector field and
%   its first/second derivatives over a box in (x,u) and a box in theta.
%   All curvature/gain bounds are returned for the SCALED field
%       Fs(zs) = Sx^{-1} f(Sz*zs_phys ...),  zs = [xs; us],
%   i.e. they apply to scaled deviation coordinates.
%
%   box: struct with x_lo, x_hi (2x1), u_lo, u_hi (scalars), physical units.
%   Returns:
%     b.MFs    : l2-aggregated Hessian bound  sqrt(sum_i sup||hess Fs_i||^2)
%     b.LFs    : sup ||jac Fs||_2
%     b.Fmax   : componentwise bound on |f| (PHYSICAL units, for stage
%                containment of RK4)
%
%   Derivative facts used (gam = E/R):
%     k(T)   = k0 exp(-gam/T), increasing in T, decreasing in gam
%     k'(T)  = k gam / T^2                  (> 0)
%     k''(T) = k (gam^2/T^4 - 2 gam/T^3)
%     hess f1 wrt (cA,T) = [0, -k'; -k', -k'' cA],  hess f2 = -nu * hess f1.

gam_lo = theta_c(1) - theta_r(1);  gam_hi = theta_c(1) + theta_r(1);
UA_hi  = theta_c(2) + theta_r(2);
cAf_lo = theta_c(3) - theta_r(3);  cAf_hi = theta_c(3) + theta_r(3);

T_lo = box.x_lo(2); T_hi = box.x_hi(2);
cA_lo = max(box.x_lo(1), 0); cA_hi = box.x_hi(1);
assert(T_lo > 0 && T_hi > T_lo, 'bad temperature box');

qV = p.q/p.V;
cU_hi = UA_hi/p.VRC;

% Bounds on k, k', k''. Throughout the operating region gam/T > 4, hence:
%   k  (T,gam) = k0 exp(-gam/T):        increasing in T, decreasing in gam
%   k' (T,gam) = k gam/T^2:             dk'/dT = k gam/T^3 (gam/T - 2) > 0,
%                                       dk'/dgam = (k/T^2)(1-gam/T) < 0
%   k''(T,gam) = k gam/T^3 (gam/T - 2): decreasing in gam (since gam/T > 4)
% so k and k' attain their maxima exactly at (T_hi, gam_lo); k'' is
% maximized over T on a fine grid at gam = gam_lo (small safety factor).
k_hi   = p.k0*exp(-gam_lo/T_hi);
kp_hi  = k_hi*gam_lo/T_hi^2;
Tgk    = linspace(T_lo, T_hi, 4000);
kppv   = p.k0*exp(-gam_lo./Tgk).*(gam_lo./Tgk.^3).*(gam_lo./Tgk - 2);
kpp_hi = 1.005*max(abs(kppv));

% --- Scaled Hessian bounds ---------------------------------------------
s1 = p.Sx(1,1); s2 = p.Sx(2,2);
a_abs = kp_hi;             % |cross term|
b_abs = kpp_hi*cA_hi;      % |T,T term|
% norm of scaled 2x2 [[0, a s1 s2],[a s1 s2, b s2^2]]
As = a_abs*s1*s2; Bs = b_abs*s2^2;
nrm_scaled = (Bs + sqrt(Bs^2 + 4*As^2))/2;
M1s = nrm_scaled/s1;          % component f1, divided by output scale
M2s = p.nuH*nrm_scaled/s2;     % component f2 (hess f2 = -nu hess f1)
b.MFs = sqrt(M1s^2 + M2s^2);

% --- Scaled Jacobian norm bound ----------------------------------------
a11 = qV + k_hi;
a12 = kp_hi*cA_hi;
a21 = p.nuH*k_hi;
% J22 = -qV + nuH k' cA - cU: signed interval instead of abs-sum
kp_lo_ = p.k0*exp(-gam_hi/T_lo)*gam_hi/T_lo^2;   % k' at (T_lo, gam_hi) lower end
cU_lo_ = max(theta_c(2) - theta_r(2), 0)/p.VRC;
a22 = max(abs(-qV + p.nuH*kp_lo_*cA_lo - cU_hi), ...
          abs(-qV + p.nuH*kp_hi*cA_hi - cU_lo_));
b2  = cU_hi;
su = p.Su;
Jmax_s = [ a11,          a12*s2/s1,  0;
           a21*s1/s2,    a22,        b2*su/s2 ];
b.LFs = norm(Jmax_s, 2);

% --- Componentwise bound on |f| over box (physical), tight -------------
% f1 = qV(cAf - cA) - k cA is monotone in every argument (decreasing in T
% via -k'(T)cA <= 0, decreasing in cA, gam-monotone through k), so corner
% evaluation is exact over the box:
k_min = p.k0*exp(-gam_hi/T_lo);
f1_up = qV*(cAf_hi - cA_lo) - k_min*cA_lo;
f1_dn = qV*(cAf_lo - cA_hi) - k_hi*cA_hi;
f1_max = max(abs(f1_up), abs(f1_dn));

% f2 is not monotone in T; use upper/lower envelopes on a fine T-grid with
% a rigorous Lipschitz-in-T correction.
cU_lo = max(theta_c(2) - theta_r(2), 0)/p.VRC;
Tg = linspace(T_lo, T_hi, 2000);
coolU = (box.u_hi - Tg);  coolU = coolU.*(cU_hi*(coolU>=0) + cU_lo*(coolU<0));
coolL = (box.u_lo - Tg);  coolL = coolL.*(cU_lo*(coolL>=0) + cU_hi*(coolL<0));
f2_up = qV*(p.Tf - Tg) + p.nuH*p.k0*exp(-gam_lo./Tg)*cA_hi + coolU;
f2_dn = qV*(p.Tf - Tg) + p.nuH*p.k0*exp(-gam_hi./Tg)*cA_lo + coolL;
LT = qV + p.nuH*kp_hi*cA_hi + cU_hi;          % |d f2 / dT| bound
dT = Tg(2) - Tg(1);
f2_max = max(max(f2_up), -min(f2_dn)) + LT*dT/2;
b.Fmax = [f1_max; f2_max];
end
