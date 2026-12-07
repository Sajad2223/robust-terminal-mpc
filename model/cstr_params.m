function p = cstr_params()
%CSTR_PARAMS Parameters of the exothermic CSTR benchmark (Henson-Seborg
%   parameterization of the canonical 2-state CSTR used in quasi-infinite
%   horizon NMPC studies).
%
%   States: x = [cA; T]   (mol/L, K)
%   Input:  u = Tc        (K, coolant temperature)
%   Uncertain parameters: theta = [E/R; UA; cAf]
%
%   dcA/dt = (q/V)(cAf - cA) - k0*exp(-(E/R)/T)*cA
%   dT/dt  = (q/V)(Tf - T) + nu*k0*exp(-(E/R)/T)*cA + cU*(Tc - T)
%   with nu = (-dH)/(rho*cp), cU = UA/(V*rho*cp).

% Physical constants (nominal)
p.q    = 100;      % L/min
p.V    = 100;      % L
p.rho  = 1000;     % g/L
p.cp   = 0.239;    % J/(g K)
p.dH   = -5e4;     % J/mol
p.k0   = 7.2e10;   % 1/min
p.Tf   = 350;      % K
p.nuH  = (-p.dH)/(p.rho*p.cp);          % K L/mol = 209.205
p.VRC  = p.V*p.rho*p.cp;                % J/K (UA divides by this)

% Nominal uncertain parameter vector theta = [E/R; UA; cAf]
p.theta0    = [8750; 5e4; 1.0];
% Per-hypothesis uncertainty radii at nominal level (rho_unc = 1):
%   E/R +-0.1% (=> +-2.7% in the rate constant k at 350 K), UA +-5%,
%   cAf +-1%. These are the radii of ONE hypothesis box; the bank covers a
%   wider Theta with several boxes, with granularity set by the certified
%   bias tolerance dbar_max (see invariance_lmi). E1 sweeps multiples of
%   these radii until the certificates collapse.
p.theta_rad = [8.75; 2.5e3; 0.01];
p.ntheta    = 3;

% Discretization. Ts is chosen so that h*L_F << 1 on the certification
% regions (L_F = scaled Jacobian bound of the vector field); this keeps the
% analytic RK4 curvature bound tight (see rk4_remainder_gain).
p.Ts = 0.01;       % min (RK4 map DEFINES the discrete-time plant)

% Dimensions
p.nx = 2; p.nu = 1;

% Constraints (physical units)
p.x_lb = [0;   300];
p.x_ub = [1;   400];
p.u_lb = 270;
p.u_ub = 370;

% Scaling (deviation coordinates xs = Sx\(x - xe), us = Su\(u - ue))
p.Sx = diag([0.2, 20]);
p.Su = 20;

% MPC stage cost, defined in SCALED deviation coordinates:
%   ell = xs'*Q*xs + us'*R*us
% R is small: coolant moves are cheap, and the robust-decrease certificate
% at the unstable OP needs authority for aggressive feedback (large R makes
% the quadratic robust decrease infeasible under parametric uncertainty).
p.Q = diag([1, 1]);
p.R = 0.02;

% Process noise: additive on the discrete-time state update, physical units
%   x+ = phi(x,u,theta) + w,  |w_i| <= w_max(i)
p.w_max = [1e-4; 0.01];      % mol/L, K per step
% Scaled 2-norm bound on noise
p.wbar_s = norm(p.Sx \ p.w_max);
end
