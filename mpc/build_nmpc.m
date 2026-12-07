function prob = build_nmpc(p, pair, N)
%BUILD_NMPC CasADi/IPOPT NMPC for one terminal pair: direct multiple
%   shooting, RK4 prediction model at the hypothesis center theta_c, stage
%   cost in scaled deviation coordinates, terminal cost beta*V_f and
%   terminal constraint x_N in X_f (or x_N = x_e for the terminal-equality
%   baseline).
import casadi.*

opti = casadi.Opti();
X = opti.variable(p.nx, N+1);
U = opti.variable(p.nu, N);
x0p = opti.parameter(p.nx, 1);

xe = pair.op.xe; ue = pair.op.ue;
theta = pair.hyp.theta_c;
Sxi = inv(p.Sx); Sui = 1/p.Su;

opti.subject_to(X(:,1) == x0p);
J = 0;
for k = 1:N
    opti.subject_to(X(:,k+1) == cstr_rk4(X(:,k), U(:,k), theta, p));
    opti.subject_to(p.x_lb <= X(:,k+1) <= p.x_ub);
    opti.subject_to(p.u_lb <= U(:,k) <= p.u_ub);
    xs = Sxi*(X(:,k) - xe);
    us = Sui*(U(:,k) - ue);
    J = J + xs'*p.Q*xs + us'*p.R*us;
end
xsN = Sxi*(X(:,N+1) - xe);
if isfield(pair, 'term_eq') && pair.term_eq
    opti.subject_to(X(:,N+1) == xe);
else
    opti.subject_to(xsN'*pair.P*xsN <= pair.alpha);
    J = J + pair.beta*(xsN'*pair.P*xsN);
end
opti.minimize(J);

popts = struct('print_time', false);
sopts = struct('print_level', 0, 'max_iter', 400, 'tol', 1e-8, ...
               'acceptable_tol', 1e-6, 'sb', 'yes');
opti.solver('ipopt', popts, sopts);

prob.opti = opti; prob.X = X; prob.U = U; prob.x0p = x0p;
prob.N = N; prob.pair = pair; prob.J = J;
prob.xe = xe; prob.ue = ue;
end
