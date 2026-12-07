function smoke_test()
%SMOKE_TEST Verify the full toolchain: YALMIP+SeDuMi SDP, CasADi NLP, musyn.

fprintf('=== 1. YALMIP + SeDuMi SDP ===\n');
P = sdpvar(2, 2);
A = [0.8 0.5; 0 0.9];
F = [P >= eye(2), A'*P*A - P <= -0.01*eye(2)];
opts = sdpsettings('solver', 'sedumi', 'verbose', 0);
diag_ = optimize(F, trace(P), opts);
assert(diag_.problem == 0, 'YALMIP/SeDuMi failed: %s', diag_.info);
fprintf('YALMIP+SeDuMi OK, trace(P) = %.4f\n', trace(value(P)));

fprintf('=== 2. CasADi NLP (IPOPT) ===\n');
import casadi.*
x = MX.sym('x', 2);
nlp = struct('x', x, 'f', (1-x(1))^2 + 100*(x(2)-x(1)^2)^2, 'g', x(1)+x(2));
solver = nlpsol('solver', 'ipopt', nlp, struct('ipopt', struct('print_level', 0), 'print_time', 0));
sol = solver('x0', [0;0], 'lbg', -10, 'ubg', 10);
xopt = full(sol.x);
assert(norm(xopt - [1;1]) < 1e-4, 'CasADi/IPOPT wrong answer');
fprintf('CasADi+IPOPT OK, x* = [%.4f %.4f]\n', xopt);

fprintf('=== 3. Discrete-time musyn with tunable static gain ===\n');
% Tiny uncertain DT plant: x+ = (a+delta)x + u, perf channel d->z=[x;0.3u]
Ts = 0.1;
delta = ureal('delta', 0, 'Range', [-0.15 0.15]);
a = 1.05 + delta;          % open-loop unstable, uncertain
% Generalized plant: inputs [d; u], outputs [z1; z2; xmeas]
Ag = ss([], [], [], zeros(0,0), Ts); %#ok<NASGU>
% Build with explicit state-space: x+ = a x + 1*d + 1*u
% z1 = x, z2 = 0.3u, y = x
Punc = ss(a, [1 1], [1; 0; 1], [0 0; 0 0.3; 0 0], Ts);
K = tunableGain('K', 1, 1);
CL0 = lft(Punc, K);
mopts = musynOptions('Display', 'off');
[CL, mu_ach, info] = musyn(CL0, mopts); %#ok<ASGLU>
fprintf('musyn OK, achieved robust performance mu = %.4f\n', mu_ach);
Kval = getBlockValue(CL, 'K');
fprintf('K = %.4f\n', Kval.D);

fprintf('=== 4. mussv constant-scaling mixed bound ===\n');
M = [0.5 0.2; -0.1 0.4];
% one real scalar block, one complex full 1x1
blk = [-1 0; 1 1];
[bnds, muinfo] = mussv(M, blk); %#ok<ASGLU>
fprintf('mussv OK, bounds = [%.4f %.4f]\n', bnds(1), bnds(2));

fprintf('ALL SMOKE TESTS PASSED\n');
end
