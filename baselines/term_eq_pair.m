function pair = term_eq_pair(p, hyp)
%TERM_EQ_PAIR Baseline (d): terminal equality constraint x_N = x_e.
%   alpha = 0, V_f = 0. Interface-compatible pair struct.
op = cstr_op_at_T(p, hyp.Te, hyp.theta_c);
pair.name = [hyp.name '-termEq'];
pair.hyp = hyp; pair.op = op;
pair.K = zeros(p.nu, p.nx);
pair.P = eye(p.nx);
pair.alpha = 0;
pair.beta = 0;            % no terminal cost
pair.term_eq = true;
pair.dbar_e = bias_bound(op.xe, op.ue, hyp.theta_c, hyp.theta_r, p);
pair.dbar_max = 0;
pair.gamma_tot = NaN;
end
