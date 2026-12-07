function out = nmpc_solve(prob, x0, warm)
%NMPC_SOLVE Solve the NMPC at state x0. warm (optional): struct with X, U
%   from a previous solution (shifted internally by the caller if desired).
%   out: u0, J, feasible, X, U, status, t_wall.
opti = prob.opti;
opti.set_value(prob.x0p, x0);
if nargin >= 3 && ~isempty(warm)
    opti.set_initial(prob.X, warm.X);
    opti.set_initial(prob.U, warm.U);
else
    Xi = x0 + (prob.xe - x0)*linspace(0, 1, prob.N+1);
    opti.set_initial(prob.X, Xi);
    opti.set_initial(prob.U, repmat(prob.ue, 1, prob.N));
end
t0 = tic;
try
    sol = opti.solve();
    st = opti.stats();
    out.feasible = any(strcmp(st.return_status, ...
        {'Solve_Succeeded', 'Solved_To_Acceptable_Level'}));
    out.X = sol.value(prob.X);
    out.U = sol.value(prob.U);
    out.J = sol.value(prob.J);
    out.status = st.return_status;
    out.iter = st.iter_count;
catch
    st = opti.stats();
    out.feasible = false;
    out.X = opti.debug.value(prob.X);
    out.U = opti.debug.value(prob.U);
    out.J = inf;
    out.status = st.return_status;
    out.iter = st.iter_count;
end
out.u0 = out.U(:,1);
out.t_wall = toc(t0);
end
