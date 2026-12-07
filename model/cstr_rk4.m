function xp = cstr_rk4(x, u, theta, p)
%CSTR_RK4 Discrete-time plant map: one explicit RK4 step of cstr_f over Ts.
%   This map DEFINES the discrete-time plant for the entire study.
%   Works with numeric and CasADi types.
h  = p.Ts;
k1 = cstr_f(x,            u, theta, p);
k2 = cstr_f(x + h/2*k1,   u, theta, p);
k3 = cstr_f(x + h/2*k2,   u, theta, p);
k4 = cstr_f(x + h*k3,     u, theta, p);
xp = x + h/6*(k1 + 2*k2 + 2*k3 + k4);
end
