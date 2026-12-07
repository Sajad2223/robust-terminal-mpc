function [Ad, Bd] = cstr_rk4_jac(x, u, theta, p)
%CSTR_RK4_JAC Exact Jacobians of the RK4 map cstr_rk4 w.r.t. (x,u),
%   by chain rule through the stages. No finite differences.
h  = p.Ts;
n  = p.nx;
I  = eye(n);

s1 = x;
k1 = cstr_f(s1, u, theta, p);
s2 = x + h/2*k1;
k2 = cstr_f(s2, u, theta, p);
s3 = x + h/2*k2;
s4 = x + h*cstr_f(s3, u, theta, p);

[F1x, F1u] = cstr_jac_ct(s1, u, theta, p);
[F2x, F2u] = cstr_jac_ct(s2, u, theta, p);
[F3x, F3u] = cstr_jac_ct(s3, u, theta, p);
[F4x, F4u] = cstr_jac_ct(s4, u, theta, p);

K1x = F1x;                  K1u = F1u;
S2x = I + h/2*K1x;          S2u = h/2*K1u;
K2x = F2x*S2x;              K2u = F2x*S2u + F2u;
S3x = I + h/2*K2x;          S3u = h/2*K2u;
K3x = F3x*S3x;              K3u = F3x*S3u + F3u;
S4x = I + h*K3x;            S4u = h*K3u;
K4x = F4x*S4x;              K4u = F4x*S4u + F4u;

Ad = I + h/6*(K1x + 2*K2x + 2*K3x + K4x);
Bd =     h/6*(K1u + 2*K2u + 2*K3u + K4u);
end
