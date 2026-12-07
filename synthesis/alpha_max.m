function [alpha, caps] = alpha_max(P, K, op, p, P_E, rhoE)
%ALPHA_MAX Largest terminal level alpha such that X_f = {x: x'Px <= alpha}
%   (scaled deviation coordinates) satisfies
%     - state constraint admissibility  X_f subset X
%     - input admissibility             K X_f subset U
%     - containment in validity region  X_f subset E = {x: x'P_E x <= rhoE}
%   Each cap is closed-form: max_{x'Px<=a} h'x = sqrt(a h'P^{-1}h).
Pinv = inv(P);
caps = struct();

% state caps (component i, both sides)
cs = inf(2, p.nx);
for i = 1:p.nx
    hw_hi = (p.x_ub(i) - op.xe(i))/p.Sx(i,i);
    hw_lo = (op.xe(i) - p.x_lb(i))/p.Sx(i,i);
    assert(hw_hi > 0 && hw_lo > 0, 'OP not strictly inside state constraints');
    cs(1,i) = hw_hi^2 / Pinv(i,i);
    cs(2,i) = hw_lo^2 / Pinv(i,i);
end
caps.state = min(cs(:));

% input caps
hw_u_hi = (p.u_ub - op.ue)/p.Su;
hw_u_lo = (op.ue - p.u_lb)/p.Su;
assert(hw_u_hi > 0 && hw_u_lo > 0, 'OP input not strictly inside U');
caps.input = min(hw_u_hi, hw_u_lo)^2 / (K*Pinv*K');

% containment in validity region E
lamE = max(eig(Pinv*P_E));      % = lambda_max(P^{-1/2} P_E P^{-1/2})
caps.regionE = rhoE / lamE;

alpha = min([caps.state, caps.input, caps.regionE]);
caps.binding = 'state';
if alpha == caps.input,   caps.binding = 'input';   end
if alpha == caps.regionE, caps.binding = 'regionE'; end
end
