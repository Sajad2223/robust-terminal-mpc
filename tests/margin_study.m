function margin_study()
%MARGIN_STUDY Tradeoff: decrease margin m vs certified bias tolerance
%   dbar_max and terminal set area, at OP350 (hardest OP). Uses skip_musyn
%   (LQR-blend candidates only) for speed; the musyn gain enters the real
%   bank design.
rng(3, 'twister');
p = cstr_params();
hyp = struct('Te', 350, 'theta_c', p.theta0, 'theta_r', p.theta_rad, ...
             'name', 'OP350');
for m = [0.01, 0.03, 0.06]
    pair = design_pair(p, hyp, struct('quiet', true, 'skip_musyn', true, ...
                                      'margin', m));
    area = pi*pair.alpha/sqrt(det(pair.P));
    fprintf('m=%.2f: area=%.4f dbar_max=%.5f bias=%.5f bias+noise=%.5f gd=%.0f tau2=[%s]\n', ...
        m, area, pair.dbar_max, pair.dbar_e, pair.dbar_e + p.wbar_s, ...
        pair.gd, sprintf('%.0f ', pair.invc.tau2));
end
end
