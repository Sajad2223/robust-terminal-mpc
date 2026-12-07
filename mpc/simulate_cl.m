function log = simulate_cl(p, pairs, scen)
%SIMULATE_CL Closed-loop simulation of the NMPC with the terminal-pair bank
%   and the unfalsification supervisor.
%
%   pairs: cell array of pair structs (with .nmpc problem attached by caller
%          via build_nmpc, field 'prob').
%   scen: struct with fields
%     .Tsim       number of steps
%     .x_init     initial state (physical)
%     .theta_fun  @(k) true parameter vector at step k
%     .W          p.nx x Tsim noise realization (|W(i,:)| <= p.w_max(i))
%     .cmd        1 x Tsim commanded group id; pairs eligible at step k are
%                 those with pairs{i}.group == scen.cmd(k)
%     .groups     1 x M group id per pair
%     .mode       'unfalsified' | 'off' | 'oracle' | 'prederr'
%     .sigma0     initial active pair index
%     .eps_hyst   hysteresis margin on predicted cost (default 0.5)
%     .dwell      minimum steps between voluntary switches (default 25)
%     .L          invalidation window length (default 40)
%     .T_sup      supervisor period in steps (default 5)
%
%   log: states, inputs, sigma, falsified timeline, costs, solver stats.

M = numel(pairs);
def = struct('eps_hyst', 0.5, 'dwell', 25, 'L', 40, 'T_sup', 5);
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(scen, fn{k}), scen.(fn{k}) = def.(fn{k}); end
end

T = scen.Tsim;
x = scen.x_init;
sigma = scen.sigma0;
falsified = false(M, 1);
dwell_cnt = 0;
warm = cell(M, 1);

log.X = zeros(p.nx, T+1); log.X(:,1) = x;
log.U = zeros(p.nu, T);
log.sigma = zeros(1, T);
log.falsified = false(M, T);
log.feasible = false(1, T);
log.fallback = false(1, T);
log.J = nan(1, T);
log.t_solve = zeros(1, T);
log.iters = zeros(1, T);
log.ell = zeros(1, T);
log.viol = false(1, T);
log.switches = [];
log.reident = [];

buf = struct('X', [], 'U', [], 'Xp', []);

for k = 1:T
    elig = find(scen.groups == scen.cmd(k) & ~falsified');
    if isempty(elig)
        % safe fallback: all eligible hypotheses falsified; keep most
        % conservative (smallest terminal set) among the commanded group
        grp = find(scen.groups == scen.cmd(k));
        [~, ii] = min(cellfun(@(q) q.alpha, pairs(grp)));
        elig = grp(ii);
        log.fallback(k) = true;
    end

    % --- supervisor: falsification + selection --------------------------
    if mod(k-1, scen.T_sup) == 0 && size(buf.X, 2) >= scen.L
        Xw = buf.X(:, end-scen.L+1:end);
        Uw = buf.U(:, end-scen.L+1:end);
        Xpw = buf.Xp(:, end-scen.L+1:end);
        switch scen.mode
            case 'unfalsified'
                for i = find(~falsified')
                    falsified(i) = invalidation_lp(p, pairs{i}.hyp, Xw, Uw, Xpw);
                end
            case 'oracle'
                th = scen.theta_fun(k);
                for i = 1:M
                    nu = (th - pairs{i}.hyp.theta_c)./pairs{i}.hyp.theta_r;
                    falsified(i) = any(abs(nu) > 1 + 1e-9);
                end
            case 'prederr'
                % MASSC-style: switch to the model with dominant (2x
                % smaller) windowed prediction error, feasibility-gated,
                % respecting dwell; no invalidation, no cost hysteresis.
                if dwell_cnt >= scen.dwell && numel(elig) > 1
                    pe = inf(1, M);
                    for i = elig
                        e = 0;
                        for t = 1:size(Xw, 2)
                            e = e + norm(p.Sx\(Xpw(:,t) - ...
                                cstr_rk4(Xw(:,t), Uw(:,t), pairs{i}.hyp.theta_c, p)));
                        end
                        pe(i) = e;
                    end
                    [pebest, itgt] = min(pe);
                    if itgt ~= sigma && pebest <= 0.5*pe(sigma)
                        soltry = nmpc_solve(pairs{itgt}.prob, x, warm{itgt});
                        if soltry.feasible
                            log.switches(end+1,:) = [k, sigma, itgt]; %#ok<AGROW>
                            sigma = itgt; dwell_cnt = 0;
                        end
                    end
                end
            case 'off'
                % fixed pair, nothing to do
        end
        elig = find(scen.groups == scen.cmd(k) & ~falsified');
        if isempty(elig)
            % ALL hypotheses for the commanded group falsified: the
            % constant-theta assumption is provably violated. Safe fallback
            % (most conservative pair) + re-identification: clear the
            % group's flags so falsification restarts on fresh data.
            grp = find(scen.groups == scen.cmd(k));
            falsified(grp) = false;
            log.reident(end+1) = k; %#ok<AGROW>
            [~, ii] = min(cellfun(@(q) q.alpha, pairs(grp)));
            elig = grp(ii);
            log.fallback(k) = true;
        end
    end

    % --- mandatory switch if incumbent not eligible ----------------------
    need_switch = ~ismember(sigma, elig);
    % --- voluntary switch (hysteresis + dwell), supervisor ticks only ----
    voluntary = mod(k-1, scen.T_sup) == 0 && dwell_cnt >= scen.dwell && ...
                numel(elig) > 1 && ~strcmp(scen.mode, 'off');

    sol_inc = [];
    if ~need_switch
        sol_inc = nmpc_solve(pairs{sigma}.prob, x, warm{sigma});
        if ~sol_inc.feasible, need_switch = true; end
    end

    if need_switch || voluntary
        % evaluate candidates (feasibility-gated)
        Jc = inf(1, M); sols = cell(1, M);
        cand_set = elig;
        for i = cand_set
            if i == sigma && ~isempty(sol_inc)
                sols{i} = sol_inc;
            else
                sols{i} = nmpc_solve(pairs{i}.prob, x, warm{i});
            end
            if sols{i}.feasible, Jc(i) = sols{i}.J; end
        end
        [Jbest, ibest] = min(Jc);
        if need_switch
            if isfinite(Jbest)
                if ibest ~= sigma
                    log.switches(end+1,:) = [k, sigma, ibest]; %#ok<AGROW>
                    sigma = ibest; dwell_cnt = 0;
                end
                sol = sols{sigma};
            else
                % nothing feasible: terminal-controller fallback
                log.fallback(k) = true;
                sol = [];
            end
        else
            % voluntary: switch only on hysteresis improvement
            if isfinite(Jbest) && ibest ~= sigma && ...
                    ~isempty(sol_inc) && sol_inc.feasible && ...
                    Jbest <= sol_inc.J - scen.eps_hyst
                log.switches(end+1,:) = [k, sigma, ibest]; %#ok<AGROW>
                sigma = ibest; dwell_cnt = 0;
                sol = sols{sigma};
            else
                sol = sol_inc;
            end
        end
    else
        sol = sol_inc;
    end

    % --- control ----------------------------------------------------------
    pr = pairs{sigma};
    if ~isempty(sol) && sol.feasible
        u = sol.u0;
        log.feasible(k) = true;
        log.J(k) = sol.J;
        log.t_solve(k) = sol.t_wall;
        log.iters(k) = sol.iter;
        % shifted warm start
        warm{sigma} = struct('X', [sol.X(:,2:end), sol.X(:,end)], ...
                             'U', [sol.U(:,2:end), sol.U(:,end)]);
    else
        % terminal-controller fallback (saturated)
        xs = p.Sx\(x - pr.op.xe);
        u = min(max(pr.op.ue + p.Su*(pr.K*xs), p.u_lb), p.u_ub);
        log.fallback(k) = true;
    end

    % --- plant step (true theta + noise) ----------------------------------
    th_true = scen.theta_fun(k);
    xp = cstr_rk4(x, u, th_true, p) + scen.W(:,k);

    buf.X = [buf.X, x]; buf.U = [buf.U, u]; buf.Xp = [buf.Xp, xp];
    if size(buf.X, 2) > 200
        buf.X = buf.X(:, end-199:end); buf.U = buf.U(:, end-199:end);
        buf.Xp = buf.Xp(:, end-199:end);
    end

    xs = p.Sx\(x - pr.op.xe); us = (u - pr.op.ue)/p.Su;
    log.ell(k) = xs'*p.Q*xs + us'*p.R*us;
    log.viol(k) = any(x < p.x_lb - 1e-9) || any(x > p.x_ub + 1e-9);
    log.U(:,k) = u;
    log.sigma(k) = sigma;
    log.falsified(:,k) = falsified;
    log.X(:,k+1) = xp;
    x = xp;
    dwell_cnt = dwell_cnt + 1;
end
end
