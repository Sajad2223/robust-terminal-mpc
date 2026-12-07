function [K, mu_syn, info] = synth_musyn(M, p, Kinit, opts)
%SYNTH_MUSYN Mixed mu-synthesis of a static state-feedback gain for the LFT
%   model M (see build_lft), with the stage cost as robust performance
%   channel d -> z. Fixed-structure musyn with a tunableGain.
%
%   Returns the gain K (1 x nx, scaled coordinates) and the achieved robust
%   performance level mu_syn.
if nargin < 4, opts = struct(); end
if ~isfield(opts, 'display'), opts.display = 'off'; end
if ~isfield(opts, 'maxiter'), opts.maxiter = 10; end
if ~isfield(opts, 'mixedmu'), opts.mixedmu = 'on'; end
if ~isfield(opts, 'wd'), opts.wd = 1; end
% wd: input weight of the performance channel, wd ~ 1/gamma_d. With it the
% synthesis target mu < 1 matches the certificate's weighted robust
% performance test (the certificate solves for gd = gamma_d^2).

nx = p.nx; nu = p.nu;
B = [M.Bp, opts.wd*M.Bd, M.Bu];
C = [M.Cq; M.Cz; eye(nx)];
D = [zeros(M.nq, M.np), zeros(M.nq, M.nd), M.Dqu;
     zeros(M.nz, M.np), zeros(M.nz, M.nd), M.Dzu;
     zeros(nx, M.np + M.nd + nu)];
Msys = ss(M.A, B, C, D, p.Ts);

% Uncertainty block
blks = {};
for j = 1:numel(M.real_ranks)
    dj = ureal(sprintf('dR%d', j), 0, 'Range', [-1 1]);
    blks{end+1} = dj*eye(M.real_ranks(j)); %#ok<AGROW>
end
blks{end+1} = ultidyn('Dnl', [nx, nx+nu], 'Bound', 1);
Delta = blkdiag(blks{:});
Punc = lft(Delta, Msys);

Ktun = tunableGain('K', nu, nx);
if nargin >= 3 && ~isempty(Kinit)
    Ktun.Gain.Value = Kinit;
end
CL0 = lft(Punc, Ktun);
mopts = musynOptions('Display', opts.display, 'MixedMU', opts.mixedmu, ...
                     'MaxIter', opts.maxiter);
[CL, mu_syn, syninfo] = musyn(CL0, mopts);
Kv = getBlockValue(CL, 'K');
K = Kv.D;
info.mu_syn = mu_syn;
info.syninfo = syninfo;
end
