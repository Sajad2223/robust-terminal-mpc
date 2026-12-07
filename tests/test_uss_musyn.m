function test_uss_musyn()
%TEST_USS_MUSYN De-risk: DT uss with ureal + ultidyn blocks, fixed-structure
%   musyn with tunableGain, block value extraction.
Ts = 0.01;
% representative dims: q = [r1(1); r2(2); r3(1); qnl(3)] = 7, p = [1;2;1; pnl(2)] = 6
nq = 7; np = 6; nx = 2; nu = 1; nd = 2; nz = 3;
rng(0);
A = [1.005 0.02; 0.01 1.02];   % mildly unstable, like OP2
Bu = [0.001; 0.05];
Bp = randn(nx, np)*0.05;
Cq = randn(nq, nx)*0.3;
Dqu = randn(nq, nu)*0.2;
Cz = [eye(2); zeros(1,2)];
Dzu = [0;0;sqrt(0.2)];
Bd = eye(2);

B = [Bp, Bd, Bu];
C = [Cq; Cz; eye(2)];
D = [zeros(nq,np), zeros(nq,nd), Dqu;
     zeros(nz,np), zeros(nz,nd), Dzu;
     zeros(2, np+nd+nu)];
M = ss(A, B, C, D, Ts);

d1 = ureal('dR1', 0, 'Range', [-1 1]);
d2 = ureal('dR2', 0, 'Range', [-1 1]);
d3 = ureal('dR3', 0, 'Range', [-1 1]);
Dnl = ultidyn('Dnl', [2 3], 'Bound', 1);
Delta = blkdiag(d1*eye(1), d2*eye(2), d3*eye(1), Dnl);
Punc = lft(Delta, M);
disp(Punc)

K = tunableGain('K', nu, nx);
K.Gain.Value = -[1 1];  % init
CL0 = lft(Punc, K);
mopts = musynOptions('Display', 'short', 'MixedMU', 'on', 'MaxIter', 6);
[CL, muval] = musyn(CL0, mopts);
fprintf('musyn mu = %.4f\n', muval);
Kv = getBlockValue(CL, 'K');
Kmat = Kv.D;
fprintf('K = [%.4f %.4f]\n', Kmat(1), Kmat(2));
assert(all(size(Kmat) == [1 2]));
fprintf('USS/MUSYN PIPELINE OK\n');
end
