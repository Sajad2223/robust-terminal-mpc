function E1_figure()
%E1_FIGURE Render the E1 figure from cached results (results/E1.mat):
%   left, N-step feasible regions over the constraint box; middle, zoom on
%   the OP350 neighborhood with the certified terminal sets at TRUE size;
%   right, certified area versus uncertainty level.
p = cstr_params();
bank = design_bank();
root = fileparts(fileparts(mfilename('fullpath')));
S = load(fullfile(root, 'results', 'E1.mat'));
B = load(fullfile(root, 'results', 'baselines_op350.mat'));
prop = bank.pairs{2}; unst = B.c;
cols = lines(4);

fig = figure('Visible', 'off', 'Position', [0 0 1400 420]);

subplot(1,3,1); hold on
h = gobjects(1,3);
for m = 1:3
    Fm = squeeze(S.FEAS(:,:,m))';
    [~, hc] = contour(S.cag, S.Tg, double(Fm), [0.5 0.5], ...
        'Color', cols(m,:), 'LineWidth', 1.4);
    h(m) = hc;
end
plot(prop.op.xe(1), prop.op.xe(2), 'k+', 'MarkerSize', 9, 'LineWidth', 1.2);
xlabel('c_A [mol/L]'); ylabel('T [K]');
title('N-step feasible regions (N = 100)');
legend(h, S.mnames, 'Location', 'southwest');

subplot(1,3,2); hold on
pts = ellipse_pts(prop.P, prop.alpha, prop.op.xe, p.Sx);
h1 = fill(pts(1,:), pts(2,:), cols(1,:), 'FaceAlpha', 0.35, 'EdgeColor', cols(1,:));
pts = ellipse_pts(unst.P, unst.alpha, unst.op.xe, p.Sx);
h2 = fill(pts(1,:), pts(2,:), cols(2,:), 'FaceAlpha', 0.35, 'EdgeColor', cols(2,:));
plot(prop.op.xe(1), prop.op.xe(2), 'k+', 'MarkerSize', 9, 'LineWidth', 1.2);
xlabel('c_A [mol/L]'); ylabel('T [K]');
title('certified terminal sets at OP350 (true size)');
legend([h1 h2], {'X_f proposed \mu', 'X_f unstructured'}, 'Location', 'southwest');
axis([prop.op.xe(1)+0.025*[-1 1], prop.op.xe(2)+5*[-1 1]]);

subplot(1,3,3); hold on
plot(S.rho_grid, S.areas(:,1), '-o', 'Color', cols(1,:), 'LineWidth', 1.5);
plot(S.rho_grid, S.areas(:,2), '-s', 'Color', cols(2,:), 'LineWidth', 1.5);
plot(S.rho_grid, S.areas(:,3), '-^', 'Color', cols(3,:), 'LineWidth', 1.5);
xlabel('uncertainty level \rho (multiples of nominal radii)');
ylabel('certified terminal-set area (scaled)');
legend({'proposed \mu', 'unstructured ball', 'LQR + ball'});
title('certified area vs uncertainty (K fixed per method)');
grid on
exportgraphics(fig, fullfile(root, 'plots', 'E1_sets_and_sweep.png'), 'Resolution', 160);
fprintf('E1 figure regenerated.\n');
end
