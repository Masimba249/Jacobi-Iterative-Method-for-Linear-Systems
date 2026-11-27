% MAIN  Runs the worked examples for the Jacobi iterative method paper
%       and saves every result figure into the figures/ folder.
clc; clear; close all;
set(groot, 'defaultFigureVisible', 'off');
figDir = fullfile(fileparts(mfilename('fullpath')), 'figures');
if ~isfolder(figDir), mkdir(figDir); end
setappdata(groot, 'figDir', figDir);

%% Example 1: 3x3 diagonally dominant system
A1 = [4 -1 1; 4 -8 1; -2 1 5];
b1 = [7; -21; 15];
[x1, k1, err1, X1] = jacobi(A1, b1, [1; 2; 2], 1e-6, 100);
r1 = report('Example 1', A1, b1, x1, k1);

%% Example 2: 2x2 system
A2 = [5 2; 1 4];
b2 = [12; 6];
[x2, k2, err2, X2] = jacobi(A2, b2, [0; 0]);
r2 = report('Example 2', A2, b2, x2, k2);

%% Example 3a: original order (not diagonally dominant, diverges)
A3a = [1 2; 3 1];
b3a = [5; 5];
warning('off', 'all');
[x3a, k3a, err3a, X3a] = jacobi(A3a, b3a, [0; 0], 1e-6, 10);
warning('on', 'all');
r3a = report('Example 3a (original order)', A3a, b3a, x3a, k3a);

%% Example 3b: rows swapped (diagonally dominant, converges)
A3b = [3 1; 1 2];
b3b = [5; 5];
[x3b, k3b, err3b, X3b] = jacobi(A3b, b3b, [0; 0]);
r3b = report('Example 3b (rows swapped)', A3b, b3b, x3b, k3b);

%% Figure 1: convergence of all convergent examples
f = figure('Position', [100 100 800 550]);
semilogy(1:numel(err1), err1, 'o-', ...
         1:numel(err2), err2, 's-', ...
         1:numel(err3b), err3b, '^-', 'LineWidth', 1.2);
hold on; yline(1e-6, 'k--', 'tol = 10^{-6}', 'LabelHorizontalAlignment', 'left');
grid on;
xlabel('Iteration k');
ylabel('||x^{(k+1)} - x^{(k)}||_\infty');
legend('Example 1', 'Example 2', 'Example 3b', 'Location', 'northeast');
title('Convergence of the Jacobi method');
save_fig(f, 'convergence_all');

%% Figures 2-4: iterates approaching the exact solution
plot_iterates(X1, A1 \ b1, 'Example 1: Jacobi iterates', 'example1_iterates');
plot_iterates(X2, A2 \ b2, 'Example 2: Jacobi iterates', 'example2_iterates');
plot_iterates(X3b, A3b \ b3b, 'Example 3b (rows swapped): Jacobi iterates', 'example3b_iterates');

%% Figure 5: divergence (3a) vs convergence (3b)
xs3 = A3a \ b3a;
e3a = vecnorm(X3a - xs3, inf, 1);
e3b = vecnorm(X3b - xs3, inf, 1);
f = figure('Position', [100 100 800 550]);
semilogy(0:numel(e3a)-1, e3a, 'rx-', 0:numel(e3b)-1, e3b, 'b^-', 'LineWidth', 1.2);
grid on;
xlabel('Iteration k');
ylabel('True error ||x^{(k)} - x^*||_\infty');
legend(sprintf('3a original order (\\rho = %.3f, diverges)', r3a.rho), ...
       sprintf('3b rows swapped (\\rho = %.3f, converges)', r3b.rho), ...
       'Location', 'northeast');
title('Example 3: effect of reordering the equations');
save_fig(f, 'example3_divergence_vs_convergence');

%% Figure 6: spectral radius vs iterations
R = [r1, r2, r3a, r3b];
names = {'Ex 1', 'Ex 2', 'Ex 3a', 'Ex 3b'};
f = figure('Position', [100 100 1000 450]);
subplot(1, 2, 1);
bar([R.rho], 'FaceColor', [0.2 0.45 0.75]);
hold on; yline(1, 'r--', '\rho = 1 (convergence limit)', 'LineWidth', 1.2, ...
      'LabelHorizontalAlignment', 'left');
set(gca, 'XTickLabel', names); ylabel('\rho(T_J)'); grid on;
title('Spectral radius of the iteration matrix');
subplot(1, 2, 2);
its = [R.k]; its(3) = NaN;            % 3a never converges
bar(its, 'FaceColor', [0.3 0.65 0.35]);
set(gca, 'XTickLabel', names); ylabel('Iterations to tol = 10^{-6}'); grid on;
ylim([0 max(its) + 3]);
text(1:4, its + 0.3, arrayfun(@num2str, its, 'UniformOutput', false), ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
text(3, 1, 'diverges', 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', 'bottom', 'Color', 'r', 'FontWeight', 'bold');
title('Iterations needed to converge');
save_fig(f, 'spectral_radius_vs_iterations');

%% Figure 7: Example 1 iteration table
rows = [0:size(X1, 2) - 1; X1; [NaN, err1']]';
show = [1:6, size(rows, 1)];          % first 5 iterations and the last one
cells = arrayfun(@(v) sprintf('%.6f', v), rows(show, 2:4), 'UniformOutput', false);
errs  = arrayfun(@(v) sprintf('%.2e', v), rows(show, 5), 'UniformOutput', false);
errs{1} = '-';
T = [arrayfun(@num2str, rows(show, 1), 'UniformOutput', false), cells, errs];
T = [T(1:end-1, :); {'...', '...', '...', '...', '...'}; T(end, :)];
draw_table({'k', 'x_1', 'x_2', 'x_3', '||\Deltax||_\infty'}, T, ...
           'Example 1: Jacobi iterations from x^{(0)} = (1, 2, 2)', 'example1_table');

%% Figure 8: summary table of all examples
fmtx = @(x) ['(' strjoin(arrayfun(@(v) sprintf('%.4g', v), x', 'UniformOutput', false), ', ') ')'];
S = {
  'Ex 1',  fmtx(x1),  fmtx(A1\b1),   num2str(k1),  sprintf('%.4f', r1.rho),  sprintf('%.2e', r1.err),  'Converges';
  'Ex 2',  fmtx(x2),  fmtx(A2\b2),   num2str(k2),  sprintf('%.4f', r2.rho),  sprintf('%.2e', r2.err),  'Converges';
  'Ex 3a', fmtx(x3a), fmtx(A3a\b3a), '10 (max)',   sprintf('%.4f', r3a.rho), sprintf('%.2e', r3a.err), 'Diverges';
  'Ex 3b', fmtx(x3b), fmtx(A3b\b3b), num2str(k3b), sprintf('%.4f', r3b.rho), sprintf('%.2e', r3b.err), 'Converges'};
draw_table({'Example', 'Jacobi x', 'Exact x', 'Iterations', '\rho(T_J)', '||x - x^*||_\infty', 'Result'}, ...
           S, 'Summary of results', 'results_summary_table');

fprintf('Figures saved to the figures/ folder.\n');

%% ---------------- Helper functions ----------------
function r = report(name, A, b, x, k)
    D = diag(diag(A));
    T = -D \ (A - D);                  % Jacobi iteration matrix
    xs = A \ b;                        % exact solution
    r.k = k;
    r.rho = max(abs(eig(T)));
    r.err = norm(x - xs, inf);
    fprintf('%s\n', name);
    fprintf('  Jacobi x      = [%s]\n', num2str(x', '%16.6f'));
    fprintf('  Exact  x      = [%s]\n', num2str(xs', '%16.6f'));
    fprintf('  Iterations    = %d\n', k);
    fprintf('  rho(T)        = %.4f\n', r.rho);
    fprintf('  ||x - x*||inf = %.2e\n\n', r.err);
end

function plot_iterates(X, xs, ttl, fname)
    f = figure('Position', [100 100 800 550]);
    k = 0:size(X, 2) - 1;
    colors = lines(size(X, 1));
    hold on;
    for i = 1:size(X, 1)
        plot(k, X(i, :), 'o-', 'Color', colors(i, :), 'LineWidth', 1.2, ...
             'DisplayName', sprintf('x_%d', i));
        yline(xs(i), '--', sprintf('x_%d^* = %g', i, xs(i)), 'Color', colors(i, :), ...
              'HandleVisibility', 'off', 'LabelHorizontalAlignment', 'right');
    end
    grid on; box on;
    lo = min([X(:); xs]); hi = max([X(:); xs]); pad = 0.1 * (hi - lo);
    ylim([lo - pad, hi + pad]);
    xlabel('Iteration k'); ylabel('Value of x_i^{(k)}');
    legend('Location', 'east');
    title(ttl);
    save_fig(f, fname);
end

function draw_table(header, data, ttl, fname)
    [nr, nc] = size(data);
    f = figure('Position', [100 100 max(700, 140 * nc) 60 + 32 * (nr + 2)], 'Color', 'w');
    ax = axes(f, 'Position', [0 0 1 1]); axis(ax, 'off');
    xlim(ax, [0 nc]); ylim(ax, [0 nr + 2]);
    hold(ax, 'on');
    text(ax, nc / 2, nr + 1.5, ttl, 'HorizontalAlignment', 'center', ...
         'FontWeight', 'bold', 'FontSize', 12);
    fill(ax, [0 nc nc 0], [nr nr nr + 1 nr + 1], [0.2 0.45 0.75], 'EdgeColor', 'none');
    for j = 1:nc
        text(ax, j - 0.5, nr + 0.5, header{j}, 'HorizontalAlignment', 'center', ...
             'Color', 'w', 'FontWeight', 'bold', 'FontSize', 10);
    end
    for i = 1:nr
        y = nr - i;
        if mod(i, 2) == 0
            fill(ax, [0 nc nc 0], [y y y + 1 y + 1], [0.93 0.95 0.98], 'EdgeColor', 'none');
        end
        for j = 1:nc
            text(ax, j - 0.5, y + 0.5, data{i, j}, 'HorizontalAlignment', 'center', ...
                 'FontSize', 10, 'Interpreter', 'none');
        end
    end
    plot(ax, [0 nc], [0 0], 'k-', [0 nc], [nr + 1 nr + 1], 'k-');
    save_fig(f, fname);
end

function save_fig(f, fname)
    exportgraphics(f, fullfile(getappdata(groot, 'figDir'), [fname '.png']), 'Resolution', 150);
    close(f);
end
