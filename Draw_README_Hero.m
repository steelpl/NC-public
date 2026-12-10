function files = Draw_README_Hero(outDir)
%DRAW_README_HERO Header figure for README.md: what NC does, in four panels.
%   files = Draw_README_Hero(outDir) draws figures/README_hero.png (and a
%   vector PDF) from a small synthetic example:
%     1. four collocated products of one signal, no reference;
%     2. their covariance matrix Q, the only input NC needs;
%     3. the NC split of Q into a shared-signal part and an error part;
%     4. the estimated error level of each product and the WA weights.
%   Base MATLAB only. The numbers come from NC.m and WA.m on the synthetic
%   data; they illustrate the workflow and are not a validation result.

repoRoot = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outDir)
    outDir = fullfile(repoRoot, 'figures');
end
addpath(repoRoot, '-begin');

%% Synthetic collocated products (common scale, correlated errors)
rng(7);
n = 3000;
y = filter(1, [1 -0.97], randn(n,1));
y = (y - mean(y)) / std(y);                 % smooth shared signal
L = [0.30 0    0    0; ...
     0.10 0.55 0    0; ...
     0.05 0.15 0.85 0; ...
     0    0.10 0.20 0.45];                  % P2-P3 and P3-P4 errors correlate
X = y + randn(n,4)*L';
Q = cov(X);

[Ehat, thetaHat] = NC(Q);
S = thetaHat*thetaHat';                     % shared-signal part
errSD = sqrt(max(diag(Ehat), 0));
w = WA(Ehat);

%% Figure
names = {'P1','P2','P3','P4'};
col = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.49 0.18 0.56];
f = JoHFigureStyle('figure', 34, 9.6);
cmap = interp1([0 0.5 1], [1 1 1; 0.55 0.75 0.90; 0.03 0.25 0.55], linspace(0,1,256));
clim = [0 max(Q(:))];

% 1. Products
ax1 = axes(f, 'Position', [0.03 0.17 0.21 0.62]);
JoHFigureStyle('axes', ax1); grid(ax1, 'off'); hold(ax1, 'on');
idx = 1:160; gap = 3.2;
for k = 1:4
    plot(ax1, idx, X(idx,k) - (k-1)*gap, 'Color', col(k,:), 'LineWidth', 1);
    text(ax1, idx(1) - 4, -(k-1)*gap, names{k}, 'Color', col(k,:), ...
        'FontWeight', 'bold', 'FontSize', 12, 'HorizontalAlignment', 'right');
end
set(ax1, 'YTick', [], 'XTick', [], 'YColor', 'none', 'XLim', [idx(1) idx(end)], ...
    'YLim', [-(3*gap) - 2.6, 2.8]);
xlabel(ax1, 'Time');
stepTitle(f, [0.03 0.24], '1. Products of one signal', 'no reference truth');

% 2. Covariance
ax2 = axes(f, 'Position', [0.31 0.17 0.14 0.62]);
heat(ax2, Q, names, cmap, clim);
stepTitle(f, [0.31 0.45], '2. Covariance Q', 'the only input to NC');

% 3. Decomposition (same colour scale as Q, so the two parts add up to it)
ax3a = axes(f, 'Position', [0.52 0.17 0.14 0.62]);
heat(ax3a, S, names, cmap, clim);
title(ax3a, 'Shared signal \theta\theta^T', 'FontSize', 12);
ax3b = axes(f, 'Position', [0.69 0.17 0.14 0.62]);
heat(ax3b, Ehat, names, cmap, clim);
set(ax3b, 'YTickLabel', []);
title(ax3b, 'Errors \Sigma_e', 'FontSize', 12);
annotation(f, 'textbox', [0.662 0.42 0.026 0.12], 'String', '+', 'FontSize', 24, ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
stepTitle(f, [0.52 0.83], '3. NC splits Q', 'shared signal + errors');

% 4. Outputs
ax4 = axes(f, 'Position', [0.91 0.17 0.083 0.62]);
JoHFigureStyle('axes', ax4); hold(ax4, 'on');
for k = 1:4
    bar(ax4, k, errSD(k), 0.7, 'FaceColor', col(k,:), 'EdgeColor', 'none');
    text(ax4, k, errSD(k) + 0.03, sprintf('%.2f', w(k)), 'FontSize', 9, ...
        'Color', [0.3 0.3 0.3], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
set(ax4, 'XTick', 1:4, 'XTickLabel', names, 'XTickLabelRotation', 0, 'XLim', [0.25 4.75], ...
    'YLim', [0 max(errSD)*1.3], 'FontSize', 10);
ylabel(ax4, 'Error SD', 'FontSize', 11);
stepTitle(f, [0.87 0.998], '4. Error SD', 'and WA weight');

% Arrows between steps
arrow(f, [0.250 0.290]);
arrow(f, [0.460 0.500]);
arrow(f, [0.838 0.866]);

drawnow;
if ~isfolder(outDir), mkdir(outDir); end
files = {fullfile(outDir, 'README_hero.png'), fullfile(outDir, 'README_hero.pdf')};
exportgraphics(f, files{1}, 'Resolution', 200, 'BackgroundColor', 'white', 'Padding', 8);
exportgraphics(f, files{2}, 'ContentType', 'vector', 'BackgroundColor', 'white', 'Padding', 8);
close(f);
end

function heat(ax, M, names, cmap, clim)
imagesc(ax, M, clim); colormap(ax, cmap);
JoHFigureStyle('axes', ax); grid(ax, 'off');
axis(ax, 'image');
set(ax, 'XTick', 1:4, 'YTick', 1:4, 'XTickLabel', names, 'YTickLabel', names, ...
    'TickLength', [0 0], 'Box', 'on', 'XAxisLocation', 'bottom');
for i = 1:4
    for j = 1:4
        v = M(i,j);
        if abs(v) < 0.005, v = 0; end               % no "-0.00"
        if v > 0.62*clim(2), c = 'w'; else, c = [0.15 0.15 0.15]; end
        text(ax, j, i, sprintf('%.2f', v), 'HorizontalAlignment', 'center', ...
            'FontSize', 9, 'Color', c);
    end
end
end

function stepTitle(f, x, line1, line2)
annotation(f, 'textbox', [x(1) 0.84 x(2)-x(1) 0.15], 'String', {line1, line2}, ...
    'FontSize', 13, 'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'Interpreter', 'none');
end

function arrow(f, x)
annotation(f, 'arrow', x, [0.48 0.48], 'LineWidth', 1.6, 'HeadWidth', 9, ...
    'HeadLength', 9, 'Color', [0.35 0.35 0.35]);
end
