%% Example_NC.m -- quick start for N-Tuple Collocation (NC)
% Estimates the error covariance of four collocated products from their
% covariance matrix alone, then merges the products with covariance-based
% weighted averaging (WA). Runs in a few seconds with base MATLAB only
% (no toolbox), locally or in MATLAB Online.
%
% The synthetic data are used only to build the example: NC itself uses
% the covariance matrix Q = cov(X), not the latent signal.
%
% Reference:
%   Pham, H.T. & Kim, S. (2027). N-Tuple Collocation for Reference-Free
%   Uncertainty Estimation from Multi-Source Hydrological Data: Beyond
%   Triple Collocation and Three-Cornered Hat. Journal of Hydrology, 682,
%   136749. https://doi.org/10.1016/j.jhydrol.2026.136749

repoRoot = fileparts(mfilename('fullpath'));
if isempty(repoRoot), repoRoot = pwd; end
addpath(repoRoot, '-begin');

%% 1. Synthetic collocated products (4 products, 2000 samples)
rng(123);
n = 2000;
y = randn(n,1);                 % latent signal, known only in this example
a = [0.8; 1.0; 1.2; 1.1];       % product gains
L = [0.6 0   0   0; ...
     0.2 0.7 0   0; ...
     0.1 0.2 0.5 0; ...
     0   0.1 0.2 0.8];
errors = randn(n,4)*L';         % correlated errors; covariance is L*L'
X = y*a' + errors;              % 2000 observations x 4 products
Q = cov(X);

%% 2. NC error covariance from Q only
[Ehat, thetaHat, rho2Hat, info] = NC(Q);
errorSD = sqrt(max(diag(Ehat),0));      % guard against roundoff near zero
trueSD  = sqrt(diag(L*L'));             % generating values, for reference only
disp(table((1:4)', errorSD, trueSD, rho2Hat, ...
    'VariableNames', {'Product','EstimatedErrorSD','GeneratingErrorSD','EstimatedSignalR2'}));
fprintf('Residual PSD feasible: %d; decomposition error: %.3g\n', ...
    info.feasiblePSD, info.decompositionRelativeError);
fprintf(['Note: the covariance alone does not uniquely determine the ', ...
    'signal/error allocation,\nso the estimates need not equal the generating values.\n\n']);

%% 3. Weighted averaging with the NC error covariance
% WA needs products on a common unbiased signal scale. The gains are known
% in this toy example, so the products are calibrated with them first.
Xcal = X ./ a';
[Ecal, ~, ~, ncInfo] = NC(cov(Xcal));
[weights, waInfo] = WA(Ecal);
merged = Xcal*weights;
fprintf('WA weights (sum = %.3f): %s\n', sum(weights), mat2str(weights', 3));
mseProducts = mean((Xcal - y).^2, 1);
mseMerged   = mean((merged - y).^2);
fprintf('MSE vs latent signal: products %s, merged %.3f\n\n', ...
    mat2str(mseProducts, 3), mseMerged);

%% 4. Figure
fig = figure('Color', 'w', 'Name', 'NC quick start');
tiledlayout(fig, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

ax1 = nexttile;
bar(ax1, [errorSD trueSD]);
xlabel(ax1, 'Product'); ylabel(ax1, 'Error SD');
legend(ax1, {'NC estimate', 'Generating value'}, 'Location', 'northwest');
title(ax1, '(a) Error SD from Q only');
grid(ax1, 'on');

ax2 = nexttile;
bar(ax2, [mseProducts mseMerged]);
set(ax2, 'XTick', 1:5, 'XTickLabel', {'P1','P2','P3','P4','WA'});
ylabel(ax2, 'MSE vs latent signal');
title(ax2, '(b) Calibrated products and NC-WA merge');
grid(ax2, 'on');
