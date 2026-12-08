function hg = boxplot_base(ax, data, group, width)
%BOXPLOT_BASE Traditional box plot drawn with base MATLAB line objects.
%   hg = boxplot_base(ax, data, group, width) draws one box for each
%   distinct value of the numeric vector GROUP, centred at that value, as
%   used by Sim_WA_Comparison.m when the Statistics and Machine Learning
%   Toolbox function boxplot is not available.
%
%   The geometry follows the traditional box plot used by
%   boxplot(ax,data,group,'Symbol','','Widths',width,'Positions',unique(group)):
%     - box from the 25th to the 75th percentile (prctile), median line;
%     - whiskers (dashed) to the most extreme data within 1.5 times the
%       interquartile range from the box (adjacent values);
%     - adjacent-value lines half the box width; outliers are not drawn.
%   The line objects carry the same Tag values ('Upper Whisker',
%   'Lower Whisker', 'Upper Adjacent Value', 'Lower Adjacent Value', 'Box',
%   'Median', 'Outliers') inside an hggroup tagged 'boxplot', so code that
%   restyles boxplot output with findobj works unchanged.
%
%   Only base MATLAB functions are used (prctile is part of MATLAB since
%   R2022a).

if nargin < 4 || isempty(width)
    width = 0.5;
end
data  = data(:);
group = group(:);
assert(numel(data) == numel(group), 'data and group must have the same length.');
keep  = isfinite(data) & isfinite(group);
data  = data(keep);
group = group(keep);

positions = unique(group, 'sorted');
n = numel(positions);
q = nan(n, 3);
adj = nan(n, 2);
for k = 1:n
    x = data(group == positions(k));
    q(k,:) = prctile(x, [25 50 75]);
    iqrk = q(k,3) - q(k,1);
    upper = x(x <= q(k,3) + 1.5*iqrk);
    lower = x(x >= q(k,1) - 1.5*iqrk);
    adj(k,:) = [min(lower) max(upper)];
end

wasHold = ishold(ax);
hold(ax, 'on');
hg = hggroup(ax, 'Tag', 'boxplot');

lineColor   = [33 33 33]/255;     % boxplot defaults in MATLAB R2025b
boxColor    = [17 113 190]/255;
medianColor = [221 84 0]/255;
half = width/2;
quarter = width/4;

% Same creation order as boxplot: each element type for all groups.
for k = 1:n
    line(hg, [1 1]*positions(k), [q(k,3) adj(k,2)], 'Tag', 'Upper Whisker', ...
        'LineStyle', '--', 'Color', lineColor);
end
for k = 1:n
    line(hg, [1 1]*positions(k), [adj(k,1) q(k,1)], 'Tag', 'Lower Whisker', ...
        'LineStyle', '--', 'Color', lineColor);
end
for k = 1:n
    line(hg, positions(k) + [-1 1]*quarter, [1 1]*adj(k,2), ...
        'Tag', 'Upper Adjacent Value', 'Color', lineColor);
end
for k = 1:n
    line(hg, positions(k) + [-1 1]*quarter, [1 1]*adj(k,1), ...
        'Tag', 'Lower Adjacent Value', 'Color', lineColor);
end
for k = 1:n
    line(hg, positions(k) + [-1 -1 1 1 -1]*half, q(k,[1 3 3 1 1]), ...
        'Tag', 'Box', 'Color', boxColor);
end
for k = 1:n
    line(hg, positions(k) + [-1 1]*half, [1 1]*q(k,2), ...
        'Tag', 'Median', 'Color', medianColor);
end
for k = 1:n
    line(hg, NaN, NaN, 'Tag', 'Outliers', 'LineStyle', 'none', ...
        'Marker', 'none', 'Color', lineColor);
end

if n > 0
    % Like boxplot: y-limits from the full data range (outliers included)
    % with a 5 percent margin. Degenerate ranges keep the current limits.
    lo = min(data);
    hi = max(data);
    span = hi - lo;
    if span > 0
        ylim(ax, [lo - 0.05*span, hi + 0.05*span]);
    end
end
set(ax, 'Box', 'on');
if ~wasHold
    hold(ax, 'off');
end
end
