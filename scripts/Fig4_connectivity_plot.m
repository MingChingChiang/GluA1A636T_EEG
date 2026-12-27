% Fig4_connectivity_plot.m
% -------------------------------------------------------------------------
% Draws SUPPLEMENTARY FIGURE S3 (wPLI area matrices, Het - WT) from the
% results saved by Fig4_connectivity.m.  No statistics are computed here.
%
%   a1-a6  sound (AEP, 0-500 ms), one matrix per band
%   b1-b6  light (VEP, 0-500 ms)
%   c1-c6  between stimuli (inter-stimulus window, AEP and VEP pooled)
%   Each matrix: lower triangle of the 4 areas, diagonal = homotopic left-
%   right pair; stars = cluster-mass permutation test, BH-FDR within band.
%   The network views (not in the article) go to FigS3/network_views/.
%
% INPUT   Results/derived/plotdata_FigS3.mat (from Fig4_connectivity.m)
% OUTPUT  Figures/FigS3/FigS3a1-a6, b1-b6, c1-c6 .svg/.png and
%         Figures/FigS3/network_views/FigS3net_<a|b|c><band> .svg/.png.
%         Earlier files are first moved to Figures/FigS3/archive/<timestamp>/.
%         No window opens: every figure is drawn invisibly and saved.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'plotdata_FigS3.mat'));
nCond = numel(conditions);
nAreaPairs = size(areaPairIdx, 1);

% =========================================================================
% Output folders, and the archive of earlier outputs
% =========================================================================
% Old figures are never overwritten: every earlier panel is moved to
% <folder>/archive/<timestamp>/ before anything new is written.
panelDirSupp = fullfile(dirFigures, 'FigS3');
panelDirNet  = fullfile(panelDirSupp, 'network_views');
if ~exist(panelDirSupp, 'dir'), mkdir(panelDirSupp); end
if ~exist(panelDirNet, 'dir'), mkdir(panelDirNet); end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
oldSupp = [dir(fullfile(panelDirSupp, 'FigS3*.*')); dir(fullfile(panelDirNet, 'FigS3*.*'))];
if ~isempty(oldSupp)
    mkdir(fullfile(panelDirSupp, 'archive', stamp));
    for k = 1:numel(oldSupp)
        movefile(fullfile(oldSupp(k).folder, oldSupp(k).name), fullfile(panelDirSupp, 'archive', stamp));
    end
    fprintf('%d earlier files moved to %s\n', numel(oldSupp), fullfile(panelDirSupp, 'archive', stamp));
end
% Every axes that becomes a stand-alone panel is collected here:
% {axes handle, output folder, file name}.
panelList = cell(0, 3);
% Panel letter of each condition in Supplementary Fig. S3:
% {matrix letter, network letter, folder, prefix}
condPanel = struct('AEP',     {{'a', 'net_a', panelDirSupp, 'FigS3'}}, ...
                   'VEP',     {{'b', 'net_b', panelDirSupp, 'FigS3'}}, ...
                   'Between', {{'c', 'net_c', panelDirSupp, 'FigS3'}});

% =========================================================================
% FIGURE SET 1: the network diagrams, one figure per stimulus condition
% =========================================================================
% Node positions of the diamond layout: PFC top, SSC left, VC right, AC bottom.
nodePos = struct('PFC', [0 1], 'SSC', [-1 0], 'AC', [0 -1], 'VC', [1 0]);
% Edge colour = the genotype with the stronger coupling, in the colours used
% for the genotypes throughout the article (2026-11-22 revision; the earlier
% red/blue diverging pair is gone).
colPos = colHet;                          % magenta: Het > WT
colNeg = colWT;                           % blue   : Het < WT


for c = 1:nCond
    cond = conditions{c};
    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 12], 'Color', 'w');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');


    for b = 1:nBands
        ax = nexttile(tl, b); hold(ax, 'on'); axis(ax, 'equal');
        for k = 1:nAreaPairs
            a1 = areaPairIdx(k, 1); a2 = areaPairIdx(k, 2);
            if a1 == a2, continue; end          % homotopic pairs have no edge to draw
            p1 = nodePos.(areaNames{a1}); p2 = nodePos.(areaNames{a2});
            tv = netT(k, b, c); qv = netP(k, b, c);
            if tv >= 0, col = colPos; else, col = colNeg; end
            if qv < 0.05
                plot(ax, [p1(1) p2(1)], [p1(2) p2(2)], '-', 'Color', col, 'LineWidth', 2.5);
            else
                % not significant: faint and dashed, so the reader can see
                % that the connection was tested
                plot(ax, [p1(1) p2(1)], [p1(2) p2(2)], '--', 'Color', [col 0.35], 'LineWidth', 1);
            end
        end
        % nodes on top of the edges
        for a = 1:4
            p = nodePos.(areaNames{a});
            plot(ax, p(1), p(2), 'o', 'MarkerSize', 18, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
            text(ax, p(1), p(2), areaNames{a}, 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', 'FontSize', 6.5, 'FontWeight', 'bold');
        end
        set(ax, 'XLim', [-1.45 1.45], 'YLim', [-1.45 1.45], 'XColor', 'none', 'YColor', 'none');
        title(ax, bandLabels{b}, 'FontSize', 8);
        cp = condPanel.(cond);
        panelList(end+1, :) = {ax, panelDirNet, sprintf('%s%s%d', cp{4}, cp{2}, b)}; %#ok<SAGROW> % network view, not in the article
    end
end


% =========================================================================
% FIGURE SET 2: the area matrices (the panels of Fig. S3)
% =========================================================================
% The ten area-pair tests drawn as a 4 x 4 lower triangle: off-diagonal cells
% are the six inter-area pairs of the network, diagonal cells the homotopic
% left-right pairs.  Values are the Het - WT band-average wPLI of the area
% spectra; stars give the cluster-test q of the same cell.
% Blue-to-yellow colormap (parula), as for every heatmap of the article after
% the 2026-11-22 revision; the colour limits stay symmetric so 0 is mid-scale.
cmDiff = parula(256);
for c = 1:nCond
    cond = conditions{c};
    R = resArea(resArea.condition == cond, :);
    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 11], 'Color', 'w');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'tight', 'Padding', 'compact');
    for b = 1:nBands
        ax = nexttile(tl, b); hold(ax, 'on');
        M = nan(4); Q = nan(4);
        for k = 1:nAreaPairs
            a1 = areaPairIdx(k, 1); a2 = areaPairIdx(k, 2);
            row = R.connection == areaPairNames(k) & R.band == bandNames{b};
            M(max(a1, a2), min(a1, a2)) = R.delta_wPLI_Het_minus_WT(row);
            Q(max(a1, a2), min(a1, a2)) = R.q_FDR(row);
        end
        % Each band gets its own colour scale: wPLI is an order of magnitude
        % larger at delta than at gamma.
        cl = max(abs(M), [], 'all'); if cl == 0 || isnan(cl), cl = 0.01; end
        imagesc(ax, M, 'AlphaData', ~isnan(M));
        colormap(ax, cmDiff); clim(ax, [-cl cl]);
        for i = 1:4
            for j = 1:i
                if Q(i, j) < 0.05
                    if Q(i, j) < 0.001, st = '***'; elseif Q(i, j) < 0.01, st = '**'; else, st = '*'; end
                    % white stars on the dark (blue) end of parula, black elsewhere
                    if (M(i, j) + cl) / (2 * cl) < 0.35, stCol = 'w'; else, stCol = 'k'; end
                    text(ax, j, i, st, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                        'FontSize', 9, 'FontWeight', 'bold', 'Color', stCol);
                end
            end
        end
        set(ax, 'YDir', 'reverse', 'XTick', 1:4, 'XTickLabel', areaNames, 'YTick', 1:4, ...
            'YTickLabel', areaNames, 'FontSize', 6.5, 'TickLength', [0 0], 'XLim', [0.5 4.5], 'YLim', [0.5 4.5]);
        axis(ax, 'square');
        title(ax, bandLabels{b}, 'FontSize', 8);
        cb = colorbar(ax); cb.FontSize = 5.5;
        cb.Ticks = [-cl 0 cl]; cb.TickLabels = {sprintf('%+.3f', -cl), '0', sprintf('%+.3f', cl)};
        if b == 3 || b == nBands, cb.Label.String = '\Delta wPLI'; cb.Label.FontSize = 6; end
        cp = condPanel.(cond);
        panelList(end+1, :) = {ax, cp{3}, sprintf('%s%s%d', cp{4}, cp{1}, b)}; %#ok<SAGROW>
    end
end

% =========================================================================
% Every subplot on its own, as SVG and PNG
% =========================================================================
% Each axes is copied, together with its colorbar, into a new figure of its
% own.  'OuterPosition' = the whole figure lets MATLAB fit the tick labels,
% title and colorbar inside it.  No panel letters are drawn: they are added
% in Inkscape.  Every matrix panel keeps the colorbar of its own band.
for k = 1:size(panelList, 1)
    ax = panelList{k, 1};
    objs = ax;
    if ~isempty(ax.Colorbar), objs = [objs ax.Colorbar]; end %#ok<AGROW>
    if ~isempty(ax.Legend),   objs = [objs ax.Legend];   end %#ok<AGROW>
    sizeCm = [5 4.5];
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 sizeCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    if isempty(ax.Colorbar)
        set(ax2, 'Units', 'normalized', 'OuterPosition', [0 0 1 1]);
    else
        % leave room on the right for the colorbar and its label, which a
        % stand-alone panel always carries
        set(ax2, 'Units', 'normalized', 'Position', [0.15 0.12 0.58 0.76]);
        cb2 = findobj(f2, 'Type', 'colorbar');
        cb2.Label.String = '\Delta wPLI (Mut - WT)'; cb2.Label.FontSize = 6;
    end
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', sizeCm, 'PaperPosition', [0 0 sizeCm]);
    print(f2, fullfile(panelList{k, 2}, [panelList{k, 3} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelList{k, 2}, [panelList{k, 3} '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDirSupp);
close all;
