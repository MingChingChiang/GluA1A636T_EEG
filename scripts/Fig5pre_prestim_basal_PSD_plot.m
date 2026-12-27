% Fig5pre_prestim_basal_PSD_plot.m
% -------------------------------------------------------------------------
% Draws FIGURE 2 a-c (pre-stimulus resting-state power spectra) from the
% results saved by Fig5pre_prestim_basal_PSD.m.  No statistics are computed
% here, so the script runs in seconds.
%
%   a1-a4  spectra per area, WT vs Het (animal-level mean +/- SEM)
%   b      genotype effect on band power, all channels (LMEM, 95 % CI)
%   c      band x area map of the genotype effect (t), * q_FDR < 0.05
%
% INPUT   Results/derived/plotdata_Fig2abc.mat (from Fig5pre_prestim_basal_PSD.m)
% OUTPUT  Figures/Fig2/Fig2a1-a4, b, c .svg/.png, one file pair per panel.
%         Earlier files of these panels are first moved to
%         Figures/Fig2/archive/<timestamp>/.  No window opens: every figure
%         is drawn invisibly and saved.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'plotdata_Fig2abc.mat'));
nBands = size(bandEdges, 1);

% ---- Figure --------------------------------------------------------------
% The panels are drawn on one hidden canvas and then each is copied into a
% figure of its own for export (below); the canvas itself is not saved.
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 20], 'Color', 'w');
tl = tiledlayout(fig, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
fDraw = faxis >= 1 & faxis <= 100;
for a = 1:4
    ax = nexttile(tl, a); hold(ax, 'on');
    chs = areaChannels.(areaNames{a});
    sessArea = squeeze(mean(logPSD_notch(:, chs, :), 2));
    animArea = nan(nAnimals, numel(faxis));
    for k = 1:nAnimals, animArea(k, :) = mean(sessArea(animalIdx == k, :), 1); end
    hLine = gobjects(1, 2);
    for g = 1:2
        sel = animalGeno == genoNames{g};
        m = mean(animArea(sel, :), 1); se = std(animArea(sel, :), 0, 1) / sqrt(sum(sel));
        fill(ax, [faxis(fDraw) fliplr(faxis(fDraw))], [m(fDraw)+se(fDraw) fliplr(m(fDraw)-se(fDraw))], ...
            genoColors(g,:), 'FaceAlpha', 0.25, 'EdgeColor', 'none');
        hLine(g) = plot(ax, faxis(fDraw), m(fDraw), 'Color', genoColors(g,:), 'LineWidth', 1.2);
    end
    set(ax, 'XScale', 'linear', 'XLim', [1 100], 'XTick', 0:20:100, 'YLim', [-1 2.6]);
    title(ax, areaNames{a});
    if a >= 3, xlabel(ax, 'Frequency (Hz)'); end
    if mod(a, 2) == 1, ylabel(ax, 'log_{10} power (\muV^2/Hz)'); end
    if a == 4     % one genotype key, in the VC panel (2026-12-19 meeting: every WT/Het key sits on the VC panel)
        legend(ax, hLine, {sprintf('WT (n=%d)', sum(isWTanimal)), sprintf('Mut (n=%d)', sum(isHetanimal))}, ...
            'Location', 'northeast', 'Box', 'off');
    end
    axA(a) = ax;                                        %#ok<SAGROW> % kept for the single-panel export
end

ax = nexttile(tl, 5); hold(ax, 'on');
% 2026-12-19 meeting: frequency bands on the x axis (delta left), the
% Het - WT estimate on the y axis.  Stars sit above the upper CI end with a
% clear gap (as the q values of panel e do), and the y range leaves room
% for them.
xPos = 1:nBands;
errorbar(ax, xPos, resB.estimate_Het_minus_WT, resB.estimate_Het_minus_WT - resB.CI_low, resB.CI_high - resB.estimate_Het_minus_WT, ...
    'o', 'Color', colHet, 'MarkerFaceColor', colHet, 'LineWidth', 1.2, 'CapSize', 3);
yline(ax, 0, 'k:');
yRangeB = [min(resB.CI_low) max(resB.CI_high)]; ySpanB = max(yRangeB(2), 0) - yRangeB(1);
for b = 1:nBands
    if resB.q_FDR(b) < 0.001, star = '***'; elseif resB.q_FDR(b) < 0.01, star = '**'; elseif resB.q_FDR(b) < 0.05, star = '*'; else, star = ''; end
    text(ax, xPos(b), resB.CI_high(b) + 0.06 * ySpanB, star, 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Tag', 'star');
end
set(ax, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'XLim', [0.5 nBands+0.5], ...
    'YLim', [yRangeB(1) - 0.08 * ySpanB, max(yRangeB(2), 0) + 0.30 * ySpanB]);
ylabel(ax, 'Mut - WT, log_{10} power (95% CI)'); title(ax, 'Band power, all channels');
axB = ax;

ax = nexttile(tl, 6);
imagesc(ax, tMapA'); axis(ax, 'ij');         % bands on x (delta left), areas on y (PFC top), 2026-12-19
% Blue-to-yellow colormap (parula), as for the other heatmaps of the article
% after the 2026-11-22 revision; symmetric limits keep t = 0 mid-scale.
colormap(ax, parula(256));
cl = max(abs(tMapA(:))); clim(ax, [-cl cl]); cb = colorbar(ax); cb.Label.String = 't (Mut vs WT)';
set(ax, 'YTick', 1:4, 'YTickLabel', areaNames, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'TickLength', [0 0]);
hold(ax, 'on');
for b = 1:nBands, for a = 1:4
    % white star on the dark (blue) end of the colormap, black elsewhere
    if (tMapA(b, a) + cl) / (2 * cl) < 0.35, stCol = 'w'; else, stCol = 'k'; end
    if qMapA(b, a) < 0.05, text(ax, b, a + 0.12, '*', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold', 'Color', stCol, 'Tag', 'star'); end
end, end
title(ax, 'Genotype effect per area');   % star meaning (q_FDR < 0.05) goes in the caption
axC = ax;

% ---- Export ---------------------------------------------------------------
% Never overwrite earlier figures.  Figures/Fig2 is shared with
% Fig5prepost_paired_PSD_plot.m (panels d-f), so only the files of THIS
% script's panels (a1-a4, b, c) are archived.
panelDir = fullfile(dirFigures, 'Fig2');
if ~exist(panelDir, 'dir'), mkdir(panelDir); end
% Layout grid of the assembled Fig. 2 (2026-12-12).  The figure is 18.3 cm
% wide (Nature Portfolio double column, 183 mm) and at most 17 cm tall.  Every
% panel is exported at exactly the size of its cell, and compose_figures.m
% places the cells side by side without any scaling, so 7 pt text stays 7 pt.
% Panels of one row share the cell height and the bottom/top margins, so their
% axes line up.  Panels d-f come from Fig5prepost_paired_PSD.m.
%   row 1: a1-a4   4 x 4.575 cm wide, 3.4 cm tall
%   row 2: b c d e 5.0 + 3.6 + 4.85 + 4.85 cm wide, 4.0 cm tall
%   (2026-12-19: b and c are now 8.0 x 4.6 cm each with the bands on the x
%   axis; d and e are gone; layout in Gemini_playground/compose_figure_NBD.py)
%   b and c share their band rows (same axes height, same y range), so c
%   shows no band names: they are read from b on the left.
% Columns: {axes, file name, cell [width height] cm,
%           axes margins [left bottom right top] cm, keep y label, keep legend}
cellA = [4.575 3.4]; marginA = [0.95 0.75 0.30 0.40];
% 2026-12-19: b and c have the bands on the x axis; the 1/f panels d and e
% are no longer exported (the 1/f analysis was removed from the article on
% 2026-12-19), but their earlier files are still archived below.
panelList = {axA(1), 'Fig2a1', cellA, marginA, true,  false; ...
             axA(2), 'Fig2a2', cellA, marginA, false, false; ...
             axA(3), 'Fig2a3', cellA, marginA, false, false; ...
             axA(4), 'Fig2a4', cellA, marginA, false, true; ...    % genotype key on the VC panel
             axB,     'Fig2b', [8.00 4.6], [1.30 1.05 0.15 0.45], true,  false; ...
             axC,     'Fig2c', [8.00 4.6], [0.85 1.05 1.05 0.45], false, false};
% (2026-12-19: Fig2d*, e and f now belong to Fig5prepost_paired_PSD.m, so
oldFiles = [];
for k = 1:size(panelList, 1)
    oldFiles = [oldFiles; dir(fullfile(panelDir, [panelList{k, 2} '.png'])); dir(fullfile(panelDir, [panelList{k, 2} '.svg']))]; %#ok<AGROW>
end
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
    if ~exist(archiveDir, 'dir'), mkdir(archiveDir); end
    for k = 1:numel(oldFiles), movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir); end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end

% Every subplot on its own, as SVG and PNG, at the size of its grid cell.
% Style rules for the journal (Nature Portfolio figure guide): Arial, all
% text 7 pt (allowed 5-7 pt), thin axes (0.5 pt) with outward ticks.  Panel
% letters (8 pt bold) are added by compose_figures.m.
for k = 1:size(panelList, 1)
    ax = panelList{k, 1}; cellCm = panelList{k, 3}; mg = panelList{k, 4};
    objs = ax;
    if ~isempty(ax.Colorbar), objs = [objs ax.Colorbar]; end %#ok<AGROW>
    if ~isempty(ax.Legend) && panelList{k, 6}, objs = [objs ax.Legend]; end %#ok<AGROW>
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 cellCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    % (1) one font and one size for every label, tick and title
    set(ax2, 'FontName', 'Arial', 'FontSize', 7, 'TitleFontSizeMultiplier', 1, 'LabelFontSizeMultiplier', 1);
    % (2) thin axis lines and outward ticks
    set(ax2, 'LineWidth', 0.5, 'TickDir', 'out', 'TickLength', [0.02 0.02]);
    % (3) data lines 25 % thinner, because the panel is printed smaller than
    %     before (spectra 1.2 -> 0.9 pt, box outlines 0.8 -> 0.6 pt, medians 1.6 -> 1.2 pt)
    hasWidth = findobj(ax2, '-property', 'LineWidth');
    hasWidth(hasWidth == ax2) = [];
    for h = 1:numel(hasWidth), hasWidth(h).LineWidth = 0.75 * hasWidth(h).LineWidth; end
    % (4) text drawn inside the axes (stars) no larger than 7 pt
    txt = findobj(ax2, 'Type', 'text');
    for t = 1:numel(txt)   % stars keep their larger size (2026-12-19 meeting: bigger stars)
        txt(t).FontName = 'Arial';
        if ~strcmp(txt(t).Tag, 'star'), txt(t).FontSize = min(txt(t).FontSize, 7); end
    end
    % (5) the spectra all get an x label; only the leftmost panel of a row keeps its y label
    if startsWith(panelList{k, 2}, 'Fig2a')
        xlabel(ax2, 'Frequency (Hz)'); ylabel(ax2, 'log_{10} power (\muV^2/Hz)');
    end
    if ~panelList{k, 5}, ylabel(ax2, ''); end
    % (6) shorter labels for the small panels; "95% CI" and the star code go in the caption
    %     b and c sit side by side, so their titles are short: b "All channels", c "Per area"
    if strcmp(panelList{k, 2}, 'Fig2b')
        title(ax2, 'All channels'); ylabel(ax2, ['Mut ' char(8722) ' WT (log_{10} power)']);
        set(ax2, 'XTickLabelRotation', 0);
    end
    if strcmp(panelList{k, 2}, 'Fig2c')
        title(ax2, 'Per area'); set(ax2, 'XTickLabelRotation', 0);
        ax2.Colorbar.Label.String = 't value';
    end
    % (7) the axes box sits at fixed margins inside the cell
    set(ax2, 'Units', 'centimeters', 'Position', [mg(1) mg(2) cellCm(1)-mg(1)-mg(3) cellCm(2)-mg(2)-mg(4)]);
    lg = findobj(f2, 'Type', 'legend');
    set(lg, 'FontName', 'Arial', 'FontSize', 7, 'ItemTokenSize', [12 8]);
    cb2 = findobj(f2, 'Type', 'colorbar');
    if ~isempty(cb2)    % colorbar in the right margin, as tall as the axes
        set(cb2, 'FontName', 'Arial', 'FontSize', 7, 'LineWidth', 0.5, 'Units', 'centimeters', ...
            'Position', [cellCm(1)-mg(3)+0.12, mg(2), 0.18, cellCm(2)-mg(2)-mg(4)]);
    end
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', cellCm, 'PaperPosition', [0 0 cellCm]);
    print(f2, fullfile(panelDir, [panelList{k, 2} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelDir, [panelList{k, 2} '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDir);
close(fig);
