% Fig5_basal_PSD_plot.m
% -------------------------------------------------------------------------
% Draws SUPPLEMENTARY FIGURE S1 (power spectra of the post-stimulation block,
% all animals) from the results saved by Fig5_basal_PSD.m.  No statistics
% are computed here, so the script runs in seconds.
%
%   a1-a4  spectra per area, WT vs Het (animal-level mean +/- SEM)
%   b      genotype effect on band power, all channels (LMEM, 95 % CI)
%   c      band x area map of the genotype effect (t), * q_FDR < 0.05
%
% INPUT   Results/derived/plotdata_FigS1.mat (from Fig5_basal_PSD.m)
% OUTPUT  Figures/FigS1/FigS1a1-a4, b, c .svg/.png, one file pair per panel;
%         earlier files are first moved to Figures/FigS1/archive/<timestamp>/.
%         No window opens: every figure is drawn invisibly and saved.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'plotdata_FigS1.mat'));
nBands = size(bandEdges, 1);

% ---- Figure --------------------------------------------------------------
% The panels are drawn on one hidden canvas and then each is copied into a
% figure of its own for export (below); the canvas itself is not saved.
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 20], 'Color', 'w');
tl = tiledlayout(fig, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) spectra per area: animal-level mean +/- SEM, drawn as ONE continuous
% trace from 1 to 100 Hz.
%
% Earlier versions blanked 52-68 Hz and drew two separate segments.  A broken
% curve reads as missing or removed data, which invites exactly the suspicion
% the gap was meant to avoid.  The display therefore uses the notch-filtered
% spectra (`filtered_*`), where 60 Hz line noise shows as a narrow downward
% dip -- visibly a filtered artefact rather than a hole.  Outside 55-65 Hz the
% filtered and unfiltered spectra are identical to within 0.001 log units, so
% nothing but the notch itself is affected.
%
% IMPORTANT: this substitution is for the panel a curves only.  Every
% statistic (Fig5_basal_PSD.m: band power, panels b and c) uses the
% unfiltered spectra with 55-65 Hz excluded, because the notch pushes power
% slightly negative inside the stop band.
fDraw = faxis >= 1 & faxis <= 100;
% Tiles 1,2 (row 1) and 3,4 (row 2) give the 2 x 2 block: PFC SSC on top,
% AC VC beneath.
aTiles = [1 2 3 4];
for a = 1:4
    ax = nexttile(tl, aTiles(a)); hold(ax, 'on');
    chs = areaChannels.(areaNames{a});
    sessArea = squeeze(mean(logPSD_display(:, chs, :), 2));          % sessions x freq
    animArea = nan(nAnimals, numel(faxis));
    for k = 1:nAnimals, animArea(k, :) = mean(sessArea(animalIdx == k, :), 1); end
    hLine = gobjects(1, 2);
    for g = 1:2
        sel = animalGeno == genoNames{g};
        m = mean(animArea(sel, :), 1); se = std(animArea(sel, :), 0, 1) / sqrt(sum(sel));
        fill(ax, [faxis(fDraw) fliplr(faxis(fDraw))], ...
            [m(fDraw)+se(fDraw) fliplr(m(fDraw)-se(fDraw))], genoColors(g,:), ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none');
        hLine(g) = plot(ax, faxis(fDraw), m(fDraw), 'Color', genoColors(g,:), 'LineWidth', 1.2);
    end
    % Linear frequency axis.  A log axis compresses 30-100 Hz into the last
    % third of the width, which is where the genotype difference lives; on a
    % linear axis the gamma range gets the space it needs to be read.
    set(ax, 'XScale', 'linear', 'XLim', [1 100], 'XTick', 0:20:100, 'YLim', [-0.5 2.6]);
    title(ax, areaNames{a});
    % Only the bottom row of the 2 x 2 block carries the x label, and only the
    % left column the y label, so the four panels are not fringed with
    % repeated text.
    if a >= 3, xlabel(ax, 'Frequency (Hz)'); end
    if mod(a, 2) == 1, ylabel(ax, 'log_{10} power (\muV^2/Hz)'); end
    if a == 4, legend(ax, hLine, {'WT', 'Mut'}, 'Location', 'northeast', 'Box', 'off'); end
    axA(a) = ax;                                        %#ok<SAGROW> % kept for the single-panel export
end

% (b) forest plot of the genotype effect on band power (all channels)
ax = nexttile(tl, 5); hold(ax, 'on');             % row 3, left
% 2026-12-19 meeting: same style as Fig. 2b -- bands on the x axis (delta
% left), estimate on the y axis, larger stars clear of the intervals.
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

% (c) band x area map of the t statistic
ax = nexttile(tl, 6);                             % row 3, right
imagesc(ax, tMapA'); axis(ax, 'ij');         % bands on x (delta left), areas on y (PFC top), as Fig. 2c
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
title(ax, 'Genotype effect per area (* q_{FDR} < 0.05)');
axC = ax;

% ---- Export --------------------------------------------------------------
% Never overwrite earlier figures: the single panels are first moved to
% Figures/FigS1/archive/<timestamp>/.
panelDir = fullfile(dirFigures, 'FigS1');
if ~exist(panelDir, 'dir'), mkdir(panelDir); end
oldFiles = [dir(fullfile(panelDir, 'FigS1*.png')); dir(fullfile(panelDir, 'FigS1*.svg'))];
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
    mkdir(archiveDir);
    for k = 1:numel(oldFiles), movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir); end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end

% Every subplot on its own, as SVG and PNG.  2026-12-19: the same cell sizes,
% margins and text rules as Fig. 2 (Fig5pre_prestim_basal_PSD.m), so the two
% resting-state figures look alike; the 1/f panels d and e are no longer
% exported (1/f removed from the article on 2026-12-19).
% {axes, file name, cell [width height] cm, margins [left bottom right top] cm, keep y label, keep legend}
cellA = [4.575 3.4]; marginA = [0.95 0.75 0.30 0.40];
panelList = {axA(1), 'FigS1a1', cellA, marginA, true,  false; ...
             axA(2), 'FigS1a2', cellA, marginA, false, false; ...
             axA(3), 'FigS1a3', cellA, marginA, false, false; ...
             axA(4), 'FigS1a4', cellA, marginA, false, true; ...     % genotype key on the VC panel
             axB,    'FigS1b',  [8.00 4.6], [1.30 1.05 0.15 0.45], true,  false; ...
             axC,    'FigS1c',  [8.00 4.6], [0.85 1.05 1.05 0.45], false, false};
for k = 1:size(panelList, 1)
    ax = panelList{k, 1}; cellCm = panelList{k, 3}; mg = panelList{k, 4};
    objs = ax;
    if ~isempty(ax.Colorbar), objs = [objs ax.Colorbar]; end %#ok<AGROW>
    if ~isempty(ax.Legend) && panelList{k, 6}, objs = [objs ax.Legend]; end %#ok<AGROW>
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 cellCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    set(ax2, 'FontName', 'Arial', 'FontSize', 7, 'TitleFontSizeMultiplier', 1, 'LabelFontSizeMultiplier', 1);
    set(ax2, 'LineWidth', 0.5, 'TickDir', 'out', 'TickLength', [0.02 0.02]);
    hasWidth = findobj(ax2, '-property', 'LineWidth');
    hasWidth(hasWidth == ax2) = [];
    for h = 1:numel(hasWidth), hasWidth(h).LineWidth = 0.75 * hasWidth(h).LineWidth; end
    txt = findobj(ax2, 'Type', 'text');
    for t = 1:numel(txt)    % stars keep their larger size
        txt(t).FontName = 'Arial';
        if ~strcmp(txt(t).Tag, 'star'), txt(t).FontSize = min(txt(t).FontSize, 7); end
    end
    if startsWith(panelList{k, 2}, 'FigS1a')
        xlabel(ax2, 'Frequency (Hz)'); ylabel(ax2, 'log_{10} power (\muV^2/Hz)');
    end
    if ~panelList{k, 5}, ylabel(ax2, ''); end
    if strcmp(panelList{k, 2}, 'FigS1b')
        title(ax2, 'All channels'); ylabel(ax2, ['Mut ' char(8722) ' WT (log_{10} power)']);
        set(ax2, 'XTickLabelRotation', 0);
    end
    if strcmp(panelList{k, 2}, 'FigS1c')
        title(ax2, 'Per area'); set(ax2, 'XTickLabelRotation', 0);
        ax2.Colorbar.Label.String = 't value';
    end
    set(ax2, 'Units', 'centimeters', 'Position', [mg(1) mg(2) cellCm(1)-mg(1)-mg(3) cellCm(2)-mg(2)-mg(4)]);
    lg = findobj(f2, 'Type', 'legend');
    set(lg, 'FontName', 'Arial', 'FontSize', 7, 'ItemTokenSize', [12 8]);
    cb2 = findobj(f2, 'Type', 'colorbar');
    if ~isempty(cb2)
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
