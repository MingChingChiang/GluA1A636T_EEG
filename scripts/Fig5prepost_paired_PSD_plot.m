% Fig5prepost_paired_PSD_plot.m
% -------------------------------------------------------------------------
% Draws FIGURE 2 d-f (same animal, same day: resting state before vs after
% stimulation, analysis A) from the results saved by Fig5prepost_paired_PSD.m.
% No statistics are computed here, so the script runs in seconds.
%
%   d1-d4  spectra per area, pre (solid) and post (dashed), WT and Het
%   e      Het - WT band power before and after stimulation (95 % CI)
%   f      post - pre change in band power within each genotype (95 % CI)
%
% INPUT   Results/derived/plotdata_Fig2def.mat (from Fig5prepost_paired_PSD.m)
% OUTPUT  Figures/Fig2/Fig2d1-d4, e, f .svg/.png, one file pair per panel.
%         Earlier files of these panels are first moved to
%         Figures/Fig2/archive/<timestamp>/.  No window opens: every figure
%         is drawn invisibly and saved.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'plotdata_Fig2def.mat'));
nBands = size(bandEdges, 1);
showC = {'G_pre','G_post'};                       % contrasts drawn in panel e

% ---- Figure (analysis A) --------------------------------------------------
% The panels are drawn on one hidden canvas and then each is copied into a
% figure of its own for export (below); the canvas itself is not saved.
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 21], 'Color', 'w');
tl = tiledlayout(fig, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
[animA, ~, aiA] = unique(TA.animal, 'stable');                     % animal index per row
nAnA = numel(animA);
animGeno = strings(nAnA, 1);
for k = 1:nAnA, animGeno(k) = string(TA.genotype(find(aiA == k, 1))); end
blk = {'pre', 'post'}; lineStyle = {'-', '--'};
fDraw = faxis >= 1 & faxis <= 100;
for a = 1:4
    ax = nexttile(tl, a); hold(ax, 'on');
    chs = areaChannels.(areaNames{a});
    sessArea = squeeze(mean(LA_display(:, chs, :), 2));
    h = gobjects(1, 4); n = 0;
    for g = 1:2
        for bI = 1:2
            sel = find(animGeno == genoNames{g});
            M = nan(numel(sel), numel(faxis));
            for k = 1:numel(sel)
                M(k, :) = mean(sessArea(aiA == sel(k) & TA.block == blk{bI}, :), 1);
            end
            n = n + 1;
            % 2026-12-19 meeting: stronger contrast between the two blocks.
            % pre = solid line in the genotype colour; post = dashed line in a
            % light tint of the same colour, so the blocks differ in both
            % line style and lightness.
            if bI == 1, lc = genoColors(g, :); else, lc = 0.45 * genoColors(g, :) + 0.55; end
            h(n) = plot(ax, faxis(fDraw), mean(M(:, fDraw), 1), lineStyle{bI}, 'Color', lc, 'LineWidth', 1.1);
        end
    end
    set(ax, 'XLim', [1 100], 'XTick', 0:20:100, 'YLim', [-1 2.6]);
    title(ax, areaNames{a});
    if a >= 3, xlabel(ax, 'Frequency (Hz)'); end
    if mod(a, 2) == 1, ylabel(ax, 'log_{10} power (\muV^2/Hz)'); end
    if a == 4     % key on the VC panel (2026-12-19 meeting: every WT/Het key sits on the VC panel)
        legend(ax, h, {sprintf('WT pre (n=%d)', sum(animGeno == "WT")), 'WT post', ...
            sprintf('Mut pre (n=%d)', sum(animGeno == "Het")), 'Mut post'}, 'Location', 'northeast', 'Box', 'off');
    end
    axA(a) = ax;                                        %#ok<SAGROW> % kept for the single-panel export
end

% (b) Het - WT band power before and after stimulation
ax = nexttile(tl, 5); hold(ax, 'on');
% 2026-12-19 meeting: frequency bands on the x axis (delta left).  Colours
% made consistent with panels b and d: the Het - WT difference is magenta
% (as in Fig. 2b); pre = filled magenta circle, post = open circle in the
% light magenta tint used for the post spectra of panel d.
xPos = 1:nBands; off = [-0.15 0.15];
cPrePost = [colHet; 0.45 * colHet + 0.55]; mFace = {colHet, 'w'};
hb = gobjects(1, 2);
for c = 1:2
    S = resA(resA.contrast == showC{c} & resA.area == "all", :);
    hb(c) = errorbar(ax, xPos + off(c), S.estimate, S.estimate - S.CI_low, S.CI_high - S.estimate, 'o', ...
        'Color', cPrePost(c, :), 'MarkerFaceColor', mFace{c}, 'MarkerEdgeColor', colHet, 'MarkerSize', 4, 'LineWidth', 1, 'CapSize', 2);
end
SI = resA(resA.contrast == "GxB" & resA.area == "all", :);
set(ax, 'YLim', [-0.85 0.40]);
for b = 1:nBands
    text(ax, xPos(b), 0.30, sprintf('q_{GxB}=%.2f', SI.q_FDR(b)), 'FontSize', 6, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
yline(ax, 0, 'k:');
set(ax, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'XLim', [0.5 nBands+0.5]);
ylabel(ax, 'Mut - WT, log_{10} power (95% CI)'); title(ax, 'Genotype effect, all channels');
legend(ax, hb, {'pre', 'post'}, 'Location', 'southeast', 'Box', 'off');
axB = ax;

% (c) post - pre change in band power within each genotype
ax = nexttile(tl, 6); hold(ax, 'on');
cs = {'B_WT', 'B_Het'}; hc = gobjects(1, 2);
for c = 1:2
    S = resA(resA.contrast == cs{c} & resA.area == "all", :);
    hc(c) = errorbar(ax, xPos + off(c), S.estimate, S.estimate - S.CI_low, S.CI_high - S.estimate, 'o', ...
        'Color', genoColors(c, :), 'MarkerFaceColor', genoColors(c, :), 'MarkerSize', 4, 'LineWidth', 1, 'CapSize', 2);
end
yline(ax, 0, 'k:');
set(ax, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'XLim', [0.5 nBands+0.5]);
ylabel(ax, 'post - pre, log_{10} power (95% CI)'); title(ax, 'Change after stimulation, all channels');
legend(ax, hc, {'WT', 'Mut'}, 'Location', 'southeast', 'Box', 'off');
axC = ax;

% ---- Export ---------------------------------------------------------------
% Never overwrite earlier figures.  Figures/Fig2 is shared with
% Fig5pre_prestim_basal_PSD_plot.m (panels a-c), so only the files of THIS
% script's panels (d1-d4, e, f) are archived.
panelDir = fullfile(dirFigures, 'Fig2');
if ~exist(panelDir, 'dir'), mkdir(panelDir); end
% Layout grid: every panel is exported at exactly the size of its cell; the
% composer (Gemini_playground/compose_figure_NBD.py) places the cells.
% Panels of one row share the cell height and bottom/top margins.
% Columns: {axes, file name, cell [width height] cm,
%           axes margins [left bottom right top] cm, keep y label, keep legend}
cellF = [4.575 3.4]; marginF = [0.95 0.75 0.30 0.40];
% 2026-12-19: e and f have the bands on the x axis; the pre/post key sits in
% e, the WT/Het key on the VC spectra (d4).  (The 1/f panels were removed
% from the article on 2026-12-19.)
% 2026-12-19 final letters: spectra d1-d4, genotype effect e, post - pre f
panelList = {axA(1), 'Fig2d1', cellF, marginF, true,  false; ...
             axA(2), 'Fig2d2', cellF, marginF, false, false; ...
             axA(3), 'Fig2d3', cellF, marginF, false, false; ...
             axA(4), 'Fig2d4', cellF, marginF, false, true; ...
             axB,     'Fig2e', [8.00 4.6], [1.30 1.05 0.15 0.45], true,  true; ...
             axC,     'Fig2f', [8.00 4.6], [1.30 1.05 0.15 0.45], true,  false};
oldFiles = [dir(fullfile(panelDir, 'Fig2i.*')); dir(fullfile(panelDir, 'Fig2j.*')); ...
            dir(fullfile(panelDir, 'Fig2h_legend_tr.*')); ...
            dir(fullfile(panelDir, 'Fig2f1.*')); dir(fullfile(panelDir, 'Fig2f2.*')); dir(fullfile(panelDir, 'Fig2f3.*')); dir(fullfile(panelDir, 'Fig2f4.*')); ...
            dir(fullfile(panelDir, 'Fig2g.*')); dir(fullfile(panelDir, 'Fig2h.*'))];   % earlier letters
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
% Same style rules as Fig5pre_prestim_basal_PSD.m (Nature Portfolio figure
% guide): Arial, all text 7 pt or smaller, 0.5 pt axes with outward ticks.
% Panel letters (8 pt bold) are added by compose_figures.m.
for k = 1:size(panelList, 1)
    ax = panelList{k, 1}; cellCm = panelList{k, 3}; mg = panelList{k, 4}; name = panelList{k, 2};
    objs = ax;
    if ~isempty(ax.Legend) && panelList{k, 6}, objs = [objs ax.Legend]; end %#ok<AGROW>
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 cellCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    % (1) one font and one size for every label, tick and title
    set(ax2, 'FontName', 'Arial', 'FontSize', 7, 'TitleFontSizeMultiplier', 1, 'LabelFontSizeMultiplier', 1);
    % (2) thin axis lines and outward ticks
    set(ax2, 'LineWidth', 0.5, 'TickDir', 'out', 'TickLength', [0.02 0.02]);
    % (3) data lines 25 % thinner, because the panel is printed smaller than before
    hasWidth = findobj(ax2, '-property', 'LineWidth');
    hasWidth(hasWidth == ax2) = [];
    for h = 1:numel(hasWidth), hasWidth(h).LineWidth = 0.75 * hasWidth(h).LineWidth; end
    % (4) text drawn inside the axes (q labels): 6.5-7 pt.  The q labels are
    %     the genotype x block interaction; "GxB" moves to the caption, which
    %     keeps the four labels of panels i, j from running into each other.
    txt = findobj(ax2, 'Type', 'text');
    for t = 1:numel(txt)
        txt(t).FontName = 'Arial'; txt(t).FontSize = min(max(txt(t).FontSize, 6.5), 7);
        txt(t).String = strrep(txt(t).String, 'q_{GxB}=', 'q=');
    end
    % (5) axis labels: spectra all get an x label; only the leftmost panel of a
    %     row keeps its y label; the box-plot key moves to the caption
    if startsWith(name, 'Fig2d')     % headroom above the spectra for the 2 x 2 key
        xlabel(ax2, 'Frequency (Hz)'); ylabel(ax2, 'log_{10} power (\muV^2/Hz)'); ylim(ax2, [-1 3.2]);
    end
    if ~panelList{k, 5}, ylabel(ax2, ''); end
    if any(strcmp(name, {'Fig2i', 'Fig2j'})), xlabel(ax2, ''); end
    % shorter titles and labels for the small panels; "95% CI" goes in the caption
    if strcmp(name, 'Fig2e')
        title(ax2, 'Genotype effect'); ylabel(ax2, ['Mut ' char(8722) ' WT (log_{10} power)']);
        set(ax2, 'XTickLabelRotation', 0, 'YTick', -0.8:0.2:0.4);
    end
    if strcmp(name, 'Fig2f')
        title(ax2, ['Post ' char(8722) ' pre change']); ylabel(ax2, ['post ' char(8722) ' pre (log_{10} power)']);
        set(ax2, 'XTickLabelRotation', 0, 'YLim', [-0.15 0.15], 'YTick', -0.15:0.05:0.15);
    end
    % (6) the axes box sits at fixed margins inside the cell
    set(ax2, 'Units', 'centimeters', 'Position', [mg(1) mg(2) cellCm(1)-mg(1)-mg(3) cellCm(2)-mg(2)-mg(4)]);
    lg = findobj(f2, 'Type', 'legend');
    set(lg, 'FontName', 'Arial', 'FontSize', 7, 'ItemTokenSize', [12 8]);
    if strcmp(name, 'Fig2d4')    % 2 x 2 key, clear of the spectra; n per genotype is in the a4 key (same mice)
        set(lg, 'String', {'WT pre', 'WT post', 'Mut pre', 'Mut post'}, 'NumColumns', 1, ...
            'ItemTokenSize', [9 6], 'Location', 'northeast');
    end
    if strcmp(name, 'Fig2e'),  set(lg, 'ItemTokenSize', [9 6], 'Location', 'southeast'); end   % the empty corner of e
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', cellCm, 'PaperPosition', [0 0 cellCm]);
    print(f2, fullfile(panelDir, [name '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelDir, [name '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDir);
close(fig);
