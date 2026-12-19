% FigS4_peak_censoring.m
% -------------------------------------------------------------------------
% SUPPLEMENTARY FIGURE (manuscript v8.2 Additional file 1: Fig. S1): the
% conventional peak measures, and why the visual P2 peak latency is not
% reported.  After the 2026-09-28 meeting this figure also holds the peak
% latencies that used to sit beside Fig. 3b/d, and marks every component on
% the grand averages so readers can relate the window means to the
% traditional P1/N1/P2 analysis.
%
%   a, b  AEP and VEP grand averages per area with the median peak latency of
%         each component marked (triangle WT, circle Het).
%   c     genotype effect on the peak latencies, 95 % CI (descriptive; values
%         from Fig2_AEP_VEP.m, Results/Fig2_<AEP|VEP>_components_area_LMEM.csv).
%   d, e  the visual P2 censoring analysis described below.
%
% THE PROBLEM THIS FIGURE DOCUMENTS
% ---------------------------------
% A peak measure finds the extremum inside a fixed search window.  That is
% fine while the waveform keeps its shape.  When the shape changes, the
% extremum can relocate to a different deflection; and if the new extremum
% lies outside the search window, the algorithm returns the value at the
% window EDGE instead.  The measure is then censored, not shifted: it tells
% you where the window ends, not when the cortex responded.
%
% An earlier version of this analysis measured the visual P2 as the maximum
% within 100-300 ms and reported that it arrived up to 56 ms earlier in
% mutant mice.  This figure shows that the number is an artefact:
%
%   d  distribution of the measured P2 latency, per area and genotype.  In
%      mutants the values pile up against the 100 ms lower edge.
%   e  fraction of sessions whose "peak" lands within 10 ms of that edge.
%   b  (above) shows on the grand averages that the extremum has moved to a
%      different deflection rather than sliding continuously earlier.
%
% The manuscript therefore reports the fixed-window MEAN potential
% (Fig2b_ERP_window_means.m) as the primary evoked measure, and does not
% interpret peak latency as conduction or transmission speed.
%
% INPUT   Results/derived/ERP_features_{WT,Het}_{AEP,VEP}.mat
%         Results/Fig2_{AEP,VEP}_components_area_LMEM.csv
% OUTPUT  Results/FigS4_peak_censoring.csv
%         Figures/FigS4_peak_censoring.png / .svg / .pdf
%         Figures/FigS2/FigS2a1-a4, b1-b4, c1, c2, d1-d4, e .svg/.png: every
%         subplot on its own for layout in Inkscape.  After the 2026-11-22
%         revision this figure is Supplementary Fig. S2; earlier files are
%         first moved to Figures/FigS2/archive/<timestamp>/.
% -------------------------------------------------------------------------

clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

fprintf('\n=== Fig S4: visual P2 peak censoring ===\n\n');

searchWin = [100 300];     % ms, the P2 search window used by the peak analysis
edgeTol   = 10;            % ms, "at the edge" means within this of the boundary

% ---- 1. Measure the P2 peak exactly as the peak analysis does -----------
lat = struct(); wave = struct(); tms = [];
for iG = 1:2
    gName = {'WT','Het'}; gName = gName{iG};
    S = load(fullfile(dirDerived, sprintf('ERP_features_%s_VEP.mat', gName)), 'erp', 'tERP');
    tms = S.tERP * 1000;
    inWin = tms >= searchWin(1) & tms <= searchWin(2);
    tWin  = tms(inWin);

    L = nan(size(S.erp, 1), 4);
    W = nan(4, numel(tms));
    for iA = 1:4
        chs = areaChannels.(areaNames{iA});
        for s = 1:size(S.erp, 1)
            w = squeeze(mean(S.erp(s, chs, :), 2));      % average the two hemispheres
            seg = w(inWin);
            [~, ix] = max(seg);                          % P2 = maximum in the window
            L(s, iA) = tWin(ix);
        end
        W(iA, :) = mean(squeeze(mean(S.erp(:, chs, :), 2)), 1);   % grand average
    end
    lat.(gName)  = L;
    wave.(gName) = W;
end

% ---- 2. Summary table --------------------------------------------------
rows = table();
for iA = 1:4
    for iG = 1:2
        gName = {'WT','Het'}; gName = gName{iG};
        L = lat.(gName)(:, iA);
        atEdge = sum(L <= searchWin(1) + edgeTol);
        rows = [rows; table(string(areaNames{iA}), string(gName), numel(L), median(L), mean(L), std(L), ...
            atEdge, atEdge/numel(L)*100, ...
            'VariableNames', {'area','genotype','nSessions','medianLatency_ms','meanLatency_ms', ...
                              'sdLatency_ms','nAtLowerEdge','pctAtLowerEdge'})]; %#ok<AGROW>
    end
end
writetable(rows, fullfile(dirResults, 'FigS4_peak_censoring.csv'));
disp(rows);

% ---- 3. Figure ---------------------------------------------------------
% 5 rows: a AEP traces, b VEP traces, c peak-latency effects, d P2 latency
% distributions, e fraction censored.
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 18 25], 'Color', 'w');
tl = tiledlayout(fig, 5, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
colA = [0.20 0.20 0.20; 0.35 0.55 0.35; 0.75 0.55 0.15; 0.75 0.30 0.30];   % one colour per area

% (a, b) grand averages with the median peak latency of every component
mods = {'AEP', 'VEP'}; xl = {[-50 400], [-50 650]};
compDefs = {compAEP, compVEP};
for d = 1:2
    G = struct();
    for iG = 1:2
        S = load(fullfile(dirDerived, sprintf('ERP_features_%s_%s.mat', genoNames{iG}, mods{d})), 'erp', 'tERP', 'compLat');
        G(iG).t = S.tERP * 1000;
        G(iG).wave = nan(4, numel(S.tERP)); G(iG).lat = nan(4, size(S.compLat, 3));
        for iA = 1:4
            chs = areaChannels.(areaNames{iA});
            G(iG).wave(iA, :) = mean(squeeze(mean(S.erp(:, chs, :), 2)), 1);
            G(iG).lat(iA, :)  = median(squeeze(mean(S.compLat(:, chs, :), 2)), 1);   % ms
        end
    end
    comps = compDefs{d};
    for iA = 1:4
        ax = nexttile(tl, (d - 1) * 4 + iA); hold(ax, 'on');
        axWave(d, iA) = ax;                             %#ok<SAGROW> % kept for the single-panel export
        tSel = G(1).t >= xl{d}(1) & G(1).t <= xl{d}(2);
        if d == 2   % the P2 search window, analysed in d and e
            patch(ax, [searchWin(1) searchWin(2) searchWin(2) searchWin(1)], [-1000 -1000 1000 1000], ...
                [0.5 0.5 0.5], 'FaceAlpha', 0.10, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        end
        mk = {'v', 'o'};
        for iG = 1:2
            plot(ax, G(iG).t(tSel), G(iG).wave(iA, tSel), '-', 'Color', genoColors(iG, :), 'LineWidth', 1.1);
        end
        wv = [G(1).wave(iA, tSel), G(2).wave(iA, tSel)];
        yr = [min(wv) max(wv)] + [-0.15 0.15] * range(wv);
        ylim(ax, yr);
        for iG = 1:2
            for c = 1:numel(comps)
                tc = G(iG).lat(iA, c);
                [~, ix] = min(abs(G(iG).t - tc));
                plot(ax, tc, G(iG).wave(iA, ix), mk{iG}, 'MarkerSize', 4, 'MarkerFaceColor', genoColors(iG, :), ...
                    'MarkerEdgeColor', 'w', 'LineWidth', 0.4);
                if iG == 1   % name the component once, beside the WT marker
                    off = 0.07 * diff(yr) * comps(c).sign;
                    text(ax, tc, G(iG).wave(iA, ix) + off, comps(c).name, 'FontSize', 6, ...
                        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Color', [0.2 0.2 0.2]);
                end
            end
        end
        xline(ax, 0, 'k:'); if d == 2, xline(ax, 500, 'k:'); end
        set(ax, 'FontSize', 7, 'XLim', xl{d});
        xlabel(ax, 'Time (ms)', 'FontSize', 7);
        if iA == 1, ylabel(ax, 'Amplitude (\muV)', 'FontSize', 8); end
        title(ax, sprintf('%s %s', mods{d}, areaNames{iA}), 'FontWeight', 'normal', 'FontSize', 8.5);
        box(ax, 'off');
        if iA == 1
            text(ax, -0.32, 1.14, char('a' + d - 1), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
        end
        if iA == 4 && d == 2
            h1 = plot(ax, nan, nan, 'v', 'MarkerFaceColor', colWT, 'MarkerEdgeColor', 'w', 'Color', colWT);
            h2 = plot(ax, nan, nan, 'o', 'MarkerFaceColor', colHet, 'MarkerEdgeColor', 'w', 'Color', colHet);
            legend(ax, [h1 h2], {'WT median peak', 'Het median peak'}, 'Box', 'off', 'FontSize', 6, 'Location', 'southeast');
        end
    end
end

% (c) genotype effect on the peak latencies (moved from Fig. 3b, d)
for d = 1:2
    R = readtable(fullfile(dirResults, sprintf('Fig2_%s_components_area_LMEM.csv', mods{d})), 'TextType', 'string');
    R = R(R.measure == "latency", :);
    compList = unique(R.component, 'stable');
    ax = nexttile(tl, 8 + (d - 1) * 2 + 1, [1 2]); hold(ax, 'on');
    axLat(d) = ax;                                      %#ok<SAGROW>
    nR = height(R); yPos = nR:-1:1;
    for i = 1:nR
        a = find(strcmp(areaNames, R.area(i)));
        errorbar(ax, R.estimate_Het_minus_WT(i), yPos(i), R.estimate_Het_minus_WT(i) - R.CI_low(i), ...
            R.CI_high(i) - R.estimate_Het_minus_WT(i), 'horizontal', 'o', 'Color', colA(a, :), ...
            'MarkerFaceColor', colA(a, :), 'MarkerSize', 3, 'LineWidth', 0.8, 'CapSize', 2);
        if R.q_FDR(i) < 0.001, st = '***'; elseif R.q_FDR(i) < 0.01, st = '**'; elseif R.q_FDR(i) < 0.05, st = '*'; else, st = ''; end
        if ~isempty(st), text(ax, R.CI_high(i), yPos(i), ['  ' st], 'FontSize', 7, 'VerticalAlignment', 'middle'); end
    end
    xline(ax, 0, 'k:');
    for c = 1:numel(compList)
        yTop = nR - (c - 1) * 4 + 0.5;
        if c > 1, yline(ax, yTop, 'Color', [0.85 0.85 0.85]); end
        text(ax, max(xlim(ax)), yTop - 2, [char(compList(c)) ' '], 'FontWeight', 'bold', 'FontSize', 6.5, ...
            'HorizontalAlignment', 'right');
    end
    tickFS = 6; if nR > 16, tickFS = 4.5; end
    set(ax, 'YTick', fliplr(yPos), 'YTickLabel', repmat(fliplr(areaNames), 1, numel(compList)), ...
        'YLim', [0.5 nR + 0.5], 'FontSize', tickFS);
    xlabel(ax, 'Het - WT peak latency (ms, 95% CI)', 'FontSize', 7);
    title(ax, sprintf('%s peak latency (descriptive only)', mods{d}), 'FontWeight', 'normal', 'FontSize', 8.5);
    if d == 1
        text(ax, -0.16, 1.08, 'c', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
    end
end

% (d) P2 latency distributions, one tile per area (Tukey box plot + one dot per session)
rng(1);                                         % reproducible horizontal jitter
for iA = 1:4
    ax = nexttile(tl, 12 + iA); hold(ax, 'on');
    axP2(iA) = ax;                                      %#ok<SAGROW>
    for iG = 1:2
        gName = {'WT','Het'}; gName = gName{iG};
        if iG == 1, c = colWT; else, c = colHet; end
        L = lat.(gName)(:, iA);
        % Tukey box plot: quartiles, median, and whiskers to the most extreme
        % value within 1.5 x IQR of the box (Krzywinski & Altman 2014)
        qs = prctile(L, [25 50 75]); iq = qs(3) - qs(1);
        pc = [min(L(L >= qs(1) - 1.5*iq)), qs, max(L(L <= qs(3) + 1.5*iq))];
        plot(ax, iG*[1 1], pc([1 2]), '-', 'Color', c, 'LineWidth', 0.8);
        plot(ax, iG*[1 1], pc([4 5]), '-', 'Color', c, 'LineWidth', 0.8);
        plot(ax, iG + 0.5/4*[-1 1], pc([1 1]), '-', 'Color', c, 'LineWidth', 0.8);
        plot(ax, iG + 0.5/4*[-1 1], pc([5 5]), '-', 'Color', c, 'LineWidth', 0.8);
        patch(ax, iG + 0.5/2*[-1 1 1 -1], pc([2 2 4 4]), c, 'FaceAlpha', 0.15, 'EdgeColor', c, 'LineWidth', 0.8);
        plot(ax, iG + 0.5/2*[-1 1], pc([3 3]), '-', 'Color', c, 'LineWidth', 1.6);
        % one dot per session on top of the box
        x = iG + (rand(numel(L), 1) - 0.5) * 0.5 * 0.8;
        scatter(ax, x, L, 10, c, 'filled', 'MarkerFaceAlpha', 0.6);
    end
    % The shaded strip is the "censored" zone at the lower window edge.
    patch(ax, [0.5 2.5 2.5 0.5], searchWin(1) + [0 0 edgeTol edgeTol], [0.9 0.3 0.3], ...
        'FaceAlpha', 0.16, 'EdgeColor', 'none');
    yline(ax, searchWin(1), 'k:', 'LineWidth', 1);
    yline(ax, searchWin(2), 'k:', 'LineWidth', 1);
    set(ax, 'XTick', 1:2, 'XTickLabel', {'WT','Het'}, 'XLim', [0.5 2.5], ...
        'YLim', searchWin + [-12 12], 'FontSize', 7);
    if iA == 1, ylabel(ax, 'visual P2 latency (ms)', 'FontSize', 8); end
    title(ax, areaNames{iA}, 'FontWeight', 'normal', 'FontSize', 8.5);
    box(ax, 'off');
    if iA == 1
        text(ax, -0.32, 1.14, 'd', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
    end
end

% (e) percentage of sessions pinned to the lower edge
ax = nexttile(tl, 17, [1 4]); hold(ax, 'on');
axPct = ax;
pct = nan(4, 2);
for iA = 1:4
    for iG = 1:2
        gName = {'WT','Het'}; gName = gName{iG};
        L = lat.(gName)(:, iA);
        pct(iA, iG) = sum(L <= searchWin(1) + edgeTol) / numel(L) * 100;
    end
end
hb = bar(ax, pct, 'EdgeColor', 'none');
hb(1).FaceColor = colWT; hb(2).FaceColor = colHet;
for iA = 1:4
    for iG = 1:2
        gName = {'WT','Het'}; gName = gName{iG};
        L = lat.(gName)(:, iA);
        text(ax, iA + (iG-1.5)*0.29, pct(iA, iG) + 2.5, ...
            sprintf('%d/%d', sum(L <= searchWin(1)+edgeTol), numel(L)), ...
            'HorizontalAlignment', 'center', 'FontSize', 7);
    end
end
set(ax, 'XTick', 1:4, 'XTickLabel', areaNames, 'FontSize', 8, 'YLim', [0 70]);
ylabel(ax, sprintf('%% sessions with P2 peak\nwithin %d ms of the 100 ms edge', edgeTol), 'FontSize', 8);
legend(ax, {'WT','Het'}, 'Box', 'off', 'Location', 'northwest', 'FontSize', 7);
text(ax, -0.075, 1.12, 'e', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
title(ax, 'A peak at the window edge is censored, not advanced', 'FontWeight', 'normal', 'FontSize', 8.5);
box(ax, 'off');

title(tl, 'Conventional peak measures, and the censoring of the visual P2 latency', ...
    'FontWeight', 'bold', 'FontSize', 10);

% Never overwrite earlier figures: the whole-figure files and the single
% panels are first moved to Figures/FigS2/archive/<timestamp>/.
panelDir = fullfile(dirFigures, 'FigS2');
if ~exist(panelDir, 'dir'), mkdir(panelDir); end
oldFiles = [dir(fullfile(dirFigures, 'FigS4_peak_censoring.*')); dir(fullfile(panelDir, 'FigS2*.png')); dir(fullfile(panelDir, 'FigS2*.svg'))];
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
    mkdir(archiveDir);
    for k = 1:numel(oldFiles), movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir); end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end
figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), 'PaperPosition', [0 0 figPos(3:4)]);
print(fig, fullfile(dirFigures, 'FigS4_peak_censoring.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'FigS4_peak_censoring.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'FigS4_peak_censoring.pdf'), '-dpdf');

% Every subplot on its own, as SVG and PNG, for layout in Inkscape.  Each axes
% is copied with its legend; the panel letters are deleted from the copy
% because they are added in Inkscape.
% {axes, file name, width x height in cm}
panelList = {axWave(1,1), 'FigS2a1', [4.5 4]; axWave(1,2), 'FigS2a2', [4.5 4]; ...
             axWave(1,3), 'FigS2a3', [4.5 4]; axWave(1,4), 'FigS2a4', [4.5 4]; ...
             axWave(2,1), 'FigS2b1', [4.5 4]; axWave(2,2), 'FigS2b2', [4.5 4]; ...
             axWave(2,3), 'FigS2b3', [4.5 4]; axWave(2,4), 'FigS2b4', [4.5 4]; ...
             axLat(1), 'FigS2c1', [8 7]; axLat(2), 'FigS2c2', [8 9]; ...
             axP2(1), 'FigS2d1', [4 4.5]; axP2(2), 'FigS2d2', [4 4.5]; ...
             axP2(3), 'FigS2d3', [4 4.5]; axP2(4), 'FigS2d4', [4 4.5]; ...
             axPct, 'FigS2e', [12 5]};
for k = 1:size(panelList, 1)
    ax = panelList{k, 1}; sizeCm = panelList{k, 3};
    objs = ax;
    if ~isempty(ax.Legend), objs = [objs ax.Legend]; end %#ok<AGROW>
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 sizeCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    delete(findobj(ax2, 'Tag', 'panelLetter'));
    set(ax2, 'FontSize', 7, 'TitleFontSizeMultiplier', 1.1);         % one font size for every panel
    set(ax2, 'Units', 'normalized', 'OuterPosition', [0 0 1 1]);
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', sizeCm, 'PaperPosition', [0 0 sizeCm]);
    print(f2, fullfile(panelDir, [panelList{k, 2} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelDir, [panelList{k, 2} '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDir);

fprintf('\nWrote Results/FigS4_peak_censoring.csv and Figures/FigS4_peak_censoring.png/.svg/.pdf\n');
fprintf('=== done ===\n');
