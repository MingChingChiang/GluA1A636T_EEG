% Fig2_AEP_VEP_plot.m
% -------------------------------------------------------------------------
% Draws manuscript FIGURE 3 (auditory and visual evoked potentials) from the
% results saved by Fig2_AEP_VEP.m.  No statistics are computed here, so the
% script runs in seconds.  See Fig2_AEP_VEP.m for the measures and models.
%
%   a1-a4  AEP grand averages per area (animal-level mean +/- SEM); the
%          measurement windows are shaded, black bars mark time points with
%          a significant genotype effect (time-resolved LMEM, q < 0.05)
%   b1-b4  the same for the VEP
%   c, d   genotype effect on the window means (AEP, VEP), 95 % CI, stars
%          from the corrected p values (Holm / BH, see Fig2_AEP_VEP.m)
%   e, f   window means per mouse, Tukey box plots (AEP, VEP)
%
% INPUT   Results/derived/plotdata_Fig3.mat (from Fig2_AEP_VEP.m)
% OUTPUT  Figures/Fig3/Fig3a1-a4, b1-b4, c, d, e, f .svg/.png, one file pair
%         per panel; earlier files are first moved to
%         Figures/Fig3/archive/<timestamp>/.  No window opens: every figure
%         is drawn invisibly and saved.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'plotdata_Fig3.mat'));

% The panels a-d are drawn on one hidden canvas and then each is copied into
% a figure of its own for export (step 3); the canvas itself is not saved.
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 26], 'Color', 'w');
% Layout from the user's sketch (2026-12-05): for each modality a 2 x 2 block
% of waveforms (one per area) with the tall window-mean forest plot to its
% right; below both, the per-mouse window means, AEP left and VEP right.
% The grid has 6 columns: waveforms take 2 columns, the forest 2 columns and
% 2 rows, panels e and f 3 columns each.
tl  = tiledlayout(fig, 5, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
waveTiles = [1 3 7 9; 13 15 19 21];        % tile of each area, AEP row 1, VEP row 2
forestTile = [5 17];
% 5 rows: AEP waveforms (1), AEP effects (2), VEP waveforms (3),
% VEP effects (4), and the per-mouse window means of both modalities (5).

for d = 1:2
    dataset = datasets{d};
    % results of Fig2_AEP_VEP.m for this dataset
    P = plotStore.(dataset);
    erpArea = P.erpArea; animalIdx = P.animalIdx; animalGeno = P.animalGeno;
    nAnimals = P.nAnimals; qTime = P.qTime; tTest = P.tTest;

    % ---- 1. Panels a, b: waveforms per area ---------------------------------

    for a = 1:4
        ax = nexttile(tl, waveTiles(d, a), [1 2]); hold(ax, 'on');
        animWave = nan(nAnimals, nSamples);
        for k = 1:nAnimals, animWave(k, :) = mean(erpArea(animalIdx == k, a, :), 1); end
        tIn = tERPms >= plotWin{d}(1) & tERPms <= plotWin{d}(2);
        % Shade the MEASUREMENT windows of the primary measure (the mean
        % signed potential), not the old peak-search windows.
        WS = winStore.(dataset);
        for w = 1:size(WS.lims, 1)
            patch(ax, [WS.lims(w,1) WS.lims(w,2) WS.lims(w,2) WS.lims(w,1)], ...
                [-1000 -1000 1000 1000], [0.90 0.90 0.94], 'EdgeColor', 'none');
        end
        hLine = gobjects(1, 2); yMin = inf; yMax = -inf;
        for g = 1:2
            sel = animalGeno == genoNames{g};
            m = mean(animWave(sel, :), 1); se = std(animWave(sel, :), 0, 1) / sqrt(sum(sel));
            fill(ax, [tERPms(tIn) fliplr(tERPms(tIn))], [m(tIn)+se(tIn) fliplr(m(tIn)-se(tIn))], genoColors(g,:), ...
                'FaceAlpha', 0.25, 'EdgeColor', 'none');
            hLine(g) = plot(ax, tERPms(tIn), m(tIn), 'Color', genoColors(g,:), 'LineWidth', 1.1);
            yMin = min(yMin, min(m(tIn) - se(tIn))); yMax = max(yMax, max(m(tIn) + se(tIn)));
        end
        % 2026-12-19 meeting: stimulus on and off.  Dotted lines at onset and
        % offset, and a black bar along the top of the axes for the time the
        % stimulus is on (white-noise burst 100 ms, LED 500 ms).
        if strcmp(dataset, 'AEP'), stimDur = stimDurAEP; else, stimDur = stimDurVEP; end
        xline(ax, 0, 'k:'); xline(ax, stimDur, 'k:'); yline(ax, 0, 'k:');
        yr = yMax - yMin;
        yl = [yMin - 0.18*yr, yMax + 0.15*yr];
        set(ax, 'XLim', plotWin{d}, 'YLim', yl, 'Layer', 'top');
        % stimulus bar just above the axes (outside the data area)
        plot(ax, [0 stimDur], (yl(2) + 0.04*diff(yl)) * [1 1], 'k-', 'LineWidth', 3, 'Clipping', 'off', 'Tag', 'stimBar');
        % Significant genotype effect (time-resolved LMEM, q < 0.05): one
        % thick black bar per run of significant time points, always in the
        % same row just above the x axis (option A of 2026-12-19).
        sig = qTime(a, :) < 0.05;
        if any(sig)
            yBar = yMin - 0.1*yr; dtT = median(diff(tTest));
            runEdges = diff([0 sig 0]); runOn = find(runEdges == 1); runOff = find(runEdges == -1) - 1;
            for r = 1:numel(runOn)
                plot(ax, [tTest(runOn(r)) - dtT/2, tTest(runOff(r)) + dtT/2], yBar * [1 1], 'k-', ...
                    'LineWidth', 2.5, 'Tag', 'sigBar');
            end
        end
        % title above the stimulus bar and the window labels
        title(ax, sprintf('%s %s', dataset, areaNames{a}), 'VerticalAlignment', 'bottom');
        ax.Title.Units = 'data'; ax.Title.Position(2) = yl(2) + 0.20*diff(yl);
        xlabel(ax, 'Time (ms)'); ylabel(ax, 'Amplitude (\muV)');
        text(ax, -0.28, 1.1, sprintf('%s%d', char('a' + 2*(d-1)), a), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 10, 'Tag', 'panelLetter');
        axWave(d, a) = ax;                   %#ok<SAGROW> % kept for the single-panel export
        if a <= 2
            % Label the measurement windows ABOVE the axes of the top row
            % (2026-12-19 meeting), centred on their shading.
            for w = 1:size(WS.lims, 1)
                text(ax, mean(WS.lims(w, :)), yl(2) + 0.08*diff(yl), strrep(WS.names{w}, 'Mean', ''), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                    'FontSize', 7, 'Color', [0.30 0.30 0.40], 'Clipping', 'off');
            end
        end
        if a == 4, legend(ax, hLine, {'WT', 'Mut'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 6.5); end
    end

    % ---- 2. Panels c, d: genotype effect on the WINDOW MEANS (primary) --------
    % This replaces the old peak-amplitude forest plot as the headline
    % statistic of the figure.
    WS = winStore.(dataset);
    axW = nexttile(tl, forestTile(d), [2 2]); hold(axW, 'on');
    axWin(d) = axW;                      %#ok<SAGROW> % kept so the stars can be added below
    % 2026-12-19 meeting: no colour code for the areas.  The area that
    % receives the stimulus (AC for sound, VC for light) is drawn black and
    % its name in bold; the other areas are grey.  Window blocks are
    % separated by a wider gap (gapW rows) and named above each block.
    recvArea = struct('AEP', 'AC', 'VEP', 'VC');
    % 2026-12-19 (later note): the plot is turned by 90 degrees, so the areas
    % run along the x axis and the Het - WT difference is on the y axis.
    nW = size(WS.lims, 1); gapW = 0.9;
    % x positions: 4 areas per window, one unit apart, plus an extra gap of
    % gapW units between windows
    xPosW = (1:4*nW) + gapW * floor((0:4*nW-1) / 4);
    i = 0; tickLab = cell(1, 4 * nW);
    for w = 1:nW
        for a = 1:4
            i = i + 1;
            if strcmp(areaNames{a}, recvArea.(dataset)), cA = [0 0 0]; tickLab{i} = ['\bf' areaNames{a}];
            else, cA = [0.60 0.60 0.60]; tickLab{i} = areaNames{a}; end
            errorbar(axW, xPosW(i), WS.est(a, w), WS.est(a, w) - WS.lo(a, w), WS.hi(a, w) - WS.est(a, w), ...
                'o', 'Color', cA, 'MarkerFaceColor', cA, ...
                'MarkerSize', 3.5, 'LineWidth', 0.9, 'CapSize', 3);
        end
    end
    yline(axW, 0, 'k:');
    % y range with room above the highest CI for the stars and window names
    yLo = min(WS.lo(:)); yHi = max(WS.hi(:)); ySpan = yHi - yLo;
    ylW = [yLo - 0.08*ySpan, yHi + 0.30*ySpan];
    for w = 1:nW
        text(axW, mean(xPosW((w-1)*4 + (1:4))), ylW(2), strrep(WS.names{w}, 'Mean', ''), ...
            'FontWeight', 'bold', 'FontSize', 7, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
        if w < nW, xline(axW, xPosW(w*4) + 0.5 + gapW/2, 'Color', [0.85 0.85 0.85]); end
    end
    set(axW, 'XTick', xPosW, 'XTickLabel', tickLab, 'TickLabelInterpreter', 'tex', 'XTickLabelRotation', 0, ...
        'XLim', [0.4, max(xPosW) + 0.6], 'YLim', ylW, 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
    ylabel(axW, {'Mut - WT mean potential', '(\muV, 95% CI)'}, 'FontSize', 7);
    text(axW, -0.06, 1.04, char('b' + 2*(d-1)), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');


end

% Significance stars from the corrected p values (Holm for the two early
% means in the receiving areas, BH for the rest; computed in Fig2_AEP_VEP.m).
for d = 1:2
    WS = winStore.(datasets{d});
    axW = axWin(d); hold(axW, 'on');
    nW = numel(WS.names); gapW = 0.9;
    % the same x positions as in step 6a
    xPosW = (1:4*nW) + gapW * floor((0:4*nW-1) / 4);
    ySpan = max(WS.hi(:)) - min(WS.lo(:));
    i = 0;
    for w = 1:numel(WS.names)
        for a = 1:4
            i = i + 1;
            if WS.adjP(a,w) < 0.001, st = '***'; elseif WS.adjP(a,w) < 0.01, st = '**'; elseif WS.adjP(a,w) < 0.05, st = '*'; else, st = ''; end
            if ~isempty(st)
                text(axW, xPosW(i), WS.hi(a,w) + 0.02*ySpan, st, 'FontSize', 11, 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom', 'Tag', 'star');
            end
        end
    end
end

% ---- 3. Every subplot on its own, as SVG and PNG --------------------------
% Never overwrite earlier figures: the single panels of manuscript Fig. 3 are
% first moved to Figures/Fig3/archive/<timestamp>/.
panelDir = fullfile(dirFigures, 'Fig3');
if ~exist(panelDir, 'dir'), mkdir(panelDir); end
oldFiles = [dir(fullfile(panelDir, 'Fig3*.png')); dir(fullfile(panelDir, 'Fig3*.svg'))];
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
    mkdir(archiveDir);
    for k = 1:numel(oldFiles), movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir); end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end

% Each axes is copied with its legend into a figure of its own; the panel
% letters are deleted from the copy because they are added in the layout.
% {axes, file name, width x height in cm}
% Final letters (2026-12-19): a sound traces, b light traces, c sound window
% means, d light window means; e, f are the box plots of step 4.
panelList = {axWave(1,1), 'Fig3a1', [4.5 4.6]; axWave(1,2), 'Fig3a2', [4.5 4.6]; ...
             axWave(1,3), 'Fig3a3', [4.5 4.6]; axWave(1,4), 'Fig3a4', [4.5 4.6]; ...
             axWave(2,1), 'Fig3b1', [4.5 4.6]; axWave(2,2), 'Fig3b2', [4.5 4.6]; ...
             axWave(2,3), 'Fig3b3', [4.5 4.6]; axWave(2,4), 'Fig3b4', [4.5 4.6]; ...
             axWin(1),    'Fig3c',  [7.4 5.5]; ...
             axWin(2),    'Fig3d',  [10.8 5.5]};
for k = 1:size(panelList, 1)
    ax = panelList{k, 1}; sizeCm = panelList{k, 3};
    objs = ax;
    if ~isempty(ax.Legend), objs = [objs ax.Legend]; end %#ok<AGROW>
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 sizeCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    delete(findobj(ax2, 'Tag', 'panelLetter'));
    % one font size for every stand-alone panel (the composite used larger
    % type for the waveforms), so the panels match when placed side by side
    set(ax2, 'FontSize', 8, 'TitleFontSizeMultiplier', 1.1);   % 2026-12-19: larger axis text
    if startsWith(panelList{k, 2}, 'Fig3a') || startsWith(panelList{k, 2}, 'Fig3b')
        % waveforms: fixed plot box with room above it for the stimulus bar,
        % the window labels and the title (2026-12-19)
        set(ax2, 'Units', 'centimeters', 'Position', [1.25 1.0 sizeCm(1)-1.45 sizeCm(2)-2.1]);
    elseif strcmp(panelList{k, 2}, 'Fig3c') || strcmp(panelList{k, 2}, 'Fig3d')
        % window means, areas on x: fixed plot box with room above it for the
        % window names, as in the box plots e, f; smaller area names so they
        % do not touch
        set(ax2, 'Units', 'centimeters', 'Position', [1.7 0.8 sizeCm(1)-1.9 sizeCm(2)-1.5]);
        ax2.XAxis.FontSize = 7;
    else
        set(ax2, 'Units', 'normalized', 'OuterPosition', [0 0 1 1]);
    end
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', sizeCm, 'PaperPosition', [0 0 sizeCm]);
    print(f2, fullfile(panelDir, [panelList{k, 2} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelDir, [panelList{k, 2} '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDir);
% ---- 4. Panels e, f: window means per mouse, scatter + box plot ----------
% Requested 2026-12-05 to compare with the dot + mean-bar style above.  For
% each genotype x area x window: the box spans the 25th-75th percentile of
% the animal means, the line inside it is the median, the whiskers reach the
% most extreme mouse within 1.5 x IQR of the box (Tukey; 2026-12-05, replacing
% 5th-95th percentiles, which 12-13 mice per group cannot estimate),
% and every mouse is drawn as a dot on top.  The
% significance stars are the same corrected values as in panels c, d.
% Outputs: Figures/Fig3/Fig3e.svg/.png (AEP), Fig3f.svg/.png (VEP), the final panels e, f.
rng(1);                                         % reproducible horizontal jitter
boxW = 0.26;                                    % box width (x units)
for d = 1:2
    ds = datasets{d}; WS = winStore.(ds);
    % width follows the number of windows (AEP 2, VEP 3) so the area names fit
    if d == 1, sizeCm = [7.4 5.5]; else, sizeCm = [10.8 5.5]; end
    f3 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 sizeCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f3, 'light'); end
    ax = axes(f3); hold(ax, 'on');
    xPos = 0; xtP = []; xtL = {}; winX = []; winTxt = {}; sepX = [];
    allVals = [];
    gapX = 0.9;                                  % extra space between window blocks (2026-12-19)
    for w = 1:numel(WS.names)
        if w > 1, sepX(end+1) = xPos + 0.5 + gapX/2; xPos = xPos + gapX; end %#ok<SAGROW>
        for a = 1:4
            xPos = xPos + 1;
            am = accumarray(WS.animalIdx, WS.winMean(:, a, w), [WS.nAnimals 1], @mean);
            allVals = [allVals; am]; %#ok<AGROW>
            for g = 1:2
                v = am(WS.animalGeno == genoNames{g});
                xc = xPos + (g - 1.5) * 0.36;
                % Tukey box plot: quartiles, median, and whiskers to the most extreme
                % animal within 1.5 x IQR of the box (Krzywinski & Altman 2014)
                qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                pc = [min(v(v >= qs(1) - 1.5*iq)), qs, max(v(v <= qs(3) + 1.5*iq))];
                col = genoColors(g, :);
                % whiskers (Tukey, 1.5 x IQR) with short caps
                plot(ax, [xc xc], [pc(1) pc(2)], '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, [xc xc], [pc(4) pc(5)], '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc + boxW/4*[-1 1], [pc(1) pc(1)], '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc + boxW/4*[-1 1], [pc(5) pc(5)], '-', 'Color', col, 'LineWidth', 0.8);
                % box (25th-75th percentile) and median
                patch(ax, xc + boxW/2*[-1 1 1 -1], [pc(2) pc(2) pc(4) pc(4)], col, ...
                    'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
                plot(ax, xc + boxW/2*[-1 1], [pc(3) pc(3)], '-', 'Color', col, 'LineWidth', 1.6);
                % one dot per mouse, same opacity for every dot
                scatter(ax, xc + (rand(numel(v),1)-0.5)*boxW*0.8, v, 6, col, 'filled', 'MarkerFaceAlpha', 0.6);
            end
            if WS.adjP(a,w) < 0.05
                if WS.adjP(a,w) < 0.001, st = '***'; elseif WS.adjP(a,w) < 0.01, st = '**'; else, st = '*'; end
                text(ax, xPos, max(am) + 0.05*range(am), st, 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom', 'FontSize', 11);
            end
            xtP(end+1) = xPos; %#ok<SAGROW>
            if strcmp(areaNames{a}, sensoryArea.(ds)), xtL{end+1} = ['\bf' areaNames{a}]; else, xtL{end+1} = areaNames{a}; end %#ok<SAGROW>
        end
        winX(end+1) = xPos - 1.5; winTxt{end+1} = strrep(WS.names{w}, 'Mean', ''); %#ok<SAGROW>
    end
    for k = 1:numel(sepX), xline(ax, sepX(k), 'Color', [0.85 0.85 0.85]); end
    yline(ax, 0, ':', 'Color', [0.6 0.6 0.6]);
    % 2026-12-19 (later note): a wider y range, so the boxes and whiskers do
    % not fill the whole height of the panel
    yl = [min(allVals) max(allVals)] + [-0.20 0.40] * range(allVals);
    % window names above their block (as in panels a-d); the box-plot key
    % (box = 25-75 %, line = median, whiskers = 1.5 x IQR) is in the legend
    for k = 1:numel(winX)
        text(ax, winX(k), yl(2), winTxt{k}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontSize', 8, 'FontWeight', 'bold', 'Clipping', 'off');
    end
    ylim(ax, yl);
    set(ax, 'XTick', xtP, 'XTickLabel', xtL, 'XLim', [0.4 xPos+0.6], 'FontSize', 8, 'TickDir', 'out', 'Box', 'off', ...
        'XTickLabelRotation', 0, 'TickLabelInterpreter', 'tex');
    ylabel(ax, 'Mean potential (\muV)');
    % same plot box as panels c, d (files Fig3b, Fig3d); smaller area names
    set(ax, 'Units', 'centimeters', 'Position', [1.7 0.8 sizeCm(1)-1.9 sizeCm(2)-1.5]);
    ax.XAxis.FontSize = 7;
    set(f3, 'PaperUnits', 'centimeters', 'PaperSize', sizeCm, 'PaperPosition', [0 0 sizeCm]);
    nm = sprintf('Fig3%s', char('e' + d - 1));   % final panels e, f (earlier files Fig3e_box, Fig3f_box)
    print(f3, fullfile(panelDir, [nm '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f3, fullfile(panelDir, [nm '.svg']), '-dsvg');
    close(f3);
end
fprintf('Box-plot versions of e and f saved to %s\n', panelDir);

close(fig);
