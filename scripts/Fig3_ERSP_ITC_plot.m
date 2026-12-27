% Fig3_ERSP_ITC_plot.m
% -------------------------------------------------------------------------
% Draws manuscript FIGURE 4 (evoked power, ERSP) and FIGURE 5 (phase locking,
% ITC) from the results saved by Fig3_ERSP_ITC.m.  No statistics are
% computed here, so the script runs in seconds.  See Fig3_ERSP_ITC.m for the
% measures, models and cluster test.
%
% Wavelet setting: set tfSource ('C15' primary, 'C30' or 'S1') before
% running, as for Fig3_ERSP_ITC.m; that script must have been run with the
% same setting.
%
% INPUT   Results/derived/plotdata_Fig4_5<sfx>.mat (from Fig3_ERSP_ITC.m)
% OUTPUT  Figures/Fig4[/sensitivity_<setting>]/Fig4*.svg/.png and
%         Figures/Fig5[/sensitivity_<setting>]/Fig5*.svg/.png, one file pair
%         per subplot, named by the final panel letters:
%           a1/a2 maps (sound/light), b1-b8 per-area box plots,
%           c1/c2 band x area t maps; Fig5d/Fig5e early gamma ITC.
%         Earlier files are first moved to <folder>/archive/<timestamp>/.
%         No window opens: every figure is drawn invisibly and saved.
% -------------------------------------------------------------------------
if exist('tfSource', 'var'), tfSourceKeep = tfSource; end
clearvars -except tfSourceKeep; clc; close all;
if exist('tfSourceKeep', 'var'), tfSource = tfSourceKeep; clear tfSourceKeep; else, tfSource = 'C15'; end
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
assert(ismember(tfSource, {'C15','C30','S1'}), 'tfSource must be C15, C30 or S1');
if strcmp(tfSource, 'C15'), sfx = ''; else, sfx = ['_' tfSource]; end
% Final figure numbers (2026-12-19): the evoked-power (ERSP) panels go to
% Figures/Fig4 and the phase-locking (ITC) panels to Figures/Fig5.  File
% names follow the final panel letters of each figure:
%   a1, a2   Het - WT time-frequency map (1 = sound/AC, 2 = light/VC)
%   b1-b8    per-area band box plots (b1-b4 sound, b5-b8 light; PFC SSC AC VC)
%   c1, c2   band x area t map (areas on y, bands on x)
%   Fig5d, Fig5e  early-window gamma ITC (sound, light)
panelDir4 = fullfile(dirFigures, 'Fig4');
panelDir5 = fullfile(dirFigures, 'Fig5');
if ~strcmp(tfSource, 'C15')
    panelDir4 = fullfile(panelDir4, ['sensitivity_' tfSource]);
    panelDir5 = fullfile(panelDir5, ['sensitivity_' tfSource]);
end
if ~exist(panelDir4, 'dir'), mkdir(panelDir4); end
if ~exist(panelDir5, 'dir'), mkdir(panelDir5); end
fprintf('Fig. 4/5 panels, wavelet setting %s\n', tfSource);
load(fullfile(dirDerived, sprintf('plotdata_Fig4_5%s.mat', sfx)));
rng(rngState);                               % same dot jitter as before the split
% Blue-to-yellow colormap for every heatmap (parula, as in Jhong et al. 2026
% Fig. 1f).  The colour limits are symmetric about zero, so zero difference
% (or t = 0) always sits at the middle of the scale (green).
cmDiff = parula(256);

% ---- 1. Draw the panels ---------------------------------------------------
% The panels are drawn on one hidden canvas and then each is copied into a
% figure of its own for export (step 3); the canvas itself is not saved.
% Two blocks, power above and phase locking below, each holding the Het - WT
% map of the receiving area and the band x area summary under it; auditory
% left, visual right.  Panel e (early-window gamma ITC) spans the bottom.
% 21 rows: block 1 = rows 1-7 (map 1-4, summary 5-7), spacer 8, block 2 =
% rows 9-15, spacer 16, panel e = rows 17-21.
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 22], 'Color', 'w');
% MATLAB R2025a+ can draw figures in a dark theme (dark text, black axes);
% force the light theme so the printed figure looks the same in every release.
if ~isMATLABReleaseOlderThan('R2025a'), theme(fig, 'light'); end
tl  = tiledlayout(fig, 21, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
blockRow  = [1 9];
colTitle  = {'Auditory stimulation, auditory cortex', 'Visual stimulation, visual cortex'};
mapTitle  = {'Mut - WT evoked power', 'Mut - WT phase locking'};
mapCLim   = {[-2 2], [-0.15 0.15]};
mapLabel  = {'\Delta ERSP (dB)', '\Delta ITC'};
letters   = {'a', 'b'; 'c', 'd'};          % block x (map, summary)
panelList = cell(0, 6);                    % axes, file name, colour-bar label, size (cm), y tick labels, y label

for m = 1:2
    r0 = blockRow(m);
    for d = 1:2
        S = mapStore{d, m};
        % Het - WT map with the significant clusters outlined
        ax = nexttile(tl, (r0 - 1) * 2 + d, [4 1]);
        imagesc(ax, S.t, S.f, S.diff); axis(ax, 'xy');
        colormap(ax, cmDiff); clim(ax, mapCLim{m}); hold(ax, 'on');
        % 2026-12-19 meeting: one fixed outline style in every power and
        % phase-locking map (solid black, 0.8 pt).  Clusters with p < 0.05 and
        % clusters with 0.05 <= p < 0.10 share the style; the latter carry
        % their cluster p value as text, so no line style has to be decoded.
        if any(S.mask(:) | S.trend(:))
            contour(ax, S.t, S.f, double(S.mask | S.trend), [0.5 0.5], 'k-', 'LineWidth', 0.8);
        end
        for c = 1:size(S.trendLab, 1)
            text(ax, S.trendLab(c, 1), min(S.trendLab(c, 2), 94), sprintf('p = %.3f', S.trendLab(c, 3)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 6);
        end
        % Stimulus on and off: dotted lines at onset and offset, and a black
        % bar above the map for the time the stimulus is on (white-noise
        % burst 100 ms, LED 500 ms).
        if d == 1, stimDur = stimDurAEP; else, stimDur = stimDurVEP; end
        xline(ax, 0, 'k:'); xline(ax, stimDur, 'k:');
        ylim(ax, [min(S.f) 100]);
        plot(ax, [0 stimDur], [103 103], 'k-', 'LineWidth', 3, 'Clipping', 'off');
        panelList(end+1, :) = {ax, sprintf('Fig%da%d', 3 + m, d), mapLabel{m}, [8.5 6.5], {}, 'Frequency (Hz)'}; %#ok<SAGROW>
        set(ax, 'FontSize', 7, 'TickDir', 'out', 'YTick', 0:20:100);
        xlabel(ax, 'Time (ms)', 'FontSize', 7);
        if d == 1, ylabel(ax, 'Frequency (Hz)', 'FontSize', 7); end
        if d == 2, cb = colorbar(ax); cb.FontSize = 6; cb.Label.String = mapLabel{m}; end
        % The top row carries the column header (modality and area) above the
        % map title.
        if m == 1
            title(ax, {['\bf' colTitle{d}], ['\rm' mapTitle{m}]}, 'FontSize', 7.5);
        else
            title(ax, mapTitle{m}, 'FontSize', 7.5, 'FontWeight', 'normal');
        end
        % lift the title so the stimulus bar fits between it and the map
        ax.Title.VerticalAlignment = 'bottom'; ax.Title.Units = 'data'; ax.Title.Position(2) = 106;
        if d == 1
            text(ax, -0.22, 1.09, letters{m, 1}, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
        end

        % band x area LMEM t map, delta at the bottom
        ax = nexttile(tl, (r0 + 4 - 1) * 2 + d, [3 1]);
        % 2026-12-19 meeting: frequency bands on the x axis (delta left),
        % areas on the y axis (PFC top), as in Fig. 2c.
        imagesc(ax, tSummary(:, :, m, d)'); axis(ax, 'ij');
        panelList(end+1, :) = {ax, sprintf('Fig%dc%d', 3 + m, d), 't (Mut vs WT)', [8.5 6.5], areaNames, ''}; %#ok<SAGROW>
        colormap(ax, cmDiff); clim(ax, [-5 5]); hold(ax, 'on');
        for b = 1:nBands, for a = 1:4
            if qSummary(b, a, m, d) < 0.05
                text(ax, b, a + 0.12, '*', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                    'FontSize', 12, 'FontWeight', 'bold');
            end
        end, end
        set(ax, 'YTick', 1:4, 'YTickLabel', areaNames, 'XTick', 1:nBands, 'XTickLabel', bandTicks, ...
            'XTickLabelRotation', 0, 'TickLength', [0 0], 'FontSize', 6.5);
        if d == 2, set(ax, 'YTickLabel', []); cb = colorbar(ax); cb.FontSize = 6; cb.Label.String = 't (Mut vs WT)'; end
        if d == 1
            text(ax, -0.22, 1.10, letters{m, 2}, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
        end
    end
end

% Panels e (auditory) and f (visual): early-window gamma ITC, one dot per
% mouse.  The area that receives the stimulus is drawn solid because only it
% is in the confirmatory family.
eLetters = {'e', 'f'};
for d = 1:2
    axF = nexttile(tl, (17 - 1) * 2 + d, [5 1]);
    hold(axF, 'on');
    E = earlyITC.(datasets{d});
    xPos = 0; xtickPos = []; xtickLab = {};
    for a = 1:4
        for bb = 1:numel(E.bands)
            xPos = xPos + 1;
            am = accumarray(E.animalIdx, E.itc(:, a, bb), [E.nAnimals 1], @mean);
            isH = E.animalGeno == "Het";
            alph = 0.25; if strcmp(areaNames{a}, E.primary), alph = 0.8; end
            % 2026-12-17: Tukey box plot per genotype (as Fig. 2d, e and Fig. 3e, f):
            % box = 25-75%, line = median, whiskers to the most extreme mouse
            % within 1.5 x IQR of the box.  Areas outside the confirmatory
            % family are drawn faint.
            lineAlph = 0.35; if strcmp(areaNames{a}, E.primary), lineAlph = 1; end
            boxW = 0.26;
            for g = 1:2
                if g == 1, v = am(~isH); col = colWT; xc = xPos - 0.17;
                else,      v = am( isH); col = colHet; xc = xPos + 0.17; end
                qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                pc = [min(v(v >= qs(1) - 1.5 * iq)), qs, max(v(v <= qs(3) + 1.5 * iq))];
                plot(axF, xc * [1 1], pc([1 2]), '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                plot(axF, xc * [1 1], pc([4 5]), '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                plot(axF, xc + boxW/4*[-1 1], [pc(1) pc(1)], '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                plot(axF, xc + boxW/4*[-1 1], [pc(5) pc(5)], '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                patch(axF, xc + boxW/2*[-1 1 1 -1], [pc(2) pc(2) pc(4) pc(4)], col, ...
                    'FaceAlpha', 0.15 * lineAlph, 'EdgeColor', col, 'EdgeAlpha', lineAlph, 'LineWidth', 0.8);
                plot(axF, xc + boxW/2*[-1 1], [pc(3) pc(3)], '-', 'Color', [col lineAlph], 'LineWidth', 1.6);
                scatter(axF, xc + (rand(numel(v), 1) - 0.5) * boxW * 0.8, v, 9, col, 'filled', 'MarkerFaceAlpha', alph);
            end
            if E.adjP(a, bb) < 0.05
                if E.adjP(a, bb) < 0.001, st = '***'; elseif E.adjP(a, bb) < 0.01, st = '**'; else, st = '*'; end
                text(axF, xPos, max(am) + 0.06*range(am), st, 'HorizontalAlignment', 'center', 'FontSize', 9);
            end
            if strcmp(E.bands{bb}, 'lowGamma'), bs = 'low-\gamma'; else, bs = 'high-\gamma'; end
            xtickPos(end+1) = xPos;                                  %#ok<SAGROW>
            xtickLab{end+1}  = sprintf('%s %s', areaNames{a}, bs);   %#ok<SAGROW>
        end
    end
    set(axF, 'XTick', xtickPos, 'XTickLabel', xtickLab, 'XLim', [0.4 xPos+0.6], ...
        'FontSize', 6.5, 'TickLabelInterpreter', 'tex', 'XTickLabelRotation', 45);
    if d == 1, ylabel(axF, 'ITC (early window)', 'FontSize', 7); end
    title(axF, sprintf('%s  %g-%g ms', datasets{d}, earlyWin{d}(1), earlyWin{d}(2)), 'FontSize', 7.5);
    text(axF, -0.15, 1.10, eLetters{d}, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
    box(axF, 'off');
    panelList(end+1, :) = {axF, ['Fig5' char('c' + d)], '', [8.5 6.5], {}, 'ITC (early window)'}; %#ok<SAGROW>
end

% Panels Fig4d (auditory) and Fig4e (visual): early-window gamma ERSP (dB),
% one dot per mouse, EXACT same visual style and dimensions as Fig5d/Fig5e.
if exist('earlyERSP', 'var')
    figEarlyE = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 6.5], 'Color', 'w');
    if ~isMATLABReleaseOlderThan('R2025a'), theme(figEarlyE, 'light'); end
    tlE = tiledlayout(figEarlyE, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for d = 1:2
        axE = nexttile(tlE, d);
        hold(axE, 'on');
        E = earlyERSP.(datasets{d});
        xPos = 0; xtickPos = []; xtickLab = {};
        for a = 1:4
            for bb = 1:numel(E.bands)
                xPos = xPos + 1;
                am = accumarray(E.animalIdx, E.ersp(:, a, bb), [E.nAnimals 1], @mean);
                isH = E.animalGeno == "Het";
                alph = 0.25; if strcmp(areaNames{a}, E.primary), alph = 0.8; end
                lineAlph = 0.35; if strcmp(areaNames{a}, E.primary), lineAlph = 1; end
                boxW = 0.26;
                for g = 1:2
                    if g == 1, v = am(~isH); col = colWT; xc = xPos - 0.17;
                    else,      v = am( isH); col = colHet; xc = xPos + 0.17; end
                    qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                    pc = [min(v(v >= qs(1) - 1.5 * iq)), qs, max(v(v <= qs(3) + 1.5 * iq))];
                    plot(axE, xc * [1 1], pc([1 2]), '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                    plot(axE, xc * [1 1], pc([4 5]), '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                    plot(axE, xc + boxW/4*[-1 1], [pc(1) pc(1)], '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                    plot(axE, xc + boxW/4*[-1 1], [pc(5) pc(5)], '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                    patch(axE, xc + boxW/2*[-1 1 1 -1], [pc(2) pc(2) pc(4) pc(4)], col, ...
                        'FaceAlpha', 0.15 * lineAlph, 'EdgeColor', col, 'EdgeAlpha', lineAlph, 'LineWidth', 0.8);
                    plot(axE, xc + boxW/2*[-1 1], [pc(3) pc(3)], '-', 'Color', [col lineAlph], 'LineWidth', 1.6);
                    scatter(axE, xc + (rand(numel(v), 1) - 0.5) * boxW * 0.8, v, 9, col, 'filled', 'MarkerFaceAlpha', alph);
                end
                if E.adjP(a, bb) < 0.05
                    if E.adjP(a, bb) < 0.001, st = '***'; elseif E.adjP(a, bb) < 0.01, st = '**'; else, st = '*'; end
                    text(axE, xPos, max(am) + 0.06*range(am), st, 'HorizontalAlignment', 'center', 'FontSize', 9);
                end
                if strcmp(E.bands{bb}, 'lowGamma'), bs = 'low-\gamma'; else, bs = 'high-\gamma'; end
                xtickPos(end+1) = xPos;                                  %#ok<SAGROW>
                xtickLab{end+1}  = sprintf('%s %s', areaNames{a}, bs);   %#ok<SAGROW>
            end
        end
        yline(axE, 0, ':', 'Color', [0.6 0.6 0.6]);
        set(axE, 'XTick', xtickPos, 'XTickLabel', xtickLab, 'XLim', [0.4 xPos+0.6], ...
            'FontSize', 6.5, 'TickLabelInterpreter', 'tex', 'XTickLabelRotation', 45);
        ylabel(axE, 'ERSP (dB, early window)', 'FontSize', 7);
        title(axE, sprintf('%s  %g-%g ms', datasets{d}, earlyWin{d}(1), earlyWin{d}(2)), 'FontSize', 7.5);
        box(axE, 'off');
        panelList(end+1, :) = {axE, ['Fig4' char('c' + d)], '', [8.5 6.5], {}, 'ERSP (dB, early window)'}; %#ok<SAGROW>
    end
end

% ---- 2. Quantification of the band x area summaries (2026-12-19) -------
% The meeting asked for the numbers behind the heatmaps of panels b and d,
% in every area: one box plot per area, frequency bands on the x axis, WT
% and Het side by side, one dot per mouse (mean over that mouse's
% sessions).  The stars repeat the q_FDR of the heatmap cell (LMEM on
% sessions, see step 2), so the boxes and the heatmap tell the same story.
% Files: Fig4g1-g4 ERSP auditory, Fig4h1-h4 ERSP visual, Fig4i1-i4 ITC
% auditory, Fig4j1-j4 ITC visual (1-4 = PFC, SSC, AC, VC).  Areas share one
% y range within a file group so they can be compared by eye.
quantLetters = {'g', 'h'; 'i', 'j'};          % measure (ERSP, ITC) x dataset (AEP, VEP)
quantFigs = gobjects(0); quantNames = {};
for m = 1:2
    for d = 1:2
        F = featStore.(datasets{d});
        if m == 1, vals = F.erspBand; yLab = 'Evoked power (dB)'; else, vals = F.itcBand; yLab = 'ITC'; end
        [aList, ~, aIdx] = unique(F.info.animal, 'stable');
        aGeno = strings(numel(aList), 1);
        for k = 1:numel(aList), aGeno(k) = F.info.genotype{find(aIdx == k, 1)}; end
        isHa = aGeno == "Het";
        % animal means: animals x areas x bands
        am = nan(numel(aList), 4, nBands);
        for a = 1:4, for b = 1:nBands
            am(:, a, b) = accumarray(aIdx, vals(:, a, b), [numel(aList) 1], @mean);
        end, end
        yr = [min(am(:)) max(am(:))]; yr = yr + [-0.05 0.15] * range(yr);
        mName = ["ERSP", "ITC"];
        for a = 1:4
            fq = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 6.0 5.0]);
            if ~isMATLABReleaseOlderThan('R2025a'), theme(fq, 'light'); end
            axQ = axes(fq, 'Units', 'centimeters', 'Position', [1.3 1.3 4.5 3.1]); hold(axQ, 'on');
            boxW = 0.30;
            for b = 1:nBands
                for g = 1:2
                    if g == 1, v = am(~isHa, a, b); col = colWT; xc = b - 0.19;
                    else,      v = am( isHa, a, b); col = colHet; xc = b + 0.19; end
                    qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                    pc = [min(v(v >= qs(1) - 1.5 * iq)), qs, max(v(v <= qs(3) + 1.5 * iq))];
                    plot(axQ, xc * [1 1], pc([1 2]), '-', 'Color', col, 'LineWidth', 0.6);
                    plot(axQ, xc * [1 1], pc([4 5]), '-', 'Color', col, 'LineWidth', 0.6);
                    patch(axQ, xc + boxW/2*[-1 1 1 -1], [pc(2) pc(2) pc(4) pc(4)], col, ...
                        'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.6);
                    plot(axQ, xc + boxW/2*[-1 1], [pc(3) pc(3)], '-', 'Color', col, 'LineWidth', 1.2);
                    scatter(axQ, xc + (rand(numel(v), 1) - 0.5) * boxW * 0.7, v, 6, col, 'filled', 'MarkerFaceAlpha', 0.7);
                end
                row = F.res.measure == mName(m) & F.res.area == areaNames{a} & F.res.band == bandNames{b};
                qv = F.res.q_FDR(row);
                if qv < 0.05
                    if qv < 0.001, st = '***'; elseif qv < 0.01, st = '**'; else, st = '*'; end
                    text(axQ, b, max(am(:, a, b)) + 0.04 * range(yr), st, 'HorizontalAlignment', 'center', ...
                        'VerticalAlignment', 'bottom', 'FontSize', 10);
                end
            end
            if m == 1, yline(axQ, 0, ':', 'Color', [0.6 0.6 0.6]); end
            set(axQ, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'XLim', [0.4 nBands + 0.6], 'YLim', yr, ...
                'FontSize', 6.5, 'TickDir', 'out', 'XTickLabelRotation', 0);
            box(axQ, 'off');
            ylabel(axQ, yLab, 'FontSize', 7);
            % the area that receives the stimulus (AC for sound, VC for light)
            % is named in bold, the others in normal weight
            if strcmp(areaNames{a}, primaryArea{d}), tw = 'bold'; else, tw = 'normal'; end
            title(axQ, areaNames{a}, 'FontSize', 7.5, 'FontWeight', tw);
            quantFigs(end+1) = fq; %#ok<SAGROW>
            quantNames{end+1} = sprintf('Fig%db%d', 3 + m, a + 4*(d - 1)); %#ok<SAGROW>
        end
    end
end

% ---- 3. Export -------------------------------------------------------------
% Never overwrite earlier figures (standing rule, 2026-12-05): move every
% existing file of these panels into <figure folder>/archive/<timestamp>/
% before writing the new ones.
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
oldFiles = dir(fullfile(panelDir4, 'Fig4*.*'));
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir4, 'archive', stamp); mkdir(archiveDir);
    for k = 1:numel(oldFiles)
        movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir);
    end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end
oldFiles = dir(fullfile(panelDir5, 'Fig5*.*'));
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir5, 'archive', stamp); mkdir(archiveDir);
    for k = 1:numel(oldFiles)
        movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir);
    end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end

% Every subplot on its own, as SVG and PNG.
for k = 1:size(panelList, 1)
    % Fig4* files go to the Fig. 4 folder, Fig5* files to the Fig. 5 folder
    if panelList{k, 2}(4) == '4', panelDir = panelDir4; else, panelDir = panelDir5; end
    exportPanel(panelList{k, 1}, panelDir, panelList{k, 2}, panelList{k, 3}, panelList{k, 4}, ...
        panelList{k, 5}, panelList{k, 6}, figDPI);
end
fprintf('%d panels saved to %s and %s\n', size(panelList, 1), panelDir4, panelDir5);
for k = 1:numel(quantFigs)
    if quantNames{k}(4) == '4', panelDir = panelDir4; else, panelDir = panelDir5; end
    set(quantFigs(k), 'PaperUnits', 'centimeters', 'PaperSize', [6.0 5.0], 'PaperPosition', [0 0 6.0 5.0]);
    print(quantFigs(k), fullfile(panelDir, [quantNames{k} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(quantFigs(k), fullfile(panelDir, [quantNames{k} '.svg']), '-dsvg');
    close(quantFigs(k));
end
fprintf('%d quantification panels saved to %s and %s\n', numel(quantFigs), panelDir4, panelDir5);
close(fig);
if exist('figEarlyE', 'var'), close(figEarlyE); end

% =========================================================================
function exportPanel(ax, outDir, name, cbLabel, sizeCm, yTickLab, yLab, dpi)
% Copy one axes into its own figure and save it as .svg and .png.
f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 sizeCm]);
if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % see the main figure
ax2 = copyobj(ax, f2);
delete(findobj(ax2, 'Tag', 'panelLetter'));          % letters are added in Inkscape
colormap(ax2, colormap(ax));
% the right-hand column of the composite drops shared y labels; restore them
if ~isempty(yTickLab)
    % band x area heatmaps (b, d): no axis equal/square, so the 4 x 6 cells
    % fill the same plot box as the other panels
    set(ax2, 'YTickLabel', yTickLab);
    axis(ax2, 'normal');
end
if ~isempty(yLab), ylabel(ax2, yLab, 'FontSize', 7); end
% 2026-12-17: every panel on an 85 x 65 mm canvas with the plot box fixed at
% 46 x 40 mm, 19 mm from the left and 15 mm from the bottom, so labels and
% colour bars never change the size of the box.  The colour bar sits at a
% fixed place right of the box.
if ~isempty(cbLabel)
    cb = colorbar(ax2); cb.FontSize = 6; cb.Label.String = cbLabel;
    % MATLAB has no 'millimeters' unit for axes or colour bars; the same
    % positions in cm: [67 15 3 40] mm
    cb.Units = 'centimeters';
    cb.Position = [6.7, 1.5, 0.3, 4.0];
end
ax2.Units = 'centimeters';
ax2.Position = [1.9, 1.5, 4.6, 4.0];      % [19 15 46 40] mm; set after the colour bar, which can move the axes
set(f2, 'PaperUnits', 'centimeters', 'PaperSize', sizeCm, 'PaperPosition', [0 0 sizeCm]);
print(f2, fullfile(outDir, [name '.png']), '-dpng', sprintf('-r%d', dpi));
print(f2, fullfile(outDir, [name '.svg']), '-dsvg');
close(f2);
end
