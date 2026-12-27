% Fig1_design_overview.m
% -------------------------------------------------------------------------
% FIGURE 1: experimental design and representative raw EEG.
%
% Revision of 2026-12-05 (co-author meeting 2026-11-22):
%   - the AEP/VEP example traces (old panel e) are replaced by raw resting
%     EEG of every recorded area, Genotype x Area (2 x 4);
%   - the histology photo (old panel b) is deleted;
%   - the timeline, session structure and rig photo (old c, d) are replaced
%     by an experimental-design schematic drawn in BioRender (panel b, not
%     made here);
%   - every panel is exported on its own as SVG and PNG into Figures/Fig1/,
%     without panel letters (the layout is assembled in Inkscape).
%
% Panels written by this script
%   Fig1a          electrode montage (dorsal view, mm relative to bregma)
%   Fig1c1..c4     raw EEG, representative WT mouse:  PFC, SSC, AC, VC
%   Fig1c5..c8     raw EEG, representative Het mouse: PFC, SSC, AC, VC
%                  (Fig1c8 carries the shared scale bar)
%   Fig1c_preview  the 2 x 4 grid assembled with labels, for checking only
%
% Raw-trace rules (fixed before looking at any trace)
%   Source    : pre-stimulus resting block (basal1), Open Ephys raw, 2 kHz,
%               the sessions used in Fig5pre_prestim_basal_PSD.m.
%   Mouse     : per genotype, the session whose 8-channel log10 PSD
%               (1-100 Hz, 55-65 Hz excluded) has the smallest RMS distance
%               to the genotype median spectrum, i.e. a typical session.
%   Channels  : left hemisphere (chanNames 1-4); one row = one mouse, the
%               four areas recorded simultaneously.
%   Window    : 3-s stretches (after the 5-s edge trim, 0.5-s steps) are
%               clean when every displayed channel stays below the artefact
%               threshold of Fig5pre (median + 6 x MAD of the 2-s epoch
%               maxima) and below 6 x its whole-session robust SD.  Of the
%               clean windows, the one whose per-channel log SD is closest
%               to the session median is shown (a typical stretch).
%   Filtering : display only; 0.5 Hz 4th-order Butterworth high-pass and a
%               60 Hz IIR notch (Q = 100), both zero phase, as in Fig5pre.
%               No low-pass.
%   Scale     : one y range shared by all eight traces; no axes, one scale
%               bar (Fig1c8).
%
% Input : Results/derived/prestim_PSD.mat (cache of Fig5pre) and the raw
%         Data/raw/Pre-Stim_Basal/{WT,Het}/<session>/100_CH*.continuous
% Output: Figures/Fig1/Fig1*.svg/.png,
%         Results/Fig1_raw_trace_selection.csv (what was plotted)
%         (previous files are first moved to Figures/Fig1/archive/<timestamp>/)
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
assert(oeLoaderAvailable, 'Open Ephys analysis-tools not found, see config_project.m');

dirFig1 = fullfile(dirFigures, 'Fig1');
if ~exist(dirFig1, 'dir'), mkdir(dirFig1); end
% ---- archive the previous output (never overwrite old figures) -----------
% Every file already in Figures/Fig1 (and the old selection table) is moved
% to Figures/Fig1/archive/<yyyyMMdd_HHmmss>/ before the new panels are written.
oldFiles = dir(dirFig1);
oldFiles = oldFiles(~[oldFiles.isdir] & ~startsWith({oldFiles.name}, '.'));
selFile  = fullfile(dirResults, 'Fig1_raw_trace_selection.csv');
if ~isempty(oldFiles) || exist(selFile, 'file')
    dirArchive = fullfile(dirFig1, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
    mkdir(dirArchive);
    for f = 1:numel(oldFiles)
        movefile(fullfile(dirFig1, oldFiles(f).name), dirArchive);
    end
    if exist(selFile, 'file'), copyfile(selFile, dirArchive); end
    fprintf('Archived %d old files to %s\n', numel(oldFiles), dirArchive);
end
useLightTheme = ~isMATLABReleaseOlderThan('R2025a');   % newer releases may draw dark figures

% ---- (a) electrode montage --------------------------------------------------
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 6 5], 'Color', 'w');
if useLightTheme, theme(fig, 'light'); end
ax = axes(fig, 'Position', [0.02 0.02 0.96 0.90]); hold(ax, 'on');
th = linspace(0, 2*pi, 200);
plot(ax, 5.5*cos(th), -1.5 + 6.5*sin(th), 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
plot(ax, [0 0], [-8 5], ':', 'Color', [0.7 0.7 0.7]);                  % midline
plot(ax, [-5.5 5.5], [0 0], ':', 'Color', [0.7 0.7 0.7]);              % bregma line
text(ax, 5.3, 0.45, 'bregma', 'FontSize', 5.5, 'Color', [0.45 0.45 0.45], 'HorizontalAlignment', 'left');   % XDir is reversed: the text runs into the head
areaCol = [0.35 0.60 0.85; 0.30 0.65 0.35; 0.80 0.60 0.20; 0.85 0.30 0.25];   % PFC SSC AC VC
for ch = 1:8
    a = find(strcmp(areaNames, chanArea{ch}));
    % the drawing convention of the implant map: positive ML is drawn on the left
    scatter(ax, chanML(ch), chanAP(ch), 60, areaCol(a,:), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
    text(ax, chanML(ch), chanAP(ch), sprintf('%d', ch), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', 'FontSize', 5.5, 'Color', 'w', 'FontWeight', 'bold');
end
scatter(ax, refML, refAP, 40, 'k', 'filled'); text(ax, refML - 0.4, refAP - 0.9, 'Ref', 'FontSize', 5.5, 'HorizontalAlignment', 'center');
scatter(ax, gndML, gndAP, 40, [0.35 0.35 0.35], 'filled'); text(ax, gndML, gndAP + 0.9, 'Gnd', 'FontSize', 5.5, 'HorizontalAlignment', 'center');
% area labels are placed outside the outline, clear of the electrodes
for a = 1:4
    % reversed XDir: 'right' keeps the text clear of the leader line
    text(ax, 7.6, chanAP(a), areaNames{a}, 'Color', areaCol(a,:), 'FontWeight', 'bold', 'FontSize', 7, 'HorizontalAlignment', 'right');
    plot(ax, [7.4 chanML(a) + 0.55], [chanAP(a) chanAP(a)], 'Color', [areaCol(a,:) 0.5], 'LineWidth', 0.5);
end
set(ax, 'XDir', 'reverse', 'XLim', [-6.5 11.5], 'YLim', [-8.2 5.2], 'XTick', [], 'YTick', [], 'XColor', 'none', 'YColor', 'none');
title(ax, 'Epidural EEG montage', 'FontSize', 8);
savePanel(fig, dirFig1, 'Fig1a', figDPI);

% ---- (c) raw resting EEG: pick the representative sessions ---------------
C = load(fullfile(dirDerived, 'prestim_PSD.mat'), 'sessName', 'animalID', 'logPSD', 'faxis', 'qc', ...
    'oeChannels', 'madK');
fSel = C.faxis >= 1 & C.faxis <= 100 & ~(C.faxis >= 55 & C.faxis <= 65);
pickIdx = zeros(1, 2); pickDist = zeros(1, 2);
for g = 1:2
    idx = find(strcmp(cellstr(C.qc.genotype), genoNames{g}));
    Y = C.logPSD(idx, :, fSel);                       % session x channel x frequency
    med = median(Y, 1);
    d = sqrt(mean(reshape((Y - med).^2, numel(idx), []), 2));   % RMS distance to the median
    [pickDist(g), k] = min(d);
    pickIdx(g) = idx(k);
end

% ---- read, filter and cut the 3-s windows --------------------------------
fsRaw    = 2000;
edgeTrim = 5 * fsRaw;           % as Fig5pre: drop 5 s at both ends
epochLen = 2 * fsRaw;  epochHop = epochLen / 2;
winLen   = 3 * fsRaw;           % displayed stretch
winStep  = 0.5 * fsRaw;
chShow   = 1:4;                 % left PFC, SSC, AC, VC
[bz, bp, bk] = butter(4, 0.5 / (fsRaw/2), 'high');
sosHP = zp2sos(bz, bp, bk);
[bN, aN] = iirnotch(60 / (fsRaw/2), (60 / (fsRaw/2)) / 100);

traces = cell(1, 2);
sel = table('Size', [2 9], 'VariableTypes', {'string','string','string','double','double','double','double','double','double'}, ...
    'VariableNames', {'genotype','animal','session','psd_rms_distance','n_sessions_in_group', ...
                      'window_start_s','window_end_s','n_clean_windows','window_typicality_rms'});
for g = 1:2
    s = pickIdx(g);
    folder = fullfile(dirRaw, 'Pre-Stim_Basal', genoNames{g}, char(C.sessName(s)));
    X = [];
    for ch = 1:8
        x = load_open_ephys_data_faster(fullfile(folder, sprintf('100_CH%d.continuous', C.oeChannels(ch))));
        if isempty(X), X = zeros(8, numel(x)); end
        X(ch, :) = x(1:size(X, 2));
    end
    X = X(:, edgeTrim+1:end-edgeTrim)';                  % time x channel, uV
    X = X - mean(X, 1);
    Xhp = filtfilt(sosHP, 1, X);                         % same signal the artefact rule sees in Fig5pre
    Xdisp = filtfilt(bN, aN, Xhp);                       % display version (60 Hz notch)

    % artefact threshold exactly as in Fig5pre (per channel, on 2-s epochs)
    starts = 1:epochHop:(size(Xhp, 1) - epochLen + 1);
    peakAbs = zeros(numel(starts), 8);
    for e = 1:numel(starts), peakAbs(e, :) = max(abs(Xhp(starts(e):starts(e)+epochLen-1, :)), [], 1); end
    thr = median(peakAbs, 1) + C.madK * 1.4826 * mad(peakAbs, 1, 1);

    % candidate 3-s windows on the displayed channels: no channel crosses its
    % Fig5pre threshold, and no sample exceeds 6 x the channel's whole-session
    % robust SD (the MAD threshold alone let a burst through in WT171 AC_L)
    robSD = 1.4826 * mad(Xhp(:, chShow), 1, 1);
    wStarts = 1:winStep:(size(Xhp, 1) - winLen + 1);
    nW = numel(wStarts);
    wMax = zeros(nW, numel(chShow)); wSD = wMax;
    for w = 1:nW
        seg = Xhp(wStarts(w):wStarts(w)+winLen-1, chShow);
        wMax(w, :) = max(abs(seg), [], 1);
        wSD(w, :)  = std(seg, 0, 1);
    end
    ok = all(wMax <= thr(chShow), 2) & all(wMax <= 6 * robSD, 2);
    assert(any(ok), 'no clean 3-s window in %s', C.sessName(s));
    % the most typical clean window: per-channel log SD closest (RMS) to the
    % median over all clean windows of the session
    L = log(wSD); Lmed = median(L(ok, :), 1);
    dW = sqrt(mean((L - Lmed).^2, 2)); dW(~ok) = Inf;
    [~, k] = min(dW);
    w0 = wStarts(k);
    traces{g} = Xdisp(w0:w0+winLen-1, chShow);

    tStart = (edgeTrim + w0 - 1) / fsRaw;                % seconds from the start of the recording
    sel(g, :) = {genoNames{g}, C.animalID(s), C.sessName(s), pickDist(g), ...
                 sum(strcmp(cellstr(C.qc.genotype), genoNames{g})), tStart, tStart + winLen/fsRaw, sum(ok), dW(k)};
end
writetable(sel, fullfile(dirResults, 'Fig1_raw_trace_selection.csv'));
disp(sel)

% ---- draw the eight trace panels -------------------------------------------
tSec = (0:winLen-1) / fsRaw;
yLim = max(cellfun(@(T) max(abs(T(:))), traces)) * 1.05 * [-1 1];
cand = [50 100 200 250 500 1000];                        % scale bar: largest round value <= 40 % of the range
yBar = cand(find(cand <= 0.4 * diff(yLim), 1, 'last'));
if isempty(yBar), yBar = cand(1); end
xBar = 0.5;                                              % s
panelSize = [4.0 1.6];                                   % cm
n = 0;
for g = 1:2
    for a = 1:4
        n = n + 1;
        fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 panelSize], 'Color', 'w');
        if useLightTheme, theme(fig, 'light'); end
        ax = axes(fig, 'Position', [0.02 0.05 0.96 0.90]); hold(ax, 'on');
        plot(ax, tSec, traces{g}(:, a), 'Color', genoColors(g, :), 'LineWidth', 0.5);
        if n == 8                                        % shared scale bar, bottom right
            x1 = tSec(end); y0 = yLim(1) + 0.05 * diff(yLim);
            plot(ax, [x1 - xBar, x1], [y0 y0], 'k', 'LineWidth', 1);
            plot(ax, [x1 x1], [y0, y0 + yBar], 'k', 'LineWidth', 1);
            text(ax, x1 - xBar/2, y0, sprintf('%g ms', xBar*1000), 'FontSize', 6, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
            text(ax, x1 + 0.03, y0 + yBar/2, sprintf('%g \\muV', yBar), 'FontSize', 6, ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        end
        set(ax, 'XLim', [0 tSec(end) + 0.25], 'YLim', yLim, 'XColor', 'none', 'YColor', 'none', 'Color', 'none');
        savePanel(fig, dirFig1, sprintf('Fig1c%d', n), figDPI);
    end
end

% ---- preview of the assembled grid (not for the manuscript) ----------------
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 18 5], 'Color', 'w');
if useLightTheme, theme(fig, 'light'); end
tl = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for g = 1:2
    for a = 1:4
        ax = nexttile(tl); hold(ax, 'on');
        plot(ax, tSec, traces{g}(:, a), 'Color', genoColors(g, :), 'LineWidth', 0.5);
        set(ax, 'XLim', [0 tSec(end)], 'YLim', yLim, 'XColor', 'none', 'YColor', 'none');
        if g == 1, title(ax, areaNames{a}, 'FontSize', 8); end
        if g == 2 && a == 4                              % same scale bar as Fig1c8
            x1 = tSec(end); y0 = yLim(1) + 0.05 * diff(yLim);
            plot(ax, [x1 - xBar, x1], [y0 y0], 'k', 'LineWidth', 1);
            plot(ax, [x1 x1], [y0, y0 + yBar], 'k', 'LineWidth', 1);
        end
        if a == 1, gDisp = genoNames{g}; if strcmp(gDisp, 'Het'), gDisp = 'Mut'; end; text(ax, -0.05, 0.5, sprintf('%s\n%s', gDisp, sel.animal(g)), 'Units', 'normalized', ...
                'HorizontalAlignment', 'right', 'FontSize', 7, 'Color', genoColors(g, :)); end
    end
end
title(tl, sprintf('Preview only: y range %.0f to %.0f \\muV, scale bar %g \\muV / %g ms', yLim, yBar, xBar*1000), 'FontSize', 7);
savePanel(fig, dirFig1, 'Fig1c_preview', figDPI);

fprintf('Figure 1 panels saved to %s\n', dirFig1);

% ---- helpers -------------------------------------------------------------
function savePanel(fig, outDir, name, dpi)
% Save one panel as PNG and SVG and close it.
print(fig, fullfile(outDir, [name '.png']), '-dpng', sprintf('-r%d', dpi));
print(fig, fullfile(outDir, [name '.svg']), '-dsvg');
close(fig);
end
