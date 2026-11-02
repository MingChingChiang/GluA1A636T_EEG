% Fig1_design_overview.m
% -------------------------------------------------------------------------
% FIGURE 1: experimental design.
%
% Panels
%   a  electrode map (dorsal view, coordinates relative to bregma)
%   b  experimental timeline (implant, recovery, habituation, recordings)
%   c  one recording day: auditory -> visual -> basal
%   d  recording sessions per animal (which recordings each mouse contributed)
%   e  representative single-session responses of one WT and one Het mouse:
%      AEP in auditory cortex and VEP in visual cortex (trial averages)
%
% Input : Results/derived/session_table.mat (S0) and the ERP derived files
%         (S1) for panel e.
% Output: Figures/Fig1_design_overview.png/.svg
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'session_table.mat'), 'T');

fig = figure('Units', 'centimeters', 'Position', [2 2 17 14], 'Color', 'w');

% ---- (a) electrode map ----------------------------------------------------
% Axes are positioned manually (normalised figure units) because the panels
% have very different shapes; this is easier to control than a tiled layout.
ax = axes(fig, 'Position', [0.05 0.55 0.20 0.38]); hold(ax, 'on');
th = linspace(0, 2*pi, 200);
plot(ax, 5.5*cos(th), -1.5 + 6.5*sin(th), 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
plot(ax, [0 0], [-8 5], ':', 'Color', [0.7 0.7 0.7]);                  % midline
plot(ax, [-5.5 5.5], [0 0], ':', 'Color', [0.7 0.7 0.7]);              % bregma line
text(ax, -5.4, 0.4, 'bregma', 'FontSize', 5.5, 'Color', [0.45 0.45 0.45]);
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
labelY = [chanAP(1), chanAP(2), chanAP(3), chanAP(4)];
for a = 1:4
    text(ax, 7.6, labelY(a), areaNames{a}, 'Color', areaCol(a,:), 'FontWeight', 'bold', 'FontSize', 7, 'HorizontalAlignment', 'left');
    plot(ax, [7.4 chanML(a) + 0.55], [labelY(a) labelY(a)], 'Color', [areaCol(a,:) 0.5], 'LineWidth', 0.5);
end
set(ax, 'XDir', 'reverse', 'XLim', [-6.5 10.5], 'YLim', [-8.5 5.5], 'XTick', [], 'YTick', [], 'XColor', 'none', 'YColor', 'none');
title(ax, 'Epidural EEG montage', 'FontSize', 8);
text(ax, -0.06, 1.06, 'a', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);

% ---- (b) timeline ---------------------------------------------------------
ax = axes(fig, 'Position', [0.33 0.80 0.63 0.13]); hold(ax, 'on');
days = [1 8 11 13 18 20];
plot(ax, [1 20], [0 0], 'k', 'LineWidth', 1.2);
for k = 1:numel(days)
    plot(ax, days(k)*[1 1], [-0.12 0.12], 'k', 'LineWidth', 1.2);
    text(ax, days(k), 0.42, sprintf('D%d', days(k)), 'HorizontalAlignment', 'center', 'FontSize', 7);
end
% the phase labels sit under the line, each centred on its own interval
text(ax, 1,    -0.55, 'EEG implant',  'HorizontalAlignment', 'left',   'FontSize', 6.5);
text(ax, 4.5,  -0.30, 'Recovery',     'HorizontalAlignment', 'center', 'FontSize', 6.5, 'Color', [0.35 0.35 0.35]);
text(ax, 9.5,  -0.55, 'Habituation',  'HorizontalAlignment', 'center', 'FontSize', 6.5, 'Color', [0.35 0.35 0.35]);
text(ax, 16.5, -0.30, 'EEG recording days (1-4 per mouse)', 'HorizontalAlignment', 'center', 'FontSize', 6.5, 'Color', [0.35 0.35 0.35]);
set(ax, 'XLim', [0 21], 'YLim', [-0.8 0.7], 'XColor', 'none', 'YColor', 'none');
text(ax, -0.02, 1.15, 'b', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);

% ---- (c) one recording day ----------------------------------------------
ax = axes(fig, 'Position', [0.33 0.55 0.63 0.17]); hold(ax, 'on');
boxes = {sprintf('Head fixation\nacclimation\n15 min'), ...
         sprintf('Pre-stimulus\nresting state\n10 min'), ...
         sprintf('Auditory\n200 noise bursts\n80 dB, 100 ms\nISI 3 s'), ...
         sprintf('Visual\n200 LED flashes\n500 ms\nISI 3 s'), ...
         sprintf('Post-stimulus\nresting state\n10 min')};
gapLabel = {'', '', '2 min', '2 min'};   % interval before the next block
nBox = numel(boxes);
for k = 1:nBox
    x0 = (k-1)*2.6;
    rectangle(ax, 'Position', [x0 0 2.2 1], 'Curvature', 0.12, 'FaceColor', [0.94 0.94 0.94], 'EdgeColor', [0.5 0.5 0.5]);
    text(ax, x0 + 1.1, 0.5, boxes{k}, 'HorizontalAlignment', 'center', 'FontSize', 5.8);
    if k < nBox   % arrow to the next box, with the inter-block interval above it
        plot(ax, [x0+2.25 x0+2.5], [0.5 0.5], 'k', 'LineWidth', 0.8);
        plot(ax, x0+2.55, 0.5, 'k>', 'MarkerFaceColor', 'k', 'MarkerSize', 2.5);
        text(ax, x0 + 2.4, 1.1, gapLabel{k}, 'HorizontalAlignment', 'center', 'FontSize', 5, 'Color', [0.4 0.4 0.4]);
    end
end
set(ax, 'XLim', [-0.15 (nBox-1)*2.6 + 2.35], 'YLim', [-0.15 1.25], 'XColor', 'none', 'YColor', 'none');
title(ax, 'Structure of one recording session', 'FontSize', 8);
text(ax, -0.02, 1.12, 'c', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);

% ---- (d) session matrix ---------------------------------------------------
ax = axes(fig, 'Position', [0.11 0.07 0.22 0.38]); hold(ax, 'on');
animals = unique(T.animal, 'stable');
genoOfAnimal = strings(numel(animals), 1);
for a = 1:numel(animals), genoOfAnimal(a) = T.genotype{find(T.animal == animals(a), 1)}; end
[~, ord] = sortrows([double(genoOfAnimal == "Het"), (1:numel(animals))']);
animals = animals(ord); genoOfAnimal = genoOfAnimal(ord);
dsList = {'basal', 'AEP', 'VEP'};
for a = 1:numel(animals)
    for d = 1:3
        n = sum(T.animal == animals(a) & strcmp(T.dataset, dsList{d}));
        col = genoColors(1 + (genoOfAnimal(a) == "Het"), :);
        if n > 0
            % the number of sessions is written inside a coloured square
            rectangle(ax, 'Position', [d-0.38 a-0.38 0.76 0.76], 'FaceColor', [col 0.35], 'EdgeColor', col, 'LineWidth', 0.4);
            text(ax, d, a, sprintf('%d', n), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', 5, 'Color', col*0.7);
        end
    end
end
set(ax, 'YDir', 'reverse', 'YTick', 1:numel(animals), 'YTickLabel', animals, 'XTick', 1:3, 'XTickLabel', dsList, ...
    'YLim', [0.4 numel(animals) + 0.6], 'XLim', [0.4 3.6], 'FontSize', 5, 'TickLength', [0 0]);
title(ax, 'Sessions per mouse', 'FontSize', 8);
text(ax, -0.35, 1.04, 'd', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);

% ---- (e) representative sessions -----------------------------------------
W  = load(fullfile(dirDerived, 'ERP_features_WT_AEP.mat'),  'erp', 'sessionInfo');
H  = load(fullfile(dirDerived, 'ERP_features_Het_AEP.mat'), 'erp', 'sessionInfo');
Wv = load(fullfile(dirDerived, 'ERP_features_WT_VEP.mat'),  'erp', 'sessionInfo');
Hv = load(fullfile(dirDerived, 'ERP_features_Het_VEP.mat'), 'erp', 'sessionInfo');
sets = {W, H, Wv, Hv}; chsList = {areaChannels.AC, areaChannels.AC, areaChannels.VC, areaChannels.VC};
ttl = {'AEP, auditory cortex', 'VEP, visual cortex'}; xr = {[-50 400], [-50 650]};
panelX = [0.42 0.72];
for k = 1:2
    ax = axes(fig, 'Position', [panelX(k) 0.09 0.24 0.34]); hold(ax, 'on');
    for g = 1:2
        S = sets{(k-1)*2 + g};
        chs = chsList{(k-1)*2 + g};
        % pick the session whose early peak is closest to the group median,
        % i.e. a typical rather than an extreme example
        peaks = max(mean(double(S.erp(:, chs, tERPms >= 20 & tERPms <= 120)), 2), [], 3);
        [~, s] = min(abs(peaks - median(peaks)));
        wave = squeeze(mean(S.erp(s, chs, :), 2));
        tIn = tERPms >= xr{k}(1) & tERPms <= xr{k}(2);
        plot(ax, tERPms(tIn), wave(tIn), 'Color', genoColors(g,:), 'LineWidth', 0.9);
        text(ax, 0.97, 0.96 - 0.09*(g-1), sprintf('%s (%s)', genoNames{g}, S.sessionInfo.animal{s}), ...
            'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 6, 'Color', genoColors(g,:));
    end
    xline(ax, 0, 'k:'); yline(ax, 0, 'k:');
    if k == 2, xline(ax, 500, 'k:'); end        % LED offset
    set(ax, 'XLim', xr{k}, 'FontSize', 7);
    xlabel(ax, 'Time (ms)', 'FontSize', 7); ylabel(ax, 'Amplitude (\muV)', 'FontSize', 7);
    title(ax, ttl{k}, 'FontSize', 8);
    if k == 1, text(ax, -0.22, 1.05, 'e', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11); end
end

% ---- MANUALLY RE-LAID-OUT FIGURE --------------------------------------
% Figures/Fig1_design_overview.{svg,pdf,png} are a HAND-EDITED layout kept in
% Figures_manual/: panel a is the real montage drawing, b adds the histology
% (DAPI sections against atlas plates), c the timeline and d the session
% structure with the rig photo.  That content does not exist in this script,
% so writing here would destroy it.  Auto-generated output goes to
% Figures/auto/ instead.
dirAuto = fullfile(dirFigures, 'auto');
if ~exist(dirAuto, 'dir'), mkdir(dirAuto); end
print(fig, fullfile(dirAuto, 'Fig1_design_overview.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirAuto, 'Fig1_design_overview.svg'), '-dsvg');
print(fig, fullfile(dirAuto, 'Fig1_design_overview.pdf'), '-dpdf');
fprintf(['NOTE: Fig. 1 in Figures/ is a hand-edited layout (source in ' ...
         'Figures_manual/).\n      This run wrote to Figures/auto/ and did ' ...
         'not overwrite it.\n']);
fprintf('Figure 1 saved to %s\n', dirFigures);
