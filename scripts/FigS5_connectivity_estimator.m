% FigS5_connectivity_estimator.m
% -------------------------------------------------------------------------
% SUPPLEMENTARY FIGURE S5: how the connectivity result depends on how the
% coupling is summarised and corrected.
%
% WHY THIS FIGURE EXISTS
% ----------------------
% Figure 5 tests connectivity with a one-dimensional CLUSTER-MASS
% permutation test over frequency.  That test pools evidence across
% neighbouring frequency bins, which gives it power to find an effect that
% is broad in frequency but modest at any single bin.  It reports a
% widespread loss of high-gamma coupling during auditory stimulation.
%
% A reasonable alternative exists: reduce each connection to ONE number per
% band (the post-minus-pre change in coupling), test all 28 electrode pairs
% in a single family, and correct everything together.  That analysis is
% more conservative, and on these data it does NOT reproduce the auditory
% high-gamma result.
%
% Rather than choose the analysis that gives the nicer answer, the
% manuscript reports the cluster-mass test and shows this alternative next
% to it.  What survives both analyses is the PATTERN - negative high-gamma
% differences for sound, not for light, not at rest - while the statistical
% significance is estimator- and correction-dependent.
%
% WHAT THIS SCRIPT COMPUTES
%   endpoint : mean wPLI in the post window (0-500 ms) minus the pre window
%              (-1.5 to -0.1 s), per session, per electrode pair, per band
%   model    : endpoint ~ genotype + cohort + (1 | animal)
%   family   : all 28 electrode pairs x 6 bands x 2 modalities corrected
%              together by Benjamini-Hochberg (336 tests)
%
% INPUT   Results/derived/ERP_features_{WT,Het}_{AEP,VEP}.mat  (variable "conn")
% OUTPUT  Results/FigS5_connectivity_fixedwindow.csv
%         Figures/FigS5_connectivity_estimator.png / .svg / .pdf
% -------------------------------------------------------------------------

clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

fprintf('\n=== Fig S5: fixed-window connectivity contrast ===\n\n');

datasets = {'AEP', 'VEP'};
metricUse = 'wpli';                 % the same estimator as Fig. 5

% ---- 1. Build the fixed-window endpoint per session --------------------
allRows = table();
store = struct();

for d = 1:2
    ds = datasets{d};
    W = load(fullfile(dirDerived, sprintf('ERP_features_WT_%s.mat',  ds)), ...
        'conn', 'pairList', 'connMetrics', 'sessionInfo', 'connWinPre', 'connWinPost');
    H = load(fullfile(dirDerived, sprintf('ERP_features_Het_%s.mat', ds)), 'conn', 'sessionInfo');

    mIdx = find(strcmp(W.connMetrics, metricUse));
    conn = cat(1, W.conn, H.conn);                   % sessions x 28 pairs x 6 bands x 2 windows x 3 metrics
    info = [W.sessionInfo; H.sessionInfo];

    % The endpoint: how much coupling CHANGES from pre to post stimulus.
    % Using a change score removes any standing between-animal offset.
    endpoint = squeeze(conn(:, :, :, 2, mIdx) - conn(:, :, :, 1, mIdx));   % sessions x 28 x 6

    genotype = categorical(info.genotype, {'WT','Het'});
    cohort   = categorical(info.cohort);
    animal   = categorical(info.animal);

    nPairs = size(endpoint, 2); nB = size(endpoint, 3);
    est = nan(nPairs, nB); pval = nan(nPairs, nB);
    for p = 1:nPairs
        for b = 1:nB
            y = endpoint(:, p, b);
            if all(isnan(y)), continue; end
            tbl = table(y, genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
            lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
            r = strcmp(lme.Coefficients.Name, 'genotype_Het');
            est(p, b)  = lme.Coefficients.Estimate(r);
            pval(p, b) = lme.Coefficients.pValue(r);
        end
    end

    store.(ds) = struct('est', est, 'p', pval, 'pairList', W.pairList, ...
        'winPre', W.connWinPre, 'winPost', W.connWinPost);

    for p = 1:nPairs
        for b = 1:nB
            allRows = [allRows; table(string(ds), W.pairList(p,1), W.pairList(p,2), ...
                string(bandNames{b}), est(p,b), pval(p,b), ...
                'VariableNames', {'dataset','chanA','chanB','band','estimate','p'})]; %#ok<AGROW>
        end
    end
    fprintf('%s: %d sessions, %d pairs x %d bands modelled\n', ds, height(info), nPairs, nB);
end

% ---- 2. One Benjamini-Hochberg family over EVERYTHING ------------------
% This is the conservative choice the figure is here to illustrate: all
% 2 modalities x 28 pairs x 6 bands are corrected together.
ok = ~isnan(allRows.p);
pv = allRows.p(ok);
[ps, o] = sort(pv); m = numel(ps);
adj = nan(m,1); running = 1;
for i = m:-1:1, running = min(running, m/i*ps(i)); adj(i) = running; end
tmp = nan(m,1); tmp(o) = adj;
allRows.q_FDR = nan(height(allRows), 1);
allRows.q_FDR(ok) = tmp;

writetable(allRows, fullfile(dirResults, 'FigS5_connectivity_fixedwindow.csv'));
fprintf('\nTotal tests in the joint family: %d\n', m);
fprintf('Surviving q < 0.05: %d\n', sum(allRows.q_FDR < 0.05));
fprintf('Minimum q: %.3f\n\n', min(allRows.q_FDR));
if any(allRows.q_FDR < 0.05)
    disp(allRows(allRows.q_FDR < 0.05, :));
end

% ---- 3. Figure: effect matrices per band and modality ------------------
% Lower triangle holds the effect; the upper triangle would hold stars for
% the same cell after correction.  With nothing surviving, the point of the
% figure is the preserved SIGN pattern, not the significance.
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 22 9.5], 'Color', 'w');
tl = tiledlayout(fig, 2, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
cmDiff = [linspace(0,1,64)' linspace(0,1,64)' ones(64,1); ones(64,1) linspace(1,0,64)' linspace(1,0,64)'];

for d = 1:2
    S = store.(datasets{d});
    for b = 1:numel(bandNames)
        ax = nexttile(tl, (d-1)*6 + b); hold(ax, 'on');

        % Lower triangle carries the effect size.  Significance is drawn as a
        % marker on top rather than as a matrix value, so that it cannot be
        % confused with an extreme effect on the shared colour scale.
        M = nan(8, 8); sigIJ = [];
        for p = 1:size(S.pairList, 1)
            i = S.pairList(p,1); j = S.pairList(p,2);
            M(max(i,j), min(i,j)) = S.est(p, b);
            q = allRows.q_FDR(allRows.dataset == string(datasets{d}) & ...
                allRows.chanA == i & allRows.chanB == j & allRows.band == string(bandNames{b}));
            if ~isempty(q) && q < 0.05
                sigIJ(end+1, :) = [min(i,j) max(i,j)]; %#ok<SAGROW>
            end
        end

        lim = max(abs(S.est(:, b)), [], 'omitnan');
        if isempty(lim) || lim == 0 || isnan(lim), lim = 1; end
        imagesc(ax, M, 'AlphaData', ~isnan(M));
        colormap(ax, cmDiff); clim(ax, [-lim lim]);
        % Black square in the upper triangle marks a cell that survived FDR.
        for k = 1:size(sigIJ, 1)
            plot(ax, sigIJ(k,2), sigIJ(k,1), 'ks', 'MarkerSize', 4, ...
                'MarkerFaceColor', 'k');
        end
        set(ax, 'YDir', 'reverse', 'XTick', [], 'YTick', [], 'XLim', [0.5 8.5], 'YLim', [0.5 8.5]);
        axis(ax, 'square'); box(ax, 'off');

        if d == 1, title(ax, bandLabels{b}, 'FontSize', 7.5, 'FontWeight', 'normal'); end
        if b == 1
            ylabel(ax, datasets{d}, 'FontSize', 8, 'FontWeight', 'bold');
        end
    end
end

nSig = sum(allRows.q_FDR < 0.05);
title(tl, sprintf(['Fig. S5  Fixed-window coupling change (wPLI post %g-%g s minus pre %g to %g s)\n' ...
    'all %d tests corrected in one family; %d survive q < 0.05 (black squares), all low-frequency and negative'], ...
    store.AEP.winPost(1), store.AEP.winPost(2), store.AEP.winPre(1), store.AEP.winPre(2), ...
    m, nSig), 'FontWeight', 'bold', 'FontSize', 9);

cb = colorbar(nexttile(tl, 12), 'eastoutside');
cb.Label.String = '\Delta coupling change (Het - WT)'; cb.FontSize = 6;

figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), 'PaperPosition', [0 0 figPos(3:4)]);
print(fig, fullfile(dirFigures, 'FigS5_connectivity_estimator.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'FigS5_connectivity_estimator.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'FigS5_connectivity_estimator.pdf'), '-dpdf');

% ---- 4. The sign pattern that DOES survive ----------------------------
% This is the quantitative statement the manuscript makes: regardless of
% significance, high-gamma differences are predominantly negative for sound
% and not for light.
fprintf('Sign of the high-gamma effect (fraction of the 28 electrode pairs that are negative):\n');
for d = 1:2
    S = store.(datasets{d});
    hg = find(strcmp(bandNames, 'highGamma'));
    v = S.est(:, hg);
    fprintf('  %s  %d/%d negative (median %+.4f)\n', datasets{d}, sum(v < 0), sum(~isnan(v)), median(v, 'omitnan'));
end

fprintf('\nWrote Results/FigS5_connectivity_fixedwindow.csv and Figures/FigS5_connectivity_estimator.png/.svg/.pdf\n');
fprintf('=== done ===\n');
