% FigS3b_ICC_windowmean_earlyITC.m
% -------------------------------------------------------------------------
% TEST-RETEST RELIABILITY OF TWO MEASURE SETS THAT FigS3 DOES NOT COVER.
%
% FigS3_effectsize_ICC.m reports Hedges g and ICC(1) for the basal spectral
% measures, the ERP peak components, the time-frequency band measures and the
% global connectivity measures.  Two measure sets that the Results discuss are
% missing from that list:
%
%   (1) the fixed-window mean potentials  (Fig. 2)  - the primary evoked measure
%   (2) the early-window gamma ITC        (Fig. 3f) - the confirmatory ITC family
%
% Without their ICC we cannot say whether either can track a change inside one
% animal, which is what an intervention study needs.  This script fills that
% gap.  It reads the session-level values that Fig2b and Fig3b already wrote,
% and applies exactly the ICC(1) definition used in FigS3 so that every number
% in the manuscript comes from one convention.
%
% ICC(1) = intraclass correlation across the repeated sessions of one animal,
%          from a one-way random-effects ANOVA with animal as the factor,
%          computed after the genotype mean has been removed.  High ICC means
%          the measure is a stable trait of the individual mouse.
%
% Hedges g is recomputed here as a check: it should reproduce the values
% already reported by Fig2b and Fig3b.
%
% Input:  Results/Fig2b_ERP_windowmean_sessions.csv
%         Results/Fig3b_early_gamma_ITC_sessions.csv
% Output: Results/FigS3b_ICC_windowmean_earlyITC.csv
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
rng(1);

fprintf('\n=== FigS3b: ICC for window means and early-window gamma ITC ===\n\n');

% ---- 1. Collect the measures: {family, name, values, animal, genotype} ----
% Same cell layout as FigS3 so that the computation below is identical.
M = {};

% (1) Fixed-window mean potentials.  One measure per dataset x window x area,
% matching how Fig2b reports them.  The area that receives the stimulus is
% kept together with the others so that the table can be read as a whole.
Tw = readtable(fullfile(dirResults, 'Fig2b_ERP_windowmean_sessions.csv'), ...
    'TextType', 'string');
winKeys = unique(Tw(:, {'dataset', 'measure', 'area'}), 'rows', 'stable');
for k = 1:height(winKeys)
    sel = Tw.dataset == winKeys.dataset(k) & ...
          Tw.measure == winKeys.measure(k) & ...
          Tw.area    == winKeys.area(k);
    M(end+1, :) = {sprintf('%s window mean', winKeys.dataset(k)), ...
        sprintf('%s (%s)', winKeys.measure(k), winKeys.area(k)), ...
        Tw.value(sel), Tw.animal(sel), Tw.genotype(sel)}; %#ok<SAGROW>
end

% (2) Early-window gamma ITC.  The model in Fig3b is fitted on the
% atanh-transformed value, so the ICC is computed on the same scale.
Ti = readtable(fullfile(dirResults, 'Fig3b_early_gamma_ITC_sessions.csv'), ...
    'TextType', 'string');
itcKeys = unique(Ti(:, {'dataset', 'area', 'band'}), 'rows', 'stable');
for k = 1:height(itcKeys)
    sel = Ti.dataset == itcKeys.dataset(k) & ...
          Ti.area    == itcKeys.area(k) & ...
          Ti.band    == itcKeys.band(k);
    M(end+1, :) = {sprintf('%s early ITC', itcKeys.dataset(k)), ...
        sprintf('%s %s (%s)', 'early', itcKeys.band(k), itcKeys.area(k)), ...
        Ti.itc_atanh(sel), Ti.animal(sel), Ti.genotype(sel)}; %#ok<SAGROW>
end

nM = size(M, 1);
fprintf('Measures to evaluate: %d\n\n', nM);

% ---- 2. Hedges g with bootstrap CI, and ICC(1) ---------------------------
% This block is the same computation as FigS3_effectsize_ICC.m, kept inline
% rather than shared so that each script runs on its own.
res = table('Size', [nM 7], ...
    'VariableTypes', {'string','string','double','double','double','double','double'}, ...
    'VariableNames', {'family','measure','hedges_g','g_CI_low','g_CI_high','ICC1','n_animals'});
nBoot = 2000;

for m = 1:nM
    y = M{m, 3}; animal = string(M{m, 4}); geno = string(M{m, 5});
    [uA, ~, ai] = unique(animal);
    am = accumarray(ai, y, [numel(uA) 1], @mean);
    aG = strings(numel(uA), 1);
    for k = 1:numel(uA), aG(k) = geno(find(ai == k, 1)); end
    x1 = am(aG == "WT"); x2 = am(aG == "Het");

    gFun = @(x1, x2) (1 - 3/(4*(numel(x1)+numel(x2)) - 9)) * (mean(x2) - mean(x1)) / ...
                     sqrt(((numel(x1)-1)*var(x1) + (numel(x2)-1)*var(x2)) / (numel(x1)+numel(x2)-2));
    g = gFun(x1, x2);
    gb = nan(nBoot, 1);
    for i = 1:nBoot
        gb(i) = gFun(x1(randi(numel(x1), numel(x1), 1)), x2(randi(numel(x2), numel(x2), 1)));
    end

    % ICC(1): remove the genotype mean first, then one-way ANOVA with animal
    % as the factor.  k0 corrects for animals contributing unequal session counts.
    yc = y;
    yc(geno == "WT")  = yc(geno == "WT")  - mean(y(geno == "WT"));
    yc(geno == "Het") = yc(geno == "Het") - mean(y(geno == "Het"));
    N = numel(yc); a = numel(uA);
    grandMean = mean(yc);
    ni = accumarray(ai, 1);
    mi = accumarray(ai, yc, [a 1], @mean);
    SSB = sum(ni .* (mi - grandMean).^2); SSW = sum((yc - mi(ai)).^2);
    MSB = SSB / (a - 1); MSW = SSW / (N - a);
    k0  = (N - sum(ni.^2) / N) / (a - 1);
    icc = (MSB - MSW) / (MSB + (k0 - 1) * MSW);

    res.family(m) = M{m, 1}; res.measure(m) = M{m, 2};
    res.hedges_g(m) = g; res.g_CI_low(m) = prctile(gb, 2.5); res.g_CI_high(m) = prctile(gb, 97.5);
    res.ICC1(m) = icc; res.n_animals(m) = numel(uA);
end

writetable(res, fullfile(dirResults, 'FigS3b_ICC_windowmean_earlyITC.csv'));

% ---- 3. Report the measures the Results section cites --------------------
fprintf('--- All measures, sorted by |Hedges g| ---\n');
[~, ord] = sort(abs(res.hedges_g), 'descend');
disp(res(ord, {'family','measure','hedges_g','ICC1','n_animals'}));

% The family has to be matched as well as the measure name, because the same
% window and band names occur under both the auditory and the visual dataset.
fprintf('\n--- The measures cited in the Results ---\n');
citedFamily  = ["VEP window mean", "VEP window mean", "AEP early ITC",        "VEP early ITC"];
citedMeasure = ["EarlyMean (VC)",  "LateMean (SSC)",  "early highGamma (AC)", "early lowGamma (VC)"];
for c = 1:numel(citedMeasure)
    r = res(res.family == citedFamily(c) & res.measure == citedMeasure(c), :);
    if ~isempty(r)
        fprintf('%-18s %-24s  g = %+.2f   ICC(1) = %+.2f\n', ...
            citedFamily(c), citedMeasure(c), r.hedges_g(1), r.ICC1(1));
    end
end

% ---- 4. Figure -----------------------------------------------------------
% Panels a and b follow the layout of Figure S3 so that the two supplementary
% figures can be read side by side.  Panel c pools these measures with those of
% Figure S3 to show that effect size and reliability are unrelated, which is the
% point the Results makes when it selects candidate readouts on both properties.
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 20], 'Color', 'w');
tl  = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Sort by effect size so the strongest measures are read first.
[~, ord] = sort(abs(res.hedges_g), 'descend');
resS = res(ord, :);
famList = unique(resS.family, 'stable'); famCol = lines(numel(famList));
yPos = nM:-1:1;

ax = nexttile(tl, 1, [2 2]); hold(ax, 'on');
for m = 1:nM
    fc = famCol(strcmp(famList, resS.family(m)), :);
    errorbar(ax, resS.hedges_g(m), yPos(m), ...
        resS.hedges_g(m) - resS.g_CI_low(m), resS.g_CI_high(m) - resS.hedges_g(m), ...
        'horizontal', 'o', 'Color', fc, 'MarkerFaceColor', fc, ...
        'MarkerSize', 3.5, 'LineWidth', 0.9, 'CapSize', 2);
end
xline(ax, 0, 'k:'); xline(ax, [-0.8 0.8], ':', 'Color', [0.7 0.7 0.7]);
set(ax, 'YTick', fliplr(yPos), 'YTickLabel', flipud(resS.family + " | " + resS.measure), ...
    'YLim', [0.5 nM + 0.5], 'FontSize', 6);
xlabel(ax, 'Hedges g (Het vs WT, animal means, bootstrap 95% CI)');
text(ax, -0.58, 1.01, 'a', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);

ax = nexttile(tl, 3, [2 1]); hold(ax, 'on');
for m = 1:nM
    fc = famCol(strcmp(famList, resS.family(m)), :);
    barh(ax, yPos(m), max(resS.ICC1(m), 0), 'FaceColor', fc, 'EdgeColor', 'none');
end
xline(ax, 0.5, ':', 'Color', [0.5 0.5 0.5]);
set(ax, 'YTick', [], 'YLim', [0.5 nM + 0.5], 'XLim', [0 1], 'FontSize', 6);
xlabel(ax, 'ICC(1) across sessions');
text(ax, -0.12, 1.01, 'b', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);

% Panel c: every measure for which both quantities exist, from this script and
% from Figure S3.  A large genotype difference does not imply a repeatable one.
ax = nexttile(tl, 7, [1 3]); hold(ax, 'on');
S3 = readtable(fullfile(dirResults, 'FigS3_effectsize_ICC.csv'), 'TextType', 'string');
allG   = [abs(S3.hedges_g); abs(res.hedges_g)];
allICC = [S3.ICC1;          res.ICC1];
isNew  = [false(height(S3), 1); true(nM, 1)];
hOld = scatter(ax, allG(~isNew), allICC(~isNew), 16, [0.6 0.6 0.6], 'filled', ...
    'MarkerFaceAlpha', 0.6, 'DisplayName', 'Fig. S3 measures');
hNew = scatter(ax, allG(isNew), allICC(isNew), 20, colHet, 'filled', ...
    'MarkerFaceAlpha', 0.8, 'DisplayName', 'window means and early ITC');
rAll = corr(allG, allICC);
% The 0.5 guide is drawn after the points and kept out of the legend.
yl = yline(ax, 0.5, ':', 'Color', [0.5 0.5 0.5]);
yl.Annotation.LegendInformation.IconDisplayStyle = 'off';
xlabel(ax, '|Hedges g|'); ylabel(ax, 'ICC(1)');
title(ax, sprintf('All %d measures: r = %+.2f', numel(allG), rAll), ...
    'FontWeight', 'normal', 'FontSize', 8);
legend(ax, [hOld hNew], 'Location', 'northeast', 'FontSize', 6, 'Box', 'off');
set(ax, 'FontSize', 7, 'YLim', [-0.15 0.8]);
text(ax, -0.06, 1.06, 'c', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);

print(fig, fullfile(dirFigures, 'FigS7_ICC_windowmean_earlyITC.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'FigS7_ICC_windowmean_earlyITC.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'FigS7_ICC_windowmean_earlyITC.pdf'), '-dpdf');
fprintf('Figure S7 saved.\n');

fprintf('\nCorrelation between |Hedges g| and ICC(1) across all %d measures: r = %+.3f\n', ...
    numel(allG), rAll);
fprintf('\nWrote Results/FigS3b_ICC_windowmean_earlyITC.csv\n');
