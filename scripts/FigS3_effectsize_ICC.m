% FigS3_effectsize_ICC.m
% -------------------------------------------------------------------------
% SUPPLEMENTARY FIGURE S3: effect sizes and test-retest reliability of all
% main EEG measures.
%
% For every measure reported in Figures 2-5 (primary area where relevant):
%   Hedges g   = standardised genotype difference computed on animal means
%                (positive = larger in Het), with a bootstrap 95 % CI
%                (animals resampled, 2000 draws)
%   ICC(1)     = intraclass correlation of the measure across the repeated
%                sessions of the same animal (one-way random-effects ANOVA,
%                computed after removing the genotype mean).  High ICC means
%                the measure is a stable trait of the individual mouse, which
%                is a prerequisite for a biomarker.
%
% Output: Figures/FigS3_effectsize_ICC.png/.svg, Results/FigS3_effectsize_ICC.csv
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
rng(1);
Bf = load(fullfile(dirDerived, 'basal_features.mat'));
Ef = load(fullfile(dirDerived, 'erp_component_features.mat'));
Tf = load(fullfile(dirDerived, 'tf_features.mat'));
Cf = load(fullfile(dirDerived, 'connectivity_features.mat'));

% ---- 1. Collect the measures: {family, name, values, animal, genotype} ----
M = {};
for b = 1:numel(Bf.bandNames)
    M(end+1, :) = {'Basal PSD', sprintf('%s power', Bf.bandNames{b}), Bf.bandPowerAvg(:, b), Bf.Tb.animal, Bf.Tb.genotype}; %#ok<SAGROW>
end
M(end+1, :) = {'Basal PSD', '1/f slope', mean(Bf.apSlopeArea, 2), Bf.Tb.animal, Bf.Tb.genotype}; %#ok<SAGROW>
M(end+1, :) = {'Basal PSD', '1/f offset', mean(Bf.apOffsetArea, 2), Bf.Tb.animal, Bf.Tb.genotype}; %#ok<SAGROW>
aAC = find(strcmp(areaNames, 'AC')); aVC = find(strcmp(areaNames, 'VC'));
for c = 1:numel(Ef.AEP.compNames)
    M(end+1, :) = {'AEP (AC)', sprintf('%s amplitude', Ef.AEP.compNames{c}), Ef.AEP.ampArea(:, aAC, c), Ef.AEP.info.animal, Ef.AEP.info.genotype}; %#ok<SAGROW>
    M(end+1, :) = {'AEP (AC)', sprintf('%s latency',   Ef.AEP.compNames{c}), Ef.AEP.latArea(:, aAC, c), Ef.AEP.info.animal, Ef.AEP.info.genotype}; %#ok<SAGROW>
end
for c = 1:numel(Ef.VEP.compNames)
    M(end+1, :) = {'VEP (VC)', sprintf('%s amplitude', Ef.VEP.compNames{c}), Ef.VEP.ampArea(:, aVC, c), Ef.VEP.info.animal, Ef.VEP.info.genotype}; %#ok<SAGROW>
    M(end+1, :) = {'VEP (VC)', sprintf('%s latency',   Ef.VEP.compNames{c}), Ef.VEP.latArea(:, aVC, c), Ef.VEP.info.animal, Ef.VEP.info.genotype}; %#ok<SAGROW>
end
for b = 1:numel(bandNames)
    M(end+1, :) = {'AEP time-frequency (AC)', sprintf('%s evoked power', bandNames{b}), Tf.AEP.erspBand(:, aAC, b), Tf.AEP.info.animal, Tf.AEP.info.genotype}; %#ok<SAGROW>
    M(end+1, :) = {'AEP time-frequency (AC)', sprintf('%s ITC', bandNames{b}), Tf.AEP.itcBand(:, aAC, b), Tf.AEP.info.animal, Tf.AEP.info.genotype}; %#ok<SAGROW>
end
for b = 1:numel(bandNames)
    M(end+1, :) = {'VEP time-frequency (VC)', sprintf('%s evoked power', bandNames{b}), Tf.VEP.erspBand(:, aVC, b), Tf.VEP.info.animal, Tf.VEP.info.genotype}; %#ok<SAGROW>
    M(end+1, :) = {'VEP time-frequency (VC)', sprintf('%s ITC', bandNames{b}), Tf.VEP.itcBand(:, aVC, b), Tf.VEP.info.animal, Tf.VEP.info.genotype}; %#ok<SAGROW>
end
% Connectivity: the global (all-pairs) wPLI of the 0-500 ms window, taken
% from the per-frequency spectra so that the same band definitions apply.
% Sessions rather than animal means are needed here because the ICC measures
% how much the value varies between the repeated sessions of one animal.
for cond = {'AEP', 'VEP'}
    Sc = load(fullfile(dirDerived, sprintf('conn_spectra_WT_%s.mat', cond{1})));
    Hc = load(fullfile(dirDerived, sprintf('conn_spectra_Het_%s.mat', cond{1})));
    wSess = double(cat(1, Sc.wpli, Hc.wpli));           % sessions x pairs x freq x window
    infoC = [Sc.sessionInfo; Hc.sessionInfo];
    for b = 1:numel(bandNames)
        fSel = Sc.fAxis >= bandEdges(b,1) & Sc.fAxis <= bandEdges(b,2);
        v = mean(wSess(:, :, fSel, 2), [2 3]);          % window 2 = 0-500 ms
        M(end+1, :) = {sprintf('%s connectivity', cond{1}), ...
            sprintf('%s global wPLI', bandNames{b}), v, infoC.animal, infoC.genotype}; %#ok<SAGROW>
    end
end
nM = size(M, 1);

% ---- 2. Hedges g with bootstrap CI, and ICC(1) ---------------------------
res = table('Size', [nM 7], 'VariableTypes', {'string','string','double','double','double','double','double'}, ...
    'VariableNames', {'family','measure','hedges_g','g_CI_low','g_CI_high','ICC1','n_animals'});
nBoot = 2000;
for m = 1:nM
    y = M{m, 3}; animal = string(M{m, 4}); geno = string(M{m, 5});
    [uA, ~, ai] = unique(animal);
    am = accumarray(ai, y, [numel(uA) 1], @mean);
    aG = strings(numel(uA), 1); for k = 1:numel(uA), aG(k) = geno(find(ai == k, 1)); end
    x1 = am(aG == "WT"); x2 = am(aG == "Het");
    gFun = @(x1, x2) (1 - 3/(4*(numel(x1)+numel(x2)) - 9)) * (mean(x2) - mean(x1)) / ...
                     sqrt(((numel(x1)-1)*var(x1) + (numel(x2)-1)*var(x2)) / (numel(x1)+numel(x2)-2));
    g = gFun(x1, x2);
    gb = nan(nBoot, 1);
    for i = 1:nBoot
        gb(i) = gFun(x1(randi(numel(x1), numel(x1), 1)), x2(randi(numel(x2), numel(x2), 1)));
    end
    % ICC(1): remove the genotype mean first, then one-way ANOVA with animal as factor
    yc = y;
    yc(geno == "WT")  = yc(geno == "WT")  - mean(y(geno == "WT"));
    yc(geno == "Het") = yc(geno == "Het") - mean(y(geno == "Het"));
    N = numel(yc); a = numel(uA);
    grandMean = mean(yc);
    ni = accumarray(ai, 1);
    mi = accumarray(ai, yc, [a 1], @mean);
    SSB = sum(ni .* (mi - grandMean).^2); SSW = sum((yc - mi(ai)).^2);
    MSB = SSB / (a - 1); MSW = SSW / (N - a);
    k0  = (N - sum(ni.^2) / N) / (a - 1);          % average group size corrected for unequal n
    icc = (MSB - MSW) / (MSB + (k0 - 1) * MSW);
    res.family(m) = M{m, 1}; res.measure(m) = M{m, 2};
    res.hedges_g(m) = g; res.g_CI_low(m) = prctile(gb, 2.5); res.g_CI_high(m) = prctile(gb, 97.5);
    res.ICC1(m) = icc; res.n_animals(m) = numel(uA);
end
writetable(res, fullfile(dirResults, 'FigS3_effectsize_ICC.csv'));
disp(res)

% ---- 3. Figure -----------------------------------------------------------
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 20], 'Color', 'w');
tl  = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
famList = unique(res.family, 'stable'); famCol = lines(numel(famList));
yPos = nM:-1:1;

ax = nexttile(tl, 1, [1 2]); hold(ax, 'on');
for m = 1:nM
    fc = famCol(strcmp(famList, res.family(m)), :);
    errorbar(ax, res.hedges_g(m), yPos(m), res.hedges_g(m) - res.g_CI_low(m), res.g_CI_high(m) - res.hedges_g(m), ...
        'horizontal', 'o', 'Color', fc, 'MarkerFaceColor', fc, 'MarkerSize', 3.5, 'LineWidth', 0.9, 'CapSize', 2);
end
xline(ax, 0, 'k:'); xline(ax, [-0.8 0.8], ':', 'Color', [0.7 0.7 0.7]);
set(ax, 'YTick', fliplr(yPos), 'YTickLabel', flipud(res.family + " | " + res.measure), 'YLim', [0.5 nM + 0.5], 'FontSize', 6);
xlabel(ax, 'Hedges g (Het vs WT, animal means, bootstrap 95% CI)');
text(ax, -0.55, 1.02, 'a', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);

ax = nexttile(tl, 3); hold(ax, 'on');
for m = 1:nM
    fc = famCol(strcmp(famList, res.family(m)), :);
    barh(ax, yPos(m), max(res.ICC1(m), 0), 'FaceColor', fc, 'EdgeColor', 'none');
end
xline(ax, 0.5, ':', 'Color', [0.5 0.5 0.5]);
set(ax, 'YTick', [], 'YLim', [0.5 nM + 0.5], 'XLim', [0 1], 'FontSize', 6);
xlabel(ax, 'ICC(1) across sessions');
text(ax, -0.1, 1.02, 'b', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);

print(fig, fullfile(dirFigures, 'FigS3_effectsize_ICC.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'FigS3_effectsize_ICC.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'FigS3_effectsize_ICC.pdf'), '-dpdf');   % vector PDF for the LaTeX manuscript
fprintf('Figure S3 saved.\n');
