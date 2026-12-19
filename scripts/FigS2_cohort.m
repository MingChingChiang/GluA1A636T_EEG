% FigS2_cohort.m
% -------------------------------------------------------------------------
% SUPPLEMENTARY FIGURE S2: is the genotype effect the same in both cohorts?
%
% The animals were recorded in two batches (2021 and 2022).  Every main
% model includes cohort as a covariate; here we additionally test the
% genotype x cohort interaction for the key measures and show the animal
% means separately per cohort.
%
% Measures: basal band power (all channels) for the 6 bands, 1/f slope
% (mean of the 4 areas), AEP P1 amplitude (auditory cortex), VEP N1
% amplitude (visual cortex).
%
% Model:  y ~ genotype * cohort + (1 | animal)
%
% Output: Figures/FigS2_cohort.png/.svg, Results/FigS2_cohort_interaction.csv
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
Bf = load(fullfile(dirDerived, 'basal_features.mat'));
Ef = load(fullfile(dirDerived, 'erp_component_features.mat'));

% collect measures: each entry = {name, values, info table}
M = {};
for b = 1:numel(Bf.bandNames)
    M(end+1, :) = {sprintf('basal %s power', Bf.bandNames{b}), Bf.bandPowerAvg(:, b), Bf.Tb}; %#ok<SAGROW>
end
M(end+1, :) = {'basal 1/f slope', mean(Bf.apSlopeArea, 2), Bf.Tb}; %#ok<SAGROW>
cP1 = find(strcmp(Ef.AEP.compNames, 'P1')); aAC = find(strcmp(areaNames, 'AC'));
M(end+1, :) = {'AEP P1 amplitude (AC)', Ef.AEP.ampArea(:, aAC, cP1), Ef.AEP.info}; %#ok<SAGROW>
cN1 = find(strcmp(Ef.VEP.compNames, 'N1')); aVC = find(strcmp(areaNames, 'VC'));
M(end+1, :) = {'VEP N1 amplitude (VC)', Ef.VEP.ampArea(:, aVC, cN1), Ef.VEP.info}; %#ok<SAGROW>
nM = size(M, 1);

res = table('Size', [nM 7], 'VariableTypes', {'string','double','double','double','double','double','double'}, ...
    'VariableNames', {'measure','genotype_effect_2021','genotype_effect_2022','interaction_estimate','interaction_t','interaction_p','genotype_p_main_model'});
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 10], 'Color', 'w');
tl  = tiledlayout(fig, 2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
for m = 1:nM
    y = M{m, 2}; info = M{m, 3};
    genotype = categorical(info.genotype, {'WT','Het'}); cohort = categorical(info.cohort); animal = categorical(info.animal);
    tbl = table(y, genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
    lmeInt = fitlme(tbl, 'y ~ genotype * cohort + (1|animal)');
    lmeMain = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
    rowInt = contains(lmeInt.Coefficients.Name, 'genotype_Het:cohort');
    rowG   = strcmp(lmeInt.Coefficients.Name, 'genotype_Het');
    res.measure(m) = M{m, 1};
    res.genotype_effect_2021(m) = lmeInt.Coefficients.Estimate(rowG);                       % effect in the reference cohort (2021)
    res.genotype_effect_2022(m) = lmeInt.Coefficients.Estimate(rowG) + lmeInt.Coefficients.Estimate(rowInt);
    res.interaction_estimate(m) = lmeInt.Coefficients.Estimate(rowInt);
    res.interaction_t(m) = lmeInt.Coefficients.tStat(rowInt);
    res.interaction_p(m) = lmeInt.Coefficients.pValue(rowInt);
    res.genotype_p_main_model(m) = lmeMain.Coefficients.pValue(strcmp(lmeMain.Coefficients.Name, 'genotype_Het'));

    % plot animal means per cohort
    ax = nexttile(tl, m); hold(ax, 'on');
    [uA, ~, ai] = unique(info.animal);
    am = accumarray(ai, y, [numel(uA) 1], @mean);
    aG = strings(numel(uA), 1); aC = zeros(numel(uA), 1);
    for k = 1:numel(uA), i1 = find(ai == k, 1); aG(k) = info.genotype{i1}; aC(k) = info.cohort(i1); end
    for c = 1:2
        for g = 1:2
            sel = aC == 2020 + c & aG == genoNames{g};
            x = c + (g - 1.5) * 0.35;
            v = am(sel); col = genoColors(g, :);
            % Tukey box plot: quartiles, median, and whiskers to the most extreme
            % value within 1.5 x IQR of the box (Krzywinski & Altman 2014)
            qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
            pc = [min(v(v >= qs(1) - 1.5*iq)), qs, max(v(v <= qs(3) + 1.5*iq))];
            plot(ax, x*[1 1], pc([1 2]), '-', 'Color', col, 'LineWidth', 0.8);
            plot(ax, x*[1 1], pc([4 5]), '-', 'Color', col, 'LineWidth', 0.8);
            plot(ax, x + 0.26/4*[-1 1], pc([1 1]), '-', 'Color', col, 'LineWidth', 0.8);
            plot(ax, x + 0.26/4*[-1 1], pc([5 5]), '-', 'Color', col, 'LineWidth', 0.8);
            patch(ax, x + 0.26/2*[-1 1 1 -1], pc([2 2 4 4]), col, 'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
            plot(ax, x + 0.26/2*[-1 1], pc([3 3]), '-', 'Color', col, 'LineWidth', 1.6);
            scatter(ax, x + (rand(sum(sel),1)-0.5)*0.26*0.8, v, 12, col, 'filled', 'MarkerFaceAlpha', 0.6);
        end
    end
    set(ax, 'XTick', 1:2, 'XTickLabel', {'2021', '2022'}, 'XLim', [0.4 2.6], 'FontSize', 6.5);
    title(ax, sprintf('%s\ninteraction p = %.2f', M{m, 1}, res.interaction_p(m)), 'FontSize', 6.5);
end
writetable(res, fullfile(dirResults, 'FigS2_cohort_interaction.csv'));
disp(res)
print(fig, fullfile(dirFigures, 'FigS2_cohort.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'FigS2_cohort.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'FigS2_cohort.pdf'), '-dpdf');   % vector PDF for the LaTeX manuscript
fprintf('Figure S2 saved.\n');
