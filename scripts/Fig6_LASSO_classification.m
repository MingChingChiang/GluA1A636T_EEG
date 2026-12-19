% Fig6_LASSO_classification.m
% -------------------------------------------------------------------------
% FIGURE 6: can the EEG measures identify the genotype of an individual mouse?
%
% LASSO-I, an L1-regularised (LASSO) logistic-regression classifier on the
% stimulus-free spectral features of the post-stimulation block
% (6 bands x 4 areas band power + 1/f slope and offset x 4 areas = 32
% features), one observation per recording day (50 days, 25 mice).
%
% Until 2026-11-02 panels a-c also showed LASSO-II, the same features plus
% evoked features per mouse.  Meeting item M11 asked for the window means
% instead of the peaks; with them LASSO-II became the window-mean model that
% panels d-f already show on the same 24 mice, so it was removed here.
%
% Cross-validation: leave-one-ANIMAL-out.  All days of the held-out mouse
% are removed from training, so the classifier is never tested on a mouse
% it has seen.  The regularisation strength (lambda) is chosen inside the
% training set with a grouped (by animal) 5-fold inner cross-validation.
% Predicted probabilities of the held-out days are averaged per mouse to
% obtain one prediction per animal.  The real labels are run with 30
% different inner splits (see nRep below) and the median AUC is reported.
%
% Significance: the animal-level AUC is compared with a null distribution
% obtained by shuffling the genotype labels between animals (500 shuffles,
% whole pipeline repeated).
%
% Panels
%   a  ROC curve (animal level) of LASSO-I
%   b  predicted probability of "Het" per animal
%   c  features selected (non-zero coefficient) in the model fitted on all
%      data, with selection frequency across the outer folds
%   d-f  feature-set comparison on the SAME 24 mice with identical folds:
%      stimulus-free features alone vs. plus fixed-window mean potentials
%      vs. plus conventional peak measures.  Only the feature definition
%      differs, which is what makes the AUC difference interpretable.
%      These numbers are produced by Fig6b_LASSO_windowmean.m; run it first.
%      If its output is missing the figure is still drawn, without d-f.
%
% Outputs: Figures/Fig6_LASSO_classification.png/.svg/.pdf, Results/Fig6_*.csv
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
rng(1);                                          % reproducible folds and permutations

% The cross-validation with 500 label permutations takes about 20 min.  If it
% has already been run, its result file is reused and only the figure is
% redrawn.  Delete Results/derived/lasso_results.mat to force a full re-run.
resultFile = fullfile(dirDerived, 'lasso_results.mat');
reuseResults = exist(resultFile, 'file') > 0;
if reuseResults
    fprintf('Re-using the cross-validation results in %s\n', resultFile);
    load(resultFile, 'out', 'summaryTbl');
    disp(summaryTbl);
end

if ~reuseResults
% ---- 1. Build the feature table per recording day ------------------------
Bf = load(fullfile(dirDerived, 'basal_features.mat'));       % from Fig5 script
Ef = load(fullfile(dirDerived, 'erp_component_features.mat'));  % from Fig2 script
nBands = numel(Bf.bandNames);

% basal features: band power per area (average of the two channels) + aperiodic
basalTbl = Bf.Tb(:, {'dayKey','animal','genotype','cohort'});
featNames1 = {};
X1 = [];
for a = 1:4
    chs = areaChannels.(areaNames{a});
    for b = 1:nBands
        X1(:, end+1) = mean(Bf.bandPower(:, chs, b), 2); %#ok<SAGROW>
        featNames1{end+1} = sprintf('PSD %s %s', areaNames{a}, Bf.bandNames{b}); %#ok<SAGROW>
    end
end
for a = 1:4
    X1(:, end+1) = Bf.apSlopeArea(:, a);  featNames1{end+1} = sprintf('1/f slope %s', areaNames{a}); %#ok<SAGROW>
    X1(:, end+1) = Bf.apOffsetArea(:, a); featNames1{end+1} = sprintf('1/f offset %s', areaNames{a}); %#ok<SAGROW>
end
basalTbl.X = X1;

fprintf('LASSO-I  : %d recording days (%d animals)\n', height(basalTbl), numel(unique(basalTbl.animal)));

% ---- 2. Classification pipeline (written once, run for both models) ------
% Only the stimulus-free model is fitted here.  The combination with the
% evoked features is the window-mean model of panels d-f (Fig6b), which uses
% the same mice and folds as its comparison models; a second copy of it here
% duplicated that result (decision after the 2026-09-28 meeting, item M11).
models = struct('name', {'LASSO-I (PSD)'}, 'X', {basalTbl.X}, 'names', {featNames1}, ...
                'animal', {basalTbl.animal}, 'geno', {basalTbl.genotype});
nPerm   = 500;
% REPEATED inner cross-validation.  The penalty chosen by the inner 5-fold
% split depends on how the training animals happen to be divided, and the
% resulting AUC moved between 0.53 and 0.78 over 30 random splits.  The real
% labels are therefore run nRep times with different inner splits; the
% reported AUC is the median over repeats, the predicted probabilities are
% averaged over repeats, and the selection frequency counts all repeats x folds.
% Shuffled-label runs use the median penalty of all real runs (no inner
% search), as before.
nRep    = 30;
lambdas = logspace(-3, 0, 30);
out = struct();

for mIdx = 1:numel(models)
    X = models(mIdx).X; y = double(strcmp(models(mIdx).geno, 'Het'));   % 1 = Het
    animalsAll = models(mIdx).animal; [uA, ~, aIdx] = unique(animalsAll);
    nA = numel(uA); nFeat = size(X, 2);
    yAnimal = arrayfun(@(k) y(find(aIdx == k, 1)), 1:nA)';

    % --- the whole leave-one-animal-out procedure as a nested loop --------
    % (repeated later for the permutations, so the label vector is a variable)
    labelSets = [y, zeros(numel(y), nPerm)];
    for pIdx = 1:nPerm
        permAnimalLabels = yAnimal(randperm(nA));            % shuffle labels between animals
        labelSets(:, pIdx + 1) = permAnimalLabels(aIdx);
    end
    aucAll   = nan(1, nPerm + 1);
    aucRep   = nan(1, nRep);
    probRep  = nan(nA, nRep);
    selFreq  = zeros(nFeat, 1);
    lambdaChosen = nan(nA, nRep);                             % lambda per outer fold and repeat (real labels)
    for pIdx = 1:(nPerm + 1)
        yy = labelSets(:, pIdx);
        yAnimalP = arrayfun(@(k) yy(find(aIdx == k, 1)), 1:nA)';
        if pIdx == 1, nR = nRep; else, nR = 1; end
        for r = 1:nR
            if pIdx == 1, rng(1000 + r); end                  % a different inner split per repeat
            probDay = nan(numel(yy), 1);
            for k = 1:nA                                      % outer loop: hold out one animal
                test = aIdx == k; train = ~test;
                Xtr = X(train, :); ytr = yy(train); gtr = aIdx(train);
                mu = mean(Xtr, 1); sd = std(Xtr, 0, 1); sd(sd == 0) = 1;
                Xtr = (Xtr - mu) ./ sd;                       % z-score with training statistics only
                if pIdx == 1
                    % inner grouped 5-fold CV to pick lambda (real labels only)
                    trAnimals = unique(gtr); foldOf = mod(randperm(numel(trAnimals)), 5) + 1;
                    dev = zeros(numel(lambdas), 1);
                    for f = 1:5
                        inTest = ismember(gtr, trAnimals(foldOf == f)); inTrain = ~inTest;
                        [Bcv, FitInfo] = lassoglm(Xtr(inTrain, :), ytr(inTrain), 'binomial', 'Lambda', lambdas);
                        eta = Xtr(inTest, :) * Bcv + FitInfo.Intercept;   % nTest x nLambda
                        pr  = 1 ./ (1 + exp(-eta)); pr = min(max(pr, 1e-6), 1 - 1e-6);
                        yt  = ytr(inTest);
                        dev = dev + (-2 * sum(yt .* log(pr) + (1 - yt) .* log(1 - pr), 1))';   % binomial deviance
                    end
                    [~, best] = min(dev);
                    lambdaBest = lambdas(best);
                    lambdaChosen(k, r) = lambdaBest;
                else
                    % permutation runs: the inner search is skipped and the
                    % median lambda of all real runs is used (the null model
                    % still goes through the full leave-one-animal-out loop)
                    lambdaBest = median(lambdaChosen(:));
                end
                [Bfit, FitInfo] = lassoglm(Xtr, ytr, 'binomial', 'Lambda', lambdaBest);
                Xte = (X(test, :) - mu) ./ sd;
                probDay(test) = 1 ./ (1 + exp(-(Xte * Bfit + FitInfo.Intercept)));
                if pIdx == 1, selFreq = selFreq + (Bfit ~= 0); end
            end
            pa = accumarray(aIdx, probDay, [nA 1], @mean);     % one probability per animal
            pos = pa(yAnimalP == 1); neg = pa(yAnimalP == 0);  % AUC by the rank (Mann-Whitney) formula
            aucR = (sum(sum(pos > neg')) + 0.5 * sum(sum(pos == neg'))) / (numel(pos) * numel(neg));
            if pIdx == 1, aucRep(r) = aucR; probRep(:, r) = pa; end
        end
        if pIdx == 1, aucAll(1) = median(aucRep); else, aucAll(pIdx) = aucR; end
        if pIdx == 1 || mod(pIdx, 100) == 0, fprintf('  %s: run %d/%d, AUC = %.3f\n', models(mIdx).name, pIdx, nPerm + 1, aucAll(pIdx)); end
    end
    probAnimal = mean(probRep, 2);
    selFreq = selFreq / nRep;                                  % per fold, averaged over repeats
    aucObs = aucAll(1); pPerm = (1 + sum(aucAll(2:end) >= aucObs)) / (nPerm + 1);
    balAcc = mean([mean(probAnimal(yAnimal == 1) >= 0.5), mean(probAnimal(yAnimal == 0) < 0.5)]);
    fprintf('%s: animal-level AUC median %.3f (range %.3f-%.3f over %d inner splits), permutation p = %.4f, balanced accuracy = %.2f\n', ...
        models(mIdx).name, aucObs, min(aucRep), max(aucRep), nRep, pPerm, balAcc);

    % model on all data (for the coefficient panel), lambda by grouped CV on everything
    mu = mean(X, 1); sd = std(X, 0, 1); sd(sd == 0) = 1; Xz = (X - mu) ./ sd;
    foldOf = mod(randperm(nA), 5) + 1; dev = zeros(numel(lambdas), 1);
    for f = 1:5
        inTest = ismember(aIdx, find(foldOf == f)); inTrain = ~inTest;
        [Bcv, FitInfo] = lassoglm(Xz(inTrain, :), y(inTrain), 'binomial', 'Lambda', lambdas);
        pr = 1 ./ (1 + exp(-(Xz(inTest, :) * Bcv + FitInfo.Intercept))); pr = min(max(pr, 1e-6), 1 - 1e-6);
        dev = dev + (-2 * sum(y(inTest) .* log(pr) + (1 - y(inTest)) .* log(1 - pr), 1))';
    end
    [~, best] = min(dev);
    [Bfull, ~] = lassoglm(Xz, y, 'binomial', 'Lambda', lambdas(best));

    out(mIdx).name = models(mIdx).name; out(mIdx).auc = aucObs; out(mIdx).pPerm = pPerm; out(mIdx).balAcc = balAcc;
    out(mIdx).aucNull = aucAll(2:end); out(mIdx).probAnimal = probAnimal; out(mIdx).animals = uA; out(mIdx).yAnimal = yAnimal;
    out(mIdx).coef = Bfull; out(mIdx).selFreq = selFreq / nA; out(mIdx).featNames = models(mIdx).names;
    out(mIdx).nDays = numel(y); out(mIdx).nAnimals = nA;
    out(mIdx).aucRep = aucRep; out(mIdx).aucMin = min(aucRep); out(mIdx).aucMax = max(aucRep);

    coefTbl = table(string(models(mIdx).names)', Bfull, selFreq / nA, 'VariableNames', {'feature','coef_full_model_z','selection_frequency_LOAO'});
    coefTbl = sortrows(coefTbl, 'selection_frequency_LOAO', 'descend');
    writetable(coefTbl, fullfile(dirResults, sprintf('Fig6_LASSO%d_coefficients.csv', mIdx)));
    predTbl = table(uA, yAnimal, probAnimal, 'VariableNames', {'animal','isHet','predicted_prob_Het'});
    writetable(predTbl, fullfile(dirResults, sprintf('Fig6_LASSO%d_animal_predictions.csv', mIdx)));
end
summaryTbl = table(string({out.name})', [out.nDays]', [out.nAnimals]', [out.auc]', [out.aucMin]', [out.aucMax]', ...
    [out.pPerm]', [out.balAcc]', 'VariableNames', {'model','nDays','nAnimals','AUC_animal_level_median', ...
    'AUC_min_over_splits','AUC_max_over_splits','permutation_p','balanced_accuracy'});
writetable(summaryTbl, fullfile(dirResults, 'Fig6_LASSO_summary.csv'));
disp(summaryTbl)
save(resultFile, 'out', 'summaryTbl');
end   % of "if ~reuseResults"

% ---- 2b. Feature-set comparison from Fig6b -------------------------------
% Fig6b_LASSO_windowmean.m compares three feature sets on the SAME 24 mice
% with identical folds, so that only the feature definition differs.  Its
% results are drawn here as panels d-f.  If it has not been run yet the
% figure is still produced, with those panels left out.
cmpFile = fullfile(dirResults, 'Fig6b_LASSO_windowmean_summary.csv');
haveCmp = exist(cmpFile, 'file') > 0;
if haveCmp
    cmpSummary = readtable(cmpFile);
    cmpPred    = readtable(fullfile(dirResults, 'Fig6b_LASSO_windowmean_predictions.csv'));
    cmpCoef    = readtable(fullfile(dirResults, 'Fig6b_LASSO_windowmean_coefficients.csv'));
else
    fprintf(['NOTE: %s not found, so panels d-f are skipped.\n' ...
             '      Run Fig6b_LASSO_windowmean.m first to include them.\n'], cmpFile);
end

% ---- 3. Figure -----------------------------------------------------------
figH = 13; if haveCmp, figH = 19; end     % taller when panels d-f are included
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 figH], 'Color', 'w');
modelCol = [0.2 0.2 0.2];
% When panels d-f are present the original three panels are compressed into
% the top ~55 % of the page; yTop maps the old positions onto that band.
if haveCmp
    yPos = @(y) 0.52 + 0.46*y;  yHt = @(h) 0.46*h;    % top band
else
    yPos = @(y) y;              yHt = @(h) h;
end
% Axes are positioned manually because the three panels have very different
% aspect ratios (a square ROC plot, a narrow strip plot and two bar charts).

% (a) ROC curve of the stimulus-free model, from the probabilities averaged
% over the repeated inner splits; the legend gives the median AUC and its range.
ax = axes(fig, 'Position', [0.085 yPos(0.63) 0.175 yHt(0.29)]); hold(ax, 'on');
plot(ax, [0 1], [0 1], ':', 'Color', [0.6 0.6 0.6]);
p = out(1).probAnimal; yA = out(1).yAnimal;
thr = sort(unique([p; 0; 1]), 'descend');
tpr = arrayfun(@(t) mean(p(yA == 1) >= t), thr); fpr = arrayfun(@(t) mean(p(yA == 0) >= t), thr);
plot(ax, fpr, tpr, 'Color', modelCol(1,:), 'LineWidth', 1.4);
text(ax, 0, -0.42, sprintf('%s: AUC %.2f (%.2f-%.2f), p = %.3f', out(1).name, out(1).auc, out(1).aucMin, out(1).aucMax, out(1).pPerm), ...
    'Units', 'normalized', 'Color', modelCol(1,:), 'FontSize', 6, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
text(ax, 0, -0.535, sprintf('%d recording days, %d mice; median over %d inner splits', out(1).nDays, out(1).nAnimals, numel(out(1).aucRep)), ...
    'Units', 'normalized', 'Color', [0.4 0.4 0.4], 'FontSize', 5.5, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
set(ax, 'XLim', [0 1], 'YLim', [0 1], 'FontSize', 7);
xlabel(ax, 'False-positive rate', 'FontSize', 7); ylabel(ax, 'True-positive rate', 'FontSize', 7);
title(ax, 'Leave-one-animal-out ROC', 'FontSize', 8);
panelLetter(fig, ax, 'a');

% (b) predicted probabilities per animal
ax = axes(fig, 'Position', [0.375 yPos(0.63) 0.115 yHt(0.29)]); hold(ax, 'on');
for g = 1:2
    sel = yA == (g - 1);
    x = 1 + (g - 1.5) * 0.35;
    scatter(ax, x + (rand(sum(sel),1)-0.5)*0.12, p(sel), 18, genoColors(g,:), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
end
yline(ax, 0.5, 'k:');
set(ax, 'XTick', [0.825 1.175], 'XTickLabel', {'WT', 'Het'}, 'XLim', [0.5 1.5], 'YLim', [0 1], 'FontSize', 7);
ylabel(ax, 'Predicted P(Het)', 'FontSize', 7);
title(ax, {'Predictions', 'per mouse'}, 'FontSize', 7.5);
panelLetter(fig, ax, 'b');

% (c) selected features (non-zero coefficient in the model refitted to all
% data) with their selection frequency across folds and inner splits
ax = axes(fig, 'Position', [0.62 yPos(0.12) 0.28 yHt(0.80)]); hold(ax, 'on');
nz = find(out(1).coef ~= 0);
[~, ord] = sort(abs(out(1).coef(nz)), 'descend'); nz = nz(ord);
nz = nz(1:min(12, numel(nz)));                        % show at most 12 features
barh(ax, numel(nz):-1:1, out(1).coef(nz), 'FaceColor', modelCol(1,:), 'EdgeColor', 'none');
for i = 1:numel(nz)
    text(ax, max(out(1).coef(nz)) * 1.05 + 0.05, numel(nz) - i + 1, sprintf('%.0f%%', 100*out(1).selFreq(nz(i))), 'FontSize', 6, 'VerticalAlignment', 'middle');
end
set(ax, 'YTick', 1:numel(nz), 'YTickLabel', fliplr(out(1).featNames(nz)), 'FontSize', 6, 'YLim', [0.3 numel(nz) + 0.7]);
xline(ax, 0, 'k:');
xlabel(ax, 'Coefficient (z-scored feature)', 'FontSize', 7);
title(ax, {'Selected features', '(% = selection frequency)'}, 'FontSize', 7);
panelLetter(fig, ax, 'c');

% ---- 4. Panels d-f: feature-set comparison on the same 24 mice ----------
% Same animals, same folds, same procedure: only the FEATURE DEFINITION
% differs between the three models, which is what makes the AUC difference
% interpretable.  Numbers come from Fig6b_LASSO_windowmean.m.
if haveCmp
    cmpCol = [0.35 0.35 0.35; 0.85 0.10 0.10; 0.20 0.45 0.80];   % PSD / +window / +peak
    probCols = {'prob_LASSO_I', 'prob_LASSO_II_windowmean', 'prob_LASSO_II_peak'};
    shortName = {'PSD only', 'PSD + window means', 'PSD + peaks'};
    yC = cmpPred.isHet;

    % (d) ROC curves of the three feature sets
    ax = axes(fig, 'Position', [0.085 0.195 0.175 0.215]); hold(ax, 'on');
    plot(ax, [0 1], [0 1], ':', 'Color', [0.6 0.6 0.6]);
    for k = 1:3
        pk = cmpPred.(probCols{k});
        thr = sort(unique([pk; 0; 1]), 'descend');
        tpr = arrayfun(@(t) mean(pk(yC == 1) >= t), thr);
        fpr = arrayfun(@(t) mean(pk(yC == 0) >= t), thr);
        plot(ax, fpr, tpr, 'Color', cmpCol(k,:), 'LineWidth', 1.4);
    end
    % Legend below the axis, as in panel a: inside the axis these labels ran
    % past its right edge and across panel e.
    for k = 1:3
        text(ax, 0, -0.42 - 0.115*(k-1), sprintf('%s: AUC %.2f, p = %.3f', ...
            shortName{k}, cmpSummary.AUC(k), cmpSummary.permutation_p(k)), ...
            'Units', 'normalized', 'Color', cmpCol(k,:), 'FontSize', 6, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    end
    set(ax, 'XLim', [0 1], 'YLim', [0 1], 'FontSize', 7);
    xlabel(ax, 'False-positive rate', 'FontSize', 7);
    ylabel(ax, 'True-positive rate', 'FontSize', 7);
    title(ax, sprintf('Same %d mice, same folds', height(cmpPred)), 'FontSize', 8);
    panelLetter(fig, ax, 'd');

    % (e) held-out probability per mouse, for the three feature sets
    ax = axes(fig, 'Position', [0.375 0.195 0.115 0.215]); hold(ax, 'on');
    for k = 1:3
        pk = cmpPred.(probCols{k});
        for g = 1:2
            sel = yC == (g - 1);
            x = k + (g - 1.5) * 0.35;
            scatter(ax, x + (rand(sum(sel),1)-0.5)*0.12, pk(sel), 14, genoColors(g,:), ...
                'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.25);
        end
    end
    yline(ax, 0.5, 'k:');
    set(ax, 'XTick', 1:3, 'XTickLabel', {'PSD', '+window', '+peak'}, ...
        'XLim', [0.4 3.6], 'YLim', [0 1], 'FontSize', 7);
    xtickangle(ax, 30);
    ylabel(ax, 'Predicted P(Het)', 'FontSize', 7);   % shortened, as in panel b
    title(ax, {'Predictions', '(blue WT, magenta Het)'}, 'FontSize', 7.5);
    panelLetter(fig, ax, 'e');

    % (f) selection frequency of the window-mean model
    ax = axes(fig, 'Position', [0.665 0.165 0.245 0.245]); hold(ax, 'on');
    nShow = min(12, height(cmpCoef));
    sf = cmpCoef.selection_frequency_LOMO(1:nShow);         % table is sorted already
    fn = cmpCoef.feature(1:nShow);
    barh(ax, nShow:-1:1, sf, 'FaceColor', cmpCol(2,:), 'EdgeColor', 'none', 'FaceAlpha', 0.85);
    set(ax, 'YTick', 1:nShow, 'YTickLabel', flipud(fn), 'FontSize', 6, ...
        'YLim', [0.3 nShow + 0.7], 'XLim', [0 1]);
    xlabel(ax, 'Selection frequency across folds', 'FontSize', 7);
    title(ax, 'PSD + window means: most-selected features', 'FontSize', 7);
    panelLetter(fig, ax, 'f');
end

figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), 'PaperPosition', [0 0 figPos(3:4)]);
% Match the paper to the figure, otherwise -dpdf falls back to A4 and the
% artwork sits inside a band of white that \includegraphics scales along with
% it (same fix as in Fig3_ERSP_ITC.m and Fig5_basal_PSD.m).
figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), ...
         'PaperPosition', [0 0 figPos(3:4)]);
% Until 2026-11-02 Figures/Fig6_* was a hand-edited layout (Figures_manual/)
% and this script wrote to Figures/auto/.  Removing LASSO-II from panels a-c
% changed the layout, so the generated figure is the figure again; the old
% hand-edited SVG is kept in Results/backup_meeting_M1-M11_20261102/.
print(fig, fullfile(dirFigures, 'Fig6_LASSO_classification.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'Fig6_LASSO_classification.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'Fig6_LASSO_classification.pdf'), '-dpdf');
fprintf('Figure 6 saved to %s\n', dirFigures);

% ---- helper --------------------------------------------------------------
function panelLetter(fig, ax, letter)
% Place a bold panel letter just above and left of an axis.
%
% Axis-normalised placement (text(ax, -0.28, 1.06, ...)) puts the letter a
% fixed fraction of the AXIS width to the left, which for the narrow panels
% here landed on the neighbouring panel's y-label.  Anchoring to the axis
% position in figure coordinates keeps every letter the same distance from
% its own panel regardless of how wide that panel is.
drawnow;
pos = get(ax, 'Position');
annotation(fig, 'textbox', ...
    [max(pos(1) - 0.055, 0.004), min(pos(2) + pos(4) + 0.012, 0.975), 0.04, 0.02], ...
    'String', letter, 'FontWeight', 'bold', 'FontSize', 11, ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'middle');
end
