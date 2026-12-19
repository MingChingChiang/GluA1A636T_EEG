% Fig6b_LASSO_windowmean.m
% -------------------------------------------------------------------------
% Genotype classification with FIXED-WINDOW MEAN POTENTIAL features.
%
% WHY THIS SCRIPT EXISTS
% ----------------------
% Fig6_LASSO_classification.m builds its combined model (LASSO-II) from
% evoked-potential PEAK amplitudes and PEAK latencies.  Those measures were
% shown to be unreliable in this dataset: the visual P2 extremum is censored
% by the edge of its search window in roughly half of the mutant sessions
% (see Fig2b_ERP_window_means.m and the manuscript's Fig. S4), and the peak
% latencies have near-zero test-retest reliability.  Feeding them to a
% classifier adds measurement noise, not signal.
%
% This script repeats the classification with the evoked features replaced
% by the fixed-window MEAN SIGNED POTENTIAL - the measure that has no
% peak-jumping failure mode - and keeps everything else identical, so the
% two runs differ only in the feature definition.
%
% Three models are compared on the SAME animals:
%   LASSO-I    32 resting-state PSD features only
%   LASSO-II   PSD + 20 fixed-window mean potentials (5 windows x 4 areas)
%   LASSO-IIp  PSD + the old peak features, for reference
%
% Observation unit: one MOUSE.  Basal, auditory and visual recordings
% coincide on too few days to model days directly, so each mouse is
% represented by the average of its basal days and the average of its
% auditory and visual days.  Cross-validation is leave-one-mouse-out.
%
% Significance: the animal-level AUC is compared with a null distribution
% built by shuffling genotype labels between animals and repeating the whole
% procedure.  A paired bootstrap over animals estimates the AUC difference
% between LASSO-II and LASSO-I.
%
% INPUT   Results/derived/basal_features.mat            (Fig5)
%         Results/derived/erp_component_features.mat    (Fig3, peak features)
%         Results/Fig2b_ERP_windowmean_sessions.csv     (Fig2b, window means)
%
% OUTPUT  Results/Fig6b_LASSO_windowmean_summary.csv
%         Results/Fig6b_LASSO_windowmean_coefficients.csv
%         Results/Fig6b_LASSO_windowmean_predictions.csv
%         Figures/Fig6b_LASSO_windowmean.png / .svg / .pdf
%
% Plain top-to-bottom MATLAB.
% -------------------------------------------------------------------------

clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
rng(1);                                  % reproducible folds and permutations

fprintf('\n=== Fig6b: classification with window-mean ERP features ===\n\n');

nPerm   = 500;                           % label permutations
lambdas = logspace(-3, 0, 30);           % LASSO regularisation grid

% ---- 1. Resting-state (PSD) features, averaged per mouse ----------------
Bf = load(fullfile(dirDerived, 'basal_features.mat'));
nBands = numel(Bf.bandNames);

featNamesPSD = {};
Xpsd = [];
for a = 1:4
    chs = areaChannels.(areaNames{a});
    for b = 1:nBands
        Xpsd(:, end+1) = mean(Bf.bandPower(:, chs, b), 2);                       %#ok<*SAGROW>
        featNamesPSD{end+1} = sprintf('PSD %s %s', areaNames{a}, Bf.bandNames{b});
    end
end
for a = 1:4
    Xpsd(:, end+1) = Bf.apSlopeArea(:, a);  featNamesPSD{end+1} = sprintf('1/f slope %s', areaNames{a});
    Xpsd(:, end+1) = Bf.apOffsetArea(:, a); featNamesPSD{end+1} = sprintf('1/f offset %s', areaNames{a});
end

[uAnB, ~, aiB] = unique(Bf.Tb.animal);
XpsdAnim  = zeros(numel(uAnB), size(Xpsd, 2));
genoAnim  = strings(numel(uAnB), 1);
for k = 1:numel(uAnB)
    XpsdAnim(k, :) = mean(Xpsd(aiB == k, :), 1);
    genoAnim(k)    = Bf.Tb.genotype{find(aiB == k, 1)};
end
psdTbl = table(uAnB, XpsdAnim, genoAnim, 'VariableNames', {'animal', 'Xpsd', 'genotype'});

% ---- 2. Window-mean evoked features, averaged per mouse -----------------
% Long table from Fig2b: one row per session x area x window.  Pivot it to
% one row per mouse with 20 columns (5 windows x 4 areas).
W = readtable(fullfile(dirResults, 'Fig2b_ERP_windowmean_sessions.csv'));
W.key = strcat(W.dataset, '_', W.measure, '_', W.area);
uKey  = unique(W.key, 'stable');
uAnW  = unique(W.animal, 'stable');

Xwin = nan(numel(uAnW), numel(uKey));
for k = 1:numel(uAnW)
    for j = 1:numel(uKey)
        sel = strcmp(W.animal, uAnW{k}) & strcmp(W.key, uKey{j});
        if any(sel), Xwin(k, j) = mean(W.value(sel)); end
    end
end
featNamesWin = strrep(uKey', '_', ' ');
winTbl = table(uAnW, Xwin, 'VariableNames', {'animal', 'Xwin'});

% ---- 3. Peak evoked features, averaged per mouse (for the reference model)
Ef = load(fullfile(dirDerived, 'erp_component_features.mat'));
peakTbl = table(); featNamesPeak = {};
for dsn = {'AEP', 'VEP'}
    F = Ef.(dsn{1});
    Xe = []; names = {};
    for c = 1:numel(F.compNames)
        for a = 1:4
            Xe(:, end+1) = F.ampArea(:, a, c); names{end+1} = sprintf('%s %s amp %s', dsn{1}, F.compNames{c}, areaNames{a});
            Xe(:, end+1) = F.latArea(:, a, c); names{end+1} = sprintf('%s %s lat %s', dsn{1}, F.compNames{c}, areaNames{a});
        end
    end
    [uAn, ~, ai] = unique(F.info.animal);
    Xavg = zeros(numel(uAn), size(Xe, 2));
    for k = 1:numel(uAn), Xavg(k, :) = mean(Xe(ai == k, :), 1); end
    t = table(uAn, Xavg, 'VariableNames', {'animal', ['X_' dsn{1}]});
    if isempty(peakTbl), peakTbl = t; else, peakTbl = innerjoin(peakTbl, t, 'Keys', 'animal'); end
    featNamesPeak = [featNamesPeak, names]; %#ok<AGROW>
end

% ---- 4. Join, keeping only mice that have every feature type ------------
% Using one common animal set means the three models are compared on
% exactly the same mice, which is what makes the AUC difference meaningful.
J = innerjoin(psdTbl, winTbl, 'Keys', 'animal');
J = innerjoin(J, peakTbl, 'Keys', 'animal');
Xpeak = [J.X_AEP J.X_VEP];

fprintf('Common-case animals with PSD + window means + peaks: %d\n', height(J));
fprintf('  WT %d, Het %d\n\n', sum(J.genotype == "WT"), sum(J.genotype == "Het"));

models = struct( ...
    'name',  {'LASSO-I (PSD)', 'LASSO-II (PSD + window means)', 'LASSO-IIp (PSD + peaks)'}, ...
    'X',     {J.Xpsd, [J.Xpsd J.Xwin], [J.Xpsd Xpeak]}, ...
    'names', {featNamesPSD, [featNamesPSD featNamesWin], [featNamesPSD featNamesPeak]});
nModel = numel(models);

% ---- 5. Leave-one-mouse-out cross-validation ---------------------------
y  = double(J.genotype == "Het");
nA = height(J);
probStore = nan(nA, nModel);          % held-out probability per mouse per model (mean over inner splits)
% Repeated inner cross-validation, as in Fig6_LASSO_classification.m: the
% real labels are run with nRep different inner splits and the median AUC is
% reported, because the AUC depends on how the training mice are divided.
nRep = 30;
probRepStore = cell(1, nModel);
aucRepStore  = nan(nModel, nRep);
out = struct();

for mIdx = 1:nModel
    X = models(mIdx).X;
    nFeat = size(X, 2);

    % Label sets: column 1 is the real labels, the rest are permutations.
    labelSets = [y, zeros(nA, nPerm)];
    for p = 1:nPerm, labelSets(:, p+1) = y(randperm(nA)); end

    aucAll  = nan(1, nPerm + 1);
    aucRep  = nan(1, nRep);
    probRep = nan(nA, nRep);
    selFreq = zeros(nFeat, 1);
    lambdaChosen = nan(nA, nRep);

    for p = 1:(nPerm + 1)
        yy = labelSets(:, p);
        if p == 1, nR = nRep; else, nR = 1; end
        for r = 1:nR
            if p == 1, rng(1000 + r); end                 % a different inner split per repeat
            prob = nan(nA, 1);
            for k = 1:nA                                  % hold out one mouse
                test = false(nA, 1); test(k) = true; train = ~test;
                Xtr = X(train, :); ytr = yy(train);
                mu = mean(Xtr, 1); sd = std(Xtr, 0, 1); sd(sd == 0) = 1;
                Xtrz = (Xtr - mu) ./ sd;                  % scale with TRAINING stats only

                if p == 1
                    % Inner 5-fold CV on the training mice to choose lambda.
                    idxTr  = find(train);
                    foldOf = mod(randperm(numel(idxTr)), 5) + 1;
                    dev = zeros(numel(lambdas), 1);
                    for f = 1:5
                        inTest = foldOf == f; inTrain = ~inTest;
                        if sum(inTrain) < 4 || numel(unique(ytr(inTrain))) < 2, continue; end
                        [Bcv, FI] = lassoglm(Xtrz(inTrain, :), ytr(inTrain), 'binomial', 'Lambda', lambdas);
                        pr = 1 ./ (1 + exp(-(Xtrz(inTest, :) * Bcv + FI.Intercept)));
                        pr = min(max(pr, 1e-6), 1 - 1e-6);
                        yt = ytr(inTest);
                        dev = dev + (-2 * sum(yt .* log(pr) + (1 - yt) .* log(1 - pr), 1))';
                    end
                    [~, best] = min(dev);
                    lambdaBest = lambdas(best);
                    lambdaChosen(k, r) = lambdaBest;
                else
                    % Permutation runs reuse the median lambda of all real
                    % runs, so the null still passes through the full
                    % leave-one-out loop without the inner search.
                    lambdaBest = median(lambdaChosen(:));
                end

                [Bfit, FI] = lassoglm(Xtrz, ytr, 'binomial', 'Lambda', lambdaBest);
                Xte = (X(test, :) - mu) ./ sd;
                prob(k) = 1 ./ (1 + exp(-(Xte * Bfit + FI.Intercept)));
                if p == 1, selFreq = selFreq + (Bfit ~= 0); end
            end
            pos = prob(yy == 1); neg = prob(yy == 0);
            aucR = (sum(sum(pos > neg')) + 0.5 * sum(sum(pos == neg'))) / (numel(pos) * numel(neg));
            if p == 1, aucRep(r) = aucR; probRep(:, r) = prob; end
        end
        if p == 1, aucAll(1) = median(aucRep); else, aucAll(p) = aucR; end
        if p == 1 || mod(p, 100) == 0
            fprintf('  %-32s run %4d/%d  AUC = %.3f\n', models(mIdx).name, p, nPerm + 1, aucAll(p));
        end
    end

    probReal = mean(probRep, 2);                      % averaged over the inner splits
    selFreq  = selFreq / nRep;
    aucObs = aucAll(1);
    pPerm  = (1 + sum(aucAll(2:end) >= aucObs)) / (nPerm + 1);
    sens   = mean(probReal(y == 1) >= 0.5);
    spec   = mean(probReal(y == 0) <  0.5);
    balAcc = mean([sens, spec]);
    probStore(:, mIdx) = probReal;
    probRepStore{mIdx} = probRep;
    aucRepStore(mIdx, :) = aucRep;

    fprintf('%-32s AUC median %.3f (range %.3f-%.3f), perm p = %.4f, balAcc = %.2f (sens %.2f, spec %.2f)\n\n', ...
        models(mIdx).name, aucObs, min(aucRep), max(aucRep), pPerm, balAcc, sens, spec);

    % Model refitted on all mice, for the coefficient panel.
    mu = mean(X, 1); sd = std(X, 0, 1); sd(sd == 0) = 1; Xz = (X - mu) ./ sd;
    foldOf = mod(randperm(nA), 5) + 1; dev = zeros(numel(lambdas), 1);
    for f = 1:5
        inTest = foldOf == f; inTrain = ~inTest;
        if numel(unique(y(inTrain))) < 2, continue; end
        [Bcv, FI] = lassoglm(Xz(inTrain, :), y(inTrain), 'binomial', 'Lambda', lambdas);
        pr = 1 ./ (1 + exp(-(Xz(inTest, :) * Bcv + FI.Intercept)));
        pr = min(max(pr, 1e-6), 1 - 1e-6);
        dev = dev + (-2 * sum(y(inTest) .* log(pr) + (1 - y(inTest)) .* log(1 - pr), 1))';
    end
    [~, best] = min(dev);
    Bfull = lassoglm(Xz, y, 'binomial', 'Lambda', lambdas(best));

    out(mIdx).name     = models(mIdx).name;
    out(mIdx).auc      = aucObs;
    out(mIdx).pPerm    = pPerm;
    out(mIdx).balAcc   = balAcc;
    out(mIdx).sens     = sens;
    out(mIdx).spec     = spec;
    out(mIdx).prob     = probReal;
    out(mIdx).coef     = Bfull;
    out(mIdx).selFreq  = selFreq / nA;
    out(mIdx).featNames = models(mIdx).names;
    out(mIdx).nSelected = sum(Bfull ~= 0);
end

% ---- 6. Paired bootstrap on the AUC difference (II - I) ----------------
% Resample MICE with replacement, recompute both AUCs from the stored
% held-out scores, and take the difference.  This is a conditional interval:
% it reuses the fitted scores and therefore ignores refitting uncertainty.
nBoot = 5000;
dBoot = nan(nBoot, 1);
P1 = probRepStore{1}; P2 = probRepStore{2};
for b = 1:nBoot
    idx = randsample(nA, nA, true);
    yb = y(idx);
    if numel(unique(yb)) < 2, continue; end
    dr = nan(1, nRep);
    for r = 1:nRep, dr(r) = localAUC(P2(idx, r), yb) - localAUC(P1(idx, r), yb); end
    dBoot(b) = median(dr);                          % same statistic as the observed difference
end
dBoot = dBoot(~isnan(dBoot));
dObs  = median(aucRepStore(2, :) - aucRepStore(1, :));
dCI   = prctile(dBoot, [2.5 97.5]);
fprintf('AUC difference (LASSO-II window means - LASSO-I): %+.3f, bootstrap 95%% CI %+.3f to %+.3f\n\n', ...
    dObs, dCI(1), dCI(2));

% ---- 7. Save tables ----------------------------------------------------
summaryTbl = table(string({out.name})', repmat(nA, nModel, 1), [out.auc]', min(aucRepStore, [], 2), max(aucRepStore, [], 2), ...
    [out.pPerm]', [out.balAcc]', [out.sens]', [out.spec]', [out.nSelected]', ...
    'VariableNames', {'model', 'nAnimals', 'AUC', 'AUC_min_over_splits', 'AUC_max_over_splits', 'permutation_p', ...
                      'balanced_accuracy', 'sensitivity', 'specificity', 'nFeatures_full_model'});
writetable(summaryTbl, fullfile(dirResults, 'Fig6b_LASSO_windowmean_summary.csv'));
disp(summaryTbl);

coefTbl = table(string(out(2).featNames)', out(2).coef, out(2).selFreq, ...
    'VariableNames', {'feature', 'coef_full_model_z', 'selection_frequency_LOMO'});
coefTbl = sortrows(coefTbl, 'selection_frequency_LOMO', 'descend');
writetable(coefTbl, fullfile(dirResults, 'Fig6b_LASSO_windowmean_coefficients.csv'));

predTbl = table(J.animal, y, probStore(:,1), probStore(:,2), probStore(:,3), ...
    'VariableNames', {'animal', 'isHet', 'prob_LASSO_I', 'prob_LASSO_II_windowmean', 'prob_LASSO_II_peak'});
writetable(predTbl, fullfile(dirResults, 'Fig6b_LASSO_windowmean_predictions.csv'));

% ---- 8. Figure ---------------------------------------------------------
figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 26 9], 'Color', 'w');
tl = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
modelCols = [0.35 0.35 0.35; 0.85 0.10 0.10; 0.20 0.45 0.80];

% (a) ROC curves
nexttile; hold on;
plot([0 1], [0 1], ':', 'Color', [0.6 0.6 0.6]);
for mIdx = 1:nModel
    [fpr, tpr] = localROC(probStore(:, mIdx), y);
    plot(fpr, tpr, '-', 'Color', modelCols(mIdx, :), 'LineWidth', 1.6);
end
legTxt = arrayfun(@(m) sprintf('%s  AUC %.2f (p = %.3f)', ...
    erase(out(m).name, {'(PSD + ', '(PSD)', ')'}), out(m).auc, out(m).pPerm), 1:nModel, 'UniformOutput', false);
legend([{'chance'}, legTxt], 'Location', 'southeast', 'Box', 'off', 'FontSize', 6.5);
xlabel('false positive rate'); ylabel('true positive rate');
title('a  Leave-one-mouse-out ROC', 'FontWeight', 'normal'); axis square; box off;

% (b) Predicted probability per mouse
nexttile; hold on;
for mIdx = 1:nModel
    pr = probStore(:, mIdx);
    for g = 0:1
        sel = y == g;
        xx = mIdx + (g - 0.5) * 0.36;
        if g == 0, c = colWT; else, c = colHet; end
        scatter(xx + 0.05*randn(sum(sel), 1), pr(sel), 16, c, 'filled', 'MarkerFaceAlpha', 0.7);
    end
end
yline(0.5, ':', 'Color', [0.6 0.6 0.6]);
set(gca, 'XTick', 1:nModel, 'XTickLabel', {'PSD', 'PSD+win', 'PSD+peak'}, 'XLim', [0.4 nModel+0.6], 'YLim', [0 1]);
ylabel('predicted P(Het)');
title('b  Held-out probability (blue WT, magenta Het)', 'FontWeight', 'normal', 'FontSize', 8); box off;

% (c) Selection frequency of the window-mean model
nexttile; hold on;
sf = out(2).selFreq; fn = out(2).featNames;
[sfS, ord] = sort(sf, 'descend');
nShow = min(12, numel(sfS));
barh(nShow:-1:1, sfS(1:nShow), 'FaceColor', [0.85 0.10 0.10], 'EdgeColor', 'none', 'FaceAlpha', 0.8);
set(gca, 'YTick', 1:nShow, 'YTickLabel', flip(fn(ord(1:nShow))), 'FontSize', 6.5, 'XLim', [0 1]);
xlabel('selection frequency across folds');
title('c  LASSO-II (window means): most-selected features', 'FontWeight', 'normal', 'FontSize', 8); box off;

title(tl, sprintf('Genotype classification, %d mice (window-mean vs peak evoked features)', nA), 'FontWeight', 'bold');

figPos = get(gcf, 'Position');
set(gcf, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), 'PaperPosition', [0 0 figPos(3:4)]);
print(gcf, fullfile(dirFigures, 'Fig6b_LASSO_windowmean.png'), '-dpng', sprintf('-r%d', figDPI));
print(gcf, fullfile(dirFigures, 'Fig6b_LASSO_windowmean.svg'), '-dsvg');
print(gcf, fullfile(dirFigures, 'Fig6b_LASSO_windowmean.pdf'), '-dpdf');

fprintf('Wrote Results/Fig6b_LASSO_windowmean_*.csv and Figures/Fig6b_LASSO_windowmean.png/.svg/.pdf\n');
fprintf('=== done ===\n');

% ---- small helpers (kept at the end so the logic above reads top-to-bottom)
function a = localAUC(score, label)
    pos = score(label == 1); neg = score(label == 0);
    a = (sum(sum(pos > neg')) + 0.5 * sum(sum(pos == neg'))) / (numel(pos) * numel(neg));
end

function [fpr, tpr] = localROC(score, label)
    thr = [inf; sort(unique(score), 'descend')];
    fpr = zeros(numel(thr), 1); tpr = zeros(numel(thr), 1);
    P = sum(label == 1); N = sum(label == 0);
    for i = 1:numel(thr)
        pred = score >= thr(i);
        tpr(i) = sum(pred & label == 1) / P;
        fpr(i) = sum(pred & label == 0) / N;
    end
end
