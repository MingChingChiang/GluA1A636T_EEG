% Fig2b_ERP_window_means.m
% -------------------------------------------------------------------------
% Fixed-window MEAN POTENTIAL analysis of the auditory and visual evoked
% responses.
%
% WHY THIS SCRIPT EXISTS
% ----------------------
% Fig2_AEP_VEP.m measures each evoked component by its PEAK (the extremum
% inside a fixed time window) and reports peak amplitude and peak latency.
% A peak measure has a known weakness: when the whole waveform changes
% shape - broader, flatter, or with two humps instead of one - the position
% of the extremum can jump from one hump to the next.  The measured
% "latency" then changes by tens of milliseconds even though nothing in the
% underlying physiology moved by that much.  This is called peak jumping,
% and it inflates both the effect size and the apparent latency shift.
%
% The mean signed potential inside the SAME fixed window has no such
% failure mode.  It integrates the waveform over the window, so it reports
% the net charge (the area under the curve) in that time range and is
% insensitive to where inside the window the extremum happens to sit.  It
% is the more conservative and the more robust measure, and it is the one
% that matches what the eye sees in a grand-average trace: a bigger or
% smaller deflection over a period of time.
%
% This script therefore computes, for every session and every cortical
% area, the mean signed potential inside fixed windows, and tests the
% genotype effect with exactly the same linear mixed-effects model used
% everywhere else in this project.  The peak measures are kept in
% Fig2_AEP_VEP.m; the two analyses are complementary and are reported
% side by side in the manuscript.
%
% WINDOWS (fixed before looking at any genotype contrast)
%   auditory  early  20-80   ms   (the P1 complex)
%             late   100-250 ms   (the following negativity)
%   visual    early  40-140  ms   (the first positivity)
%             late   150-300 ms   (the following negativity)
%             offset 540-640 ms   (the response to light offset at 500 ms)
%
% INPUT   Results/derived/ERP_features_{WT,Het}_{AEP,VEP}.mat
%           produced by S1_extract_ERP_features.m; the variable "erp" holds
%           the session-level trial average (sessions x 8 channels x 8001
%           samples) already baseline-corrected to -200..0 ms.
%
% OUTPUT  Results/Fig2b_ERP_windowmean_LMEM.csv      genotype contrasts
%         Results/Fig2b_ERP_windowmean_sessions.csv  session-level values
%         Figures/Fig2b_ERP_window_means.png / .svg
%
% The script is plain top-to-bottom MATLAB: no functions, no callbacks.
% -------------------------------------------------------------------------

clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

fprintf('\n=== Fig2b: fixed-window mean potentials ===\n\n');

% ---- 1. Define the measurement windows ----------------------------------
% One row per measure: dataset, name, start (ms), end (ms).
% Everything downstream loops over this list, so adding a window here is
% the only edit needed to add a measure.
winList = { ...
    'AEP', 'EarlyMean',  20,  80; ...
    'AEP', 'LateMean',  100, 250; ...
    'VEP', 'EarlyMean',  40, 140; ...
    'VEP', 'LateMean',  150, 300; ...
    'VEP', 'OffsetMean',540, 640};
nWin = size(winList, 1);

% ---- 2. Collect session-level mean potentials ---------------------------
% One row per session x area x window.  Long format is what fitlme wants.
rowDataset  = {};
rowGenotype = {};
rowAnimal   = {};
rowCohort   = {};
rowDay      = [];      % recording day of the animal (1, 2, ...)
rowDayKey   = {};      % unique session id, <animal>_<cohort>_d<day>
rowArea     = {};
rowMeasure  = {};
rowValue    = [];

for iData = 1:2
    datasets = {'AEP', 'VEP'};
    dsName   = datasets{iData};

    for iGeno = 1:2
        genotypes = {'WT', 'Het'};
        gName     = genotypes{iGeno};

        fin = fullfile(dirDerived, sprintf('ERP_features_%s_%s.mat', gName, dsName));
        S   = load(fin, 'erp', 'tERP', 'sessionInfo');
        tms = S.tERP * 1000;                       % seconds -> milliseconds
        nSess = size(S.erp, 1);

        fprintf('%-4s %-4s : %d sessions\n', dsName, gName, nSess);

        for s = 1:nSess
            for iArea = 1:numel(areaNames)
                aName = areaNames{iArea};
                chans = areaChannels.(aName);      % the two homologous electrodes

                % Average the two hemispheres first, then measure.  Doing it
                % in this order (rather than measuring each electrode and
                % averaging the numbers) keeps one value per area per session
                % and matches the rest of the project.
                wave = squeeze(mean(S.erp(s, chans, :), 2));   % 8001 x 1

                for w = 1:nWin
                    if ~strcmp(winList{w, 1}, dsName), continue; end

                    inWin = tms >= winList{w, 3} & tms <= winList{w, 4};
                    val   = mean(wave(inWin));     % mean SIGNED potential, uV

                    rowDataset{end+1, 1}  = dsName;                          %#ok<*SAGROW>
                    rowGenotype{end+1, 1} = gName;
                    rowAnimal{end+1, 1}   = char(S.sessionInfo.animal(s));
                    rowCohort{end+1, 1}   = num2str(S.sessionInfo.cohort(s));
                    rowDay(end+1, 1)      = S.sessionInfo.dayIndex(s);
                    rowDayKey{end+1, 1}   = char(S.sessionInfo.dayKey(s));
                    rowArea{end+1, 1}     = aName;
                    rowMeasure{end+1, 1}  = winList{w, 2};
                    rowValue(end+1, 1)    = val;
                end
            end
        end
    end
end

T = table(rowDataset, rowGenotype, rowAnimal, rowCohort, rowDay, rowDayKey, rowArea, rowMeasure, rowValue, ...
    'VariableNames', {'dataset', 'genotype', 'animal', 'cohort', 'dayIndex', 'dayKey', 'area', 'measure', 'value'});

% fitlme needs categorical predictors with WT as the reference level.
T.genotype = categorical(T.genotype, {'WT', 'Het'});
T.animal   = categorical(T.animal);
T.cohort   = categorical(T.cohort);

writetable(T, fullfile(dirResults, 'Fig2b_ERP_windowmean_sessions.csv'));
fprintf('\nSession-level table: %d rows\n\n', height(T));

% ---- 3. One LMEM per dataset x window x area ----------------------------
% Model:  value ~ genotype + cohort + (1 | animal)
% identical to every other analysis in this project, so the numbers are
% directly comparable with the peak-based results of Fig. 3.
resMeasure = {};
resArea    = {};
resEst     = [];
resSE      = [];
resCILo    = [];
resCIHi    = [];
resT       = [];
resDF      = [];
resP       = [];
resG       = [];          % Hedges g on animal means
resNWT     = [];
resNHet    = [];

for w = 1:nWin
    dsName = winList{w, 1};
    mName  = winList{w, 2};

    for iArea = 1:numel(areaNames)
        aName = areaNames{iArea};

        sub = T(strcmp(T.dataset, dsName) & strcmp(T.measure, mName) & ...
                strcmp(T.area, aName), :);
        if isempty(sub), continue; end

        lme = fitlme(sub, 'value ~ genotype + cohort + (1|animal)');

        % The genotype coefficient is the Het - WT difference in microvolts.
        ci  = coefCI(lme);
        idx = find(strcmp(lme.CoefficientNames, 'genotype_Het'));

        % Hedges g computed on ANIMAL means, so that one mouse counts once
        % and the effect size is comparable with studies that report a
        % single value per animal.
        gAnimal    = findgroups(sub.animal);
        animalMean = splitapply(@mean, sub.value, gAnimal);
        animalIsHet = false(size(animalMean));
        for a = 1:numel(animalMean)
            animalIsHet(a) = any(sub.genotype(gAnimal == a) == 'Het');
        end
        xWT  = animalMean(~animalIsHet);
        xHet = animalMean(animalIsHet);
        nWT = numel(xWT); nHet = numel(xHet);
        sPooled = sqrt(((nWT-1)*var(xWT) + (nHet-1)*var(xHet)) / (nWT + nHet - 2));
        d = (mean(xHet) - mean(xWT)) / sPooled;
        g = d * (1 - 3 / (4*(nWT + nHet) - 9));         % small-sample correction

        resMeasure{end+1, 1} = sprintf('%s_%s', dsName, mName);
        resArea{end+1, 1}    = aName;
        resEst(end+1, 1)     = lme.Coefficients.Estimate(idx);
        resSE(end+1, 1)      = lme.Coefficients.SE(idx);
        resCILo(end+1, 1)    = ci(idx, 1);
        resCIHi(end+1, 1)    = ci(idx, 2);
        resT(end+1, 1)       = lme.Coefficients.tStat(idx);
        resDF(end+1, 1)      = lme.Coefficients.DF(idx);
        resP(end+1, 1)       = lme.Coefficients.pValue(idx);
        resG(end+1, 1)       = g;
        resNWT(end+1, 1)     = nWT;
        resNHet(end+1, 1)    = nHet;
    end
end

R = table(resMeasure, resArea, resEst, resSE, resCILo, resCIHi, resT, resDF, resP, resG, resNWT, resNHet, ...
    'VariableNames', {'measure', 'area', 'estimate', 'SE', 'CIlow', 'CIhigh', 'tStat', 'DF', 'pValue', 'hedgesG', 'nWT', 'nHet'});

% ---- 4. Two-tier multiple-comparison correction -------------------------
% TIER 1 (confirmatory, Holm): the four prioritised contrasts, i.e. the
% early mean potential in the cortical area that receives the stimulus, and
% for completeness the same two areas in the other modality.  Holm is used
% because this family is small and we want strong control.
% TIER 2 (exploratory, Benjamini-Hochberg): everything else.
isPrimary = (strcmp(R.measure, 'AEP_EarlyMean') & strcmp(R.area, 'AC')) | ...
            (strcmp(R.measure, 'VEP_EarlyMean') & strcmp(R.area, 'VC'));

R.family = repmat({'Secondary'}, height(R), 1);
R.family(isPrimary) = {'Primary'};
R.adjP = nan(height(R), 1);

% Holm within the primary family.
pPrim = R.pValue(isPrimary);
[pSort, ord] = sort(pPrim);
m = numel(pSort);
adj = nan(m, 1);
running = 0;
for i = 1:m
    running = max(running, (m - i + 1) * pSort(i));
    adj(i) = min(1, running);
end
tmp = nan(m, 1); tmp(ord) = adj;
R.adjP(isPrimary) = tmp;

% Benjamini-Hochberg within the secondary family.
pSec = R.pValue(~isPrimary);
[pSort, ord] = sort(pSec);
m = numel(pSort);
adj = nan(m, 1);
running = 1;
for i = m:-1:1
    running = min(running, m / i * pSort(i));
    adj(i) = running;
end
tmp = nan(m, 1); tmp(ord) = adj;
R.adjP(~isPrimary) = tmp;

writetable(R, fullfile(dirResults, 'Fig2b_ERP_windowmean_LMEM.csv'));

fprintf('--- Primary (Holm-corrected) ---\n');
disp(R(isPrimary, {'measure','area','estimate','CIlow','CIhigh','tStat','DF','pValue','adjP','hedgesG'}));

fprintf('--- Secondary, adjP < 0.05 (BH) ---\n');
sig = R(~isPrimary & R.adjP < 0.05, :);
if isempty(sig)
    fprintf('(none)\n');
else
    disp(sig(:, {'measure','area','estimate','CIlow','CIhigh','pValue','adjP','hedgesG'}));
end

% ---- 5. Figure: one panel per window, one dot per mouse -----------------
figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 24 12], 'Color', 'w');
tl = tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

for w = 1:nWin
    dsName = winList{w, 1};
    mName  = winList{w, 2};
    nexttile; hold on;

    for iArea = 1:numel(areaNames)
        aName = areaNames{iArea};
        sub = T(strcmp(T.dataset, dsName) & strcmp(T.measure, mName) & ...
                strcmp(T.area, aName), :);

        % Collapse to animal means so each mouse is one dot.
        gA    = findgroups(sub.animal);
        aMean = splitapply(@mean, sub.value, gA);
        aHet  = false(size(aMean));
        for a = 1:numel(aMean)
            aHet(a) = any(sub.genotype(gA == a) == 'Het');
        end

        for g = 1:2
            if g == 1, v = aMean(~aHet); col = colWT; else, v = aMean(aHet); col = colHet; end
            xc = iArea + (g - 1.5) * 0.36;
            % Tukey box plot: quartiles, median, and whiskers to the most extreme
            % value within 1.5 x IQR of the box (Krzywinski & Altman 2014)
            qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
            pc = [min(v(v >= qs(1) - 1.5*iq)), qs, max(v(v <= qs(3) + 1.5*iq))];
            plot(xc*[1 1], pc([1 2]), '-', 'Color', col, 'LineWidth', 0.8);
            plot(xc*[1 1], pc([4 5]), '-', 'Color', col, 'LineWidth', 0.8);
            plot(xc + 0.28/4*[-1 1], pc([1 1]), '-', 'Color', col, 'LineWidth', 0.8);
            plot(xc + 0.28/4*[-1 1], pc([5 5]), '-', 'Color', col, 'LineWidth', 0.8);
            patch(xc + 0.28/2*[-1 1 1 -1], pc([2 2 4 4]), col, 'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
            plot(xc + 0.28/2*[-1 1], pc([3 3]), '-', 'Color', col, 'LineWidth', 1.6);
            scatter(xc + (rand(numel(v),1)-0.5)*0.28*0.8, v, 14, col, 'filled', 'MarkerFaceAlpha', 0.6);
        end

        % Mark the corrected significance above the pair.
        rIdx = find(strcmp(R.measure, sprintf('%s_%s', dsName, mName)) & strcmp(R.area, aName));
        if ~isempty(rIdx) && R.adjP(rIdx) < 0.05
            yTop = max(aMean) + 0.12 * range(aMean);
            if R.adjP(rIdx) < 0.001,    star = '***';
            elseif R.adjP(rIdx) < 0.01, star = '**';
            else,                       star = '*';
            end
            text(iArea, yTop, star, 'HorizontalAlignment', 'center', 'FontSize', 11);
        end
    end

    yline(0, ':', 'Color', [0.6 0.6 0.6]);
    set(gca, 'XTick', 1:numel(areaNames), 'XTickLabel', areaNames, 'XLim', [0.5 numel(areaNames)+0.5]);
    ylabel('mean potential (\muV)');
    title(sprintf('%s %s (%g-%g ms)', dsName, mName, winList{w, 3}, winList{w, 4}), 'FontWeight', 'normal');
    box off;
end

% Legend goes in the empty sixth tile.
nexttile; axis off; hold on;
scatter(nan, nan, 30, colWT,  'filled');
scatter(nan, nan, 30, colHet, 'filled');
legend({'WT', 'Het'}, 'Location', 'west', 'Box', 'off');

title(tl, 'Fixed-window mean signed potential (one dot per mouse; box = 25-75%, line = median, whiskers = 1.5 x IQR)', 'FontWeight', 'bold');

% Same export convention as every other figure script in this project:
% print() writes png, svg and a vector pdf for the LaTeX manuscript.
% Make the paper exactly as large as the figure, so the vector outputs are
% not cut off at the edge of a default A4/letter page.
figPos = get(gcf, 'Position');            % [x y w h] in centimetres
set(gcf, 'PaperUnits', 'centimeters', ...
         'PaperSize', figPos(3:4), ...
         'PaperPosition', [0 0 figPos(3:4)]);

print(gcf, fullfile(dirFigures, 'Fig2b_ERP_window_means.png'), '-dpng', sprintf('-r%d', figDPI));
print(gcf, fullfile(dirFigures, 'Fig2b_ERP_window_means.svg'), '-dsvg');
print(gcf, fullfile(dirFigures, 'Fig2b_ERP_window_means.pdf'), '-dpdf');

fprintf('\nWrote Results/Fig2b_ERP_windowmean_LMEM.csv and Figures/Fig2b_ERP_window_means.png/.svg\n');
fprintf('=== done ===\n');
