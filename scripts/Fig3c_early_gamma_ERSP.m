% Fig3c_early_gamma_ERSP.m
% -------------------------------------------------------------------------
% EARLY-WINDOW gamma-band event-related spectral perturbation (ERSP, dB)
% in the cortical area that receives the stimulus.
%
% Mirrors Fig3b_early_gamma_ITC.m, using the exact same primary C15 Morlet
% wavelet data (Results/derived/TF_rerun_v2_{WT,Het}_{AEP,VEP}.mat,
% baseline -1000..-200 ms), early windows (0-80 ms AEP, 0-140 ms VEP),
% gamma bands (low-gamma 31-55 Hz, high-gamma 65-100 Hz; from
% config_project.m), and LMEM specification:
%
%   ersp_dB ~ genotype + cohort + (1 | animal)
%
% Confirmatory family (4 tests, Holm-Bonferroni):
%   low- and high-gamma in AC for AEP, and in VC for VEP.
% Exploratory family (12 tests, Benjamini-Hochberg):
%   all other area x gamma band x modality combinations.
%
% INPUT   Results/derived/TF_rerun_v2_{WT,Het}_{AEP,VEP}.mat
% OUTPUT  Results/Fig3c_early_gamma_ERSP_LMEM.csv
%         Results/Fig3c_early_gamma_ERSP_sessions.csv
%         Figures/Fig3c_early_gamma_ERSP.png / .svg / .pdf
% -------------------------------------------------------------------------

clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

fprintf('\n=== Fig3c: early-window gamma ERSP ===\n\n');

% ---- 1. Define the early windows and the target areas -------------------
modList = { ...
    'AEP',   0,  80, 'AC'; ...
    'VEP',   0, 140, 'VC'};
nMod = size(modList, 1);

% Gamma bands from config_project.m (low 31-55 Hz, high 65-100 Hz).
gammaBands = {'lowGamma', 'highGamma'};

% ---- 2. Collect session-level early-window ERSP -------------------------
rowDataset  = {};
rowGenotype = {};
rowAnimal   = {};
rowCohort   = {};
rowDay      = [];
rowDayKey   = {};
rowArea     = {};
rowBand     = {};
rowERSP     = [];      % ERSP in dB (relative to -1000..-200 ms baseline)

for iMod = 1:nMod
    dsName = modList{iMod, 1};
    tLo    = modList{iMod, 2};
    tHi    = modList{iMod, 3};

    for iGeno = 1:2
        genotypes = {'WT', 'Het'};
        gName     = genotypes{iGeno};

        fin = fullfile(dirDerived, sprintf('TF_rerun_v2_%s_%s.mat', gName, dsName));
        S   = load(fin, 'ersp', 'tOut', 'freqs', 'sessionInfo', 'vNames');
        S.ersp    = S.ersp(:, :, :, :, strcmp(S.vNames, 'C15'), 1);  % primary C15, baseline -1000..-200 ms
        S.tfTimes = S.tOut * 1000;                                    % s -> ms
        S.tfFreqs = S.freqs;

        tSel = S.tfTimes >= tLo & S.tfTimes <= tHi;
        nSess = size(S.ersp, 1);

        fprintf('%-4s %-4s : %d sessions, %d time points in %g-%g ms\n', ...
            dsName, gName, nSess, sum(tSel), tLo, tHi);

        for s = 1:nSess
            for iArea = 1:numel(areaNames)
                aName = areaNames{iArea};
                chans = areaChannels.(aName);

                for iB = 1:numel(gammaBands)
                    bName = gammaBands{iB};
                    bIdx  = find(strcmp(bandNames, bName));
                    fSel  = S.tfFreqs >= bandEdges(bIdx, 1) & S.tfFreqs <= bandEdges(bIdx, 2);

                    % Average ERSP (dB) over the two homologous electrodes,
                    % frequencies of the band, and the early time window.
                    val = mean(S.ersp(s, chans, fSel, tSel), [2 3 4]);

                    rowDataset{end+1, 1}  = dsName;   %#ok<*SAGROW>
                    rowGenotype{end+1, 1} = gName;
                    rowAnimal{end+1, 1}   = char(S.sessionInfo.animal(s));
                    rowCohort{end+1, 1}   = num2str(S.sessionInfo.cohort(s));
                    rowDay(end+1, 1)      = S.sessionInfo.dayIndex(s);
                    rowDayKey{end+1, 1}   = char(S.sessionInfo.dayKey(s));
                    rowArea{end+1, 1}     = aName;
                    rowBand{end+1, 1}     = bName;
                    rowERSP(end+1, 1)     = double(val);
                end
            end
        end
    end
end

T = table(rowDataset, rowGenotype, rowAnimal, rowCohort, rowDay, rowDayKey, rowArea, rowBand, rowERSP, ...
    'VariableNames', {'dataset', 'genotype', 'animal', 'cohort', 'dayIndex', 'dayKey', 'area', 'band', 'ersp_dB'});

T.genotype = categorical(T.genotype, {'WT', 'Het'});
T.animal   = categorical(T.animal);
T.cohort   = categorical(T.cohort);

writetable(T, fullfile(dirResults, 'Fig3c_early_gamma_ERSP_sessions.csv'));
fprintf('\nSession-level table: %d rows\n\n', height(T));

% ---- 3. LMEM for every dataset x area x gamma band ----------------------
% Model:  ersp_dB ~ genotype + cohort + (1 | animal)
resDataset = {};
resArea    = {};
resBand    = {};
resEst     = [];
resCILo    = [];
resCIHi    = [];
resT       = [];
resDF      = [];
resP       = [];
resG       = [];
resNAnimWT = [];
resNAnimHet = [];
resNSessWT = [];
resNSessHet = [];

for iMod = 1:nMod
    dsName = modList{iMod, 1};

    for iArea = 1:numel(areaNames)
        aName = areaNames{iArea};

        for iB = 1:numel(gammaBands)
            bName = gammaBands{iB};

            sub = T(strcmp(T.dataset, dsName) & strcmp(T.area, aName) & ...
                    strcmp(T.band, bName), :);
            if isempty(sub), continue; end

            lme = fitlme(sub, 'ersp_dB ~ genotype + cohort + (1|animal)');
            idx = strcmp(lme.Coefficients.Name, 'genotype_Het');

            % Hedges' g on ANIMAL means: one value per mouse.
            gA    = findgroups(sub.animal);
            aMean = splitapply(@mean, sub.ersp_dB, gA);
            aHet  = false(size(aMean));
            for a = 1:numel(aMean)
                aHet(a) = any(sub.genotype(gA == a) == 'Het');
            end
            xWT = aMean(~aHet); xHet = aMean(aHet);
            nWT = numel(xWT);   nHet = numel(xHet);
            sPooled = sqrt(((nWT-1)*var(xWT) + (nHet-1)*var(xHet)) / (nWT + nHet - 2));
            d = (mean(xHet) - mean(xWT)) / sPooled;
            g = d * (1 - 3 / (4*(nWT + nHet) - 9));

            resDataset{end+1, 1} = dsName;
            resArea{end+1, 1}    = aName;
            resBand{end+1, 1}    = bName;
            resEst(end+1, 1)     = lme.Coefficients.Estimate(idx);
            resCILo(end+1, 1)    = lme.Coefficients.Lower(idx);
            resCIHi(end+1, 1)    = lme.Coefficients.Upper(idx);
            resT(end+1, 1)       = lme.Coefficients.tStat(idx);
            resDF(end+1, 1)      = lme.Coefficients.DF(idx);
            resP(end+1, 1)       = lme.Coefficients.pValue(idx);
            resG(end+1, 1)       = g;
            resNAnimWT(end+1, 1)  = nWT;
            resNAnimHet(end+1, 1) = nHet;
            resNSessWT(end+1, 1)  = sum(sub.genotype == 'WT');
            resNSessHet(end+1, 1) = sum(sub.genotype == 'Het');
        end
    end
end

R = table(resDataset, resArea, resBand, resEst, resCILo, resCIHi, resT, resDF, resP, resG, ...
    resNAnimWT, resNAnimHet, resNSessWT, resNSessHet, ...
    'VariableNames', {'dataset', 'area', 'band', 'estimate_dB', 'CIlow_dB', 'CIhigh_dB', ...
                      'tStat', 'DF', 'pValue', 'hedgesG', ...
                      'nAnimals_WT', 'nAnimals_Het', 'nSessions_WT', 'nSessions_Het'});

% ---- 4. Holm correction (confirmatory) & BH (exploratory) ---------------
isPrimary = false(height(R), 1);
for iMod = 1:nMod
    isPrimary = isPrimary | (strcmp(R.dataset, modList{iMod,1}) & strcmp(R.area, modList{iMod,4}));
end

R.family = repmat({'Exploratory'}, height(R), 1);
R.family(isPrimary) = {'Confirmatory'};
R.adjP = nan(height(R), 1);

% Holm-Bonferroni, 4 confirmatory tests.
pPrim = R.pValue(isPrimary);
[pSort, ord] = sort(pPrim);
m = numel(pSort); adj = nan(m,1); running = 0;
for i = 1:m
    running = max(running, (m - i + 1) * pSort(i));
    adj(i) = min(1, running);
end
tmp = nan(m,1); tmp(ord) = adj;
R.adjP(isPrimary) = tmp;

% Benjamini-Hochberg, 12 exploratory tests.
pSec = R.pValue(~isPrimary);
[pSort, ord] = sort(pSec);
m = numel(pSort); adj = nan(m,1); running = 1;
for i = m:-1:1
    running = min(running, m / i * pSort(i));
    adj(i) = running;
end
tmp = nan(m,1); tmp(ord) = adj;
R.adjP(~isPrimary) = tmp;

writetable(R, fullfile(dirResults, 'Fig3c_early_gamma_ERSP_LMEM.csv'));

fprintf('--- Confirmatory family (Holm-corrected) ---\n');
disp(R(isPrimary, {'dataset','area','band','estimate_dB','CIlow_dB','CIhigh_dB','tStat','DF','pValue','adjP','hedgesG'}));

fprintf('--- Exploratory, adjP < 0.05 (BH) ---\n');
sig = R(~isPrimary & R.adjP < 0.05, :);
if isempty(sig)
    fprintf('(none)\n');
else
    disp(sig(:, {'dataset','area','band','estimate_dB','tStat','DF','pValue','adjP','hedgesG'}));
end

% ---- 5. Figure: one dot per mouse, sensory area highlighted -------------
figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 20 9], 'Color', 'w');
tl = tiledlayout(1, nMod, 'Padding', 'compact', 'TileSpacing', 'compact');

for iMod = 1:nMod
    dsName  = modList{iMod, 1};
    sensory = modList{iMod, 4};
    nexttile; hold on;

    xPos = 0;
    xtickPos = []; xtickLab = {};
    for iArea = 1:numel(areaNames)
        aName = areaNames{iArea};
        for iB = 1:numel(gammaBands)
            bName = gammaBands{iB};
            xPos = xPos + 1;

            sub = T(strcmp(T.dataset, dsName) & strcmp(T.area, aName) & ...
                    strcmp(T.band, bName), :);
            gA = findgroups(sub.animal);
            aMean = splitapply(@mean, sub.ersp_dB, gA);
            aHet = false(size(aMean));
            for a = 1:numel(aMean)
                aHet(a) = any(sub.genotype(gA == a) == 'Het');
            end

            alpha = 0.25; if strcmp(aName, sensory), alpha = 0.75; end

            for g = 1:2
                if g == 1, v = aMean(~aHet); col = colWT; else, v = aMean(aHet); col = colHet; end
                xc = xPos + (g - 1.5) * 0.32;
                qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                pc = [min(v(v >= qs(1) - 1.5*iq)), qs, max(v(v <= qs(3) + 1.5*iq))];
                plot(xc*[1 1], pc([1 2]), '-', 'Color', col, 'LineWidth', 0.8);
                plot(xc*[1 1], pc([4 5]), '-', 'Color', col, 'LineWidth', 0.8);
                plot(xc + 0.24/4*[-1 1], pc([1 1]), '-', 'Color', col, 'LineWidth', 0.8);
                plot(xc + 0.24/4*[-1 1], pc([5 5]), '-', 'Color', col, 'LineWidth', 0.8);
                patch(xc + 0.24/2*[-1 1 1 -1], pc([2 2 4 4]), col, 'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
                plot(xc + 0.24/2*[-1 1], pc([3 3]), '-', 'Color', col, 'LineWidth', 1.6);
                scatter(xc + (rand(numel(v),1)-0.5)*0.24*0.8, v, 12, col, 'filled', 'MarkerFaceAlpha', alpha);
            end

            rIdx = find(strcmp(R.dataset, dsName) & strcmp(R.area, aName) & strcmp(R.band, bName));
            if ~isempty(rIdx) && R.adjP(rIdx) < 0.05
                if R.adjP(rIdx) < 0.001,    star = '***';
                elseif R.adjP(rIdx) < 0.01, star = '**';
                else,                       star = '*';
                end
                text(xPos, max(aMean) + 0.10*range(aMean), star, ...
                    'HorizontalAlignment', 'center', 'FontSize', 11);
            end

            if strcmp(bName, 'lowGamma'), bShort = 'low\gamma'; else, bShort = 'high\gamma'; end
            xtickPos(end+1) = xPos;
            xtickLab{end+1} = sprintf('%s %s', aName, bShort);
        end
    end

    yline(0, ':', 'Color', [0.6 0.6 0.6]);
    set(gca, 'XTick', xtickPos, 'XTickLabel', xtickLab, 'XLim', [0.4 xPos+0.6], ...
        'FontSize', 7, 'TickLabelInterpreter', 'tex', 'XTickLabelRotation', 45);
    ylabel('ERSP (dB, early window)');
    title(sprintf('%s, %g-%g ms  (sensory area: %s)', dsName, modList{iMod,2}, modList{iMod,3}, sensory), ...
        'FontWeight', 'normal', 'FontSize', 9);
    box off;
end

title(tl, 'Early-window gamma ERSP (one dot per mouse)', 'FontWeight', 'bold');

figPos = get(gcf, 'Position');
set(gcf, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), 'PaperPosition', [0 0 figPos(3:4)]);
print(gcf, fullfile(dirFigures, 'Fig3c_early_gamma_ERSP.png'), '-dpng', sprintf('-r%d', figDPI));
print(gcf, fullfile(dirFigures, 'Fig3c_early_gamma_ERSP.svg'), '-dsvg');
print(gcf, fullfile(dirFigures, 'Fig3c_early_gamma_ERSP.pdf'), '-dpdf');

fprintf('\nWrote Results/Fig3c_early_gamma_ERSP_LMEM.csv and Figures/Fig3c_early_gamma_ERSP.png/.svg/.pdf\n');
fprintf('=== done ===\n');
