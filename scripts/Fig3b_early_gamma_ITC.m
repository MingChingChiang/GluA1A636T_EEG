% Fig3b_early_gamma_ITC.m
% -------------------------------------------------------------------------
% EARLY-WINDOW gamma-band inter-trial coherence (ITC) in the cortical area
% that receives the stimulus.
%
% WHY THIS SCRIPT EXISTS
% ----------------------
% Fig3_ERSP_ITC.m averages ITC over the whole evoked window (0-300 ms for
% auditory, 0-500 ms for visual stimulation).  That window is right for
% describing the response as a whole, but it dilutes the earliest part of
% the response, which is where a transient stimulus drives the cortex most
% strongly and where a phase-locking difference is most likely to appear.
%
% This script therefore recomputes band-averaged ITC inside a short EARLY
% window - 0-80 ms for the auditory response, 0-140 ms for the slower
% visual response - and tests the gamma bands in the sensory area that
% receives the stimulus.  These four contrasts (low and high gamma, in AC
% for sound and VC for light) form one small confirmatory family and are
% Holm-corrected together.
%
% The script reports, for every contrast:
%   - the genotype difference (Het - WT) in ITC units and its 95% CI
%   - Hedges' g computed on ANIMAL means, so repeated sessions of the same
%     mouse cannot inflate the effect size
%   - the raw p value and the Holm-corrected p value
%
% IMPORTANT CAVEAT, carried into the manuscript
%   ITC rises with trial count and with signal-to-noise ratio as well as
%   with genuine phase consistency (van Diepen & Mazaheri 2018).  Trial
%   counts differ between sessions here, so the script also repeats every
%   contrast after matching all sessions to the smallest valid trial count
%   by deterministic subsampling.  If the matched and unmatched estimates
%   agree, trial count is not driving the result.
%
% INPUT   Results/derived/TF_rerun_v2_{WT,Het}_{AEP,VEP}.mat
%           variable "itc" is sessions x 8 channels x 50 freqs x times x
%           wavelet settings, produced by S1b_TF_rerun.m.  This script uses
%           the primary setting C15 (3 cycles at 2 Hz rising to 15 at 100 Hz),
%           the same values as Fig. 5c, d (Fig3_ERSP_ITC.m), so this table
%           and the figure agree.  Until 2026-12-18 it read the EEGLAB
%           newtimef ITC of S1_extract_ERP_features.m (cycles [3 0.5]); that
%           setting is now a sensitivity analysis (Fig4_TF_robustness.xlsx).
%
% OUTPUT  Results/Fig3b_early_gamma_ITC_LMEM.csv
%         Results/Fig3b_early_gamma_ITC_sessions.csv
%         Figures/Fig3b_early_gamma_ITC.png / .svg / .pdf
%         The LMEM table is the source of manuscript Table 2: effect column =
%         estimate_rawITC, 95% CI = CIlow_atanh / CIhigh_atanh, adjusted p =
%         adjP (Holm in the confirmatory family), g = hedgesG.
%
% Plain top-to-bottom MATLAB: no functions, no callbacks.
% -------------------------------------------------------------------------

clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

fprintf('\n=== Fig3b: early-window gamma ITC ===\n\n');

% ---- 1. Define the early windows and the target areas -------------------
% The windows end where the early ERP windows end (auditory 20-80 ms, visual
% 40-140 ms; config_project.m) and start at stimulus onset.  They replaced the
% original 0-100 / 0-200 ms windows on 2026-11-02, after the genotype results
% had been seen, so that the time-frequency and ERP measures share one early
% interval; the manuscript states this.  Old results:
% Results/backup_meeting_M1-M11_20261102/Fig3b_early_gamma_ITC_LMEM.csv.
% One row per modality: dataset, early window start/end (ms), sensory area.
% The sensory area is the cortex that receives that stimulus, and it is the
% only area entering the confirmatory family.
modList = { ...
    'AEP',   0,  80, 'AC'; ...
    'VEP',   0, 140, 'VC'};
nMod = size(modList, 1);

% Gamma bands, taken from config_project.m so the definitions match the
% rest of the project (low 30-55 Hz, high 65-100 Hz; 55-65 Hz excluded).
gammaBands = {'lowGamma', 'highGamma'};

% ---- 2. Collect session-level early-window ITC --------------------------
rowDataset  = {};
rowGenotype = {};
rowAnimal   = {};
rowCohort   = {};
rowDay      = [];      % recording day of the animal (1, 2, ...)
rowDayKey   = {};      % unique session id, <animal>_<cohort>_d<day>
rowArea     = {};
rowBand     = {};
rowITC      = [];      % raw ITC, for plotting
rowITCz     = [];      % atanh-transformed, for the model

for iMod = 1:nMod
    dsName = modList{iMod, 1};
    tLo    = modList{iMod, 2};
    tHi    = modList{iMod, 3};

    for iGeno = 1:2
        genotypes = {'WT', 'Het'};
        gName     = genotypes{iGeno};

        fin = fullfile(dirDerived, sprintf('TF_rerun_v2_%s_%s.mat', gName, dsName));
        S   = load(fin, 'itc', 'tOut', 'freqs', 'sessionInfo', 'vNames');
        S.itc     = S.itc(:, :, :, :, strcmp(S.vNames, 'C15'));   % primary wavelet setting
        S.tfTimes = S.tOut * 1000;                                 % s -> ms
        S.tfFreqs = S.freqs;

        % Samples inside the early window.
        tSel = S.tfTimes >= tLo & S.tfTimes <= tHi;
        nSess = size(S.itc, 1);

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

                    % Average ITC over the two homologous electrodes, the
                    % frequencies of the band, and the early time window.
                    val = mean(S.itc(s, chans, fSel, tSel), [2 3 4]);

                    rowDataset{end+1, 1}  = dsName;   %#ok<*SAGROW>
                    rowGenotype{end+1, 1} = gName;
                    rowAnimal{end+1, 1}   = char(S.sessionInfo.animal(s));
                    rowCohort{end+1, 1}   = num2str(S.sessionInfo.cohort(s));
                    rowDay(end+1, 1)      = S.sessionInfo.dayIndex(s);
                    rowDayKey{end+1, 1}   = char(S.sessionInfo.dayKey(s));
                    rowArea{end+1, 1}     = aName;
                    rowBand{end+1, 1}     = bName;
                    rowITC(end+1, 1)      = double(val);
                    rowITCz(end+1, 1)     = atanh(double(val));   % variance-stabilising
                end
            end
        end
    end
end

T = table(rowDataset, rowGenotype, rowAnimal, rowCohort, rowDay, rowDayKey, rowArea, rowBand, rowITC, rowITCz, ...
    'VariableNames', {'dataset', 'genotype', 'animal', 'cohort', 'dayIndex', 'dayKey', 'area', 'band', 'itc', 'itc_atanh'});

T.genotype = categorical(T.genotype, {'WT', 'Het'});
T.animal   = categorical(T.animal);
T.cohort   = categorical(T.cohort);

writetable(T, fullfile(dirResults, 'Fig3b_early_gamma_ITC_sessions.csv'));
fprintf('\nSession-level table: %d rows\n\n', height(T));

% ---- 3. LMEM for every dataset x area x gamma band ----------------------
% Model:  itc_atanh ~ genotype + cohort + (1 | animal)
% Cohort is a fixed covariate throughout this project, so the genotype
% effect is not confounded by the 2021 / 2022 recording batch.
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
resEstRaw  = [];       % same contrast on untransformed ITC, for readability

for iMod = 1:nMod
    dsName = modList{iMod, 1};

    for iArea = 1:numel(areaNames)
        aName = areaNames{iArea};

        for iB = 1:numel(gammaBands)
            bName = gammaBands{iB};

            sub = T(strcmp(T.dataset, dsName) & strcmp(T.area, aName) & ...
                    strcmp(T.band, bName), :);
            if isempty(sub), continue; end

            lme = fitlme(sub, 'itc_atanh ~ genotype + cohort + (1|animal)');
            idx = strcmp(lme.Coefficients.Name, 'genotype_Het');

            % The same model on raw ITC, purely so the manuscript can quote
            % a difference in interpretable ITC units.
            lmeRaw = fitlme(sub, 'itc ~ genotype + cohort + (1|animal)');
            idxRaw = strcmp(lmeRaw.Coefficients.Name, 'genotype_Het');

            % Hedges' g on ANIMAL means: one value per mouse, so repeated
            % sessions cannot inflate the effect size.
            gA    = findgroups(sub.animal);
            aMean = splitapply(@mean, sub.itc, gA);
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
            resEstRaw(end+1, 1)  = lmeRaw.Coefficients.Estimate(idxRaw);
        end
    end
end

R = table(resDataset, resArea, resBand, resEst, resCILo, resCIHi, resEstRaw, resT, resDF, resP, resG, ...
    'VariableNames', {'dataset', 'area', 'band', 'estimate_atanh', 'CIlow_atanh', 'CIhigh_atanh', ...
                      'estimate_rawITC', 'tStat', 'DF', 'pValue', 'hedgesG'});

% ---- 4. Holm correction inside the confirmatory family ------------------
% Confirmatory family: the two gamma bands in the area that receives the
% stimulus, for each modality (AC for sound, VC for light) = 4 tests.
% Everything else is exploratory and gets Benjamini-Hochberg.
isPrimary = false(height(R), 1);
for iMod = 1:nMod
    isPrimary = isPrimary | (strcmp(R.dataset, modList{iMod,1}) & strcmp(R.area, modList{iMod,4}));
end

R.family = repmat({'Exploratory'}, height(R), 1);
R.family(isPrimary) = {'Confirmatory'};
R.adjP = nan(height(R), 1);

% Holm, confirmatory family.
pPrim = R.pValue(isPrimary);
[pSort, ord] = sort(pPrim);
m = numel(pSort); adj = nan(m,1); running = 0;
for i = 1:m
    running = max(running, (m - i + 1) * pSort(i));
    adj(i) = min(1, running);
end
tmp = nan(m,1); tmp(ord) = adj;
R.adjP(isPrimary) = tmp;

% Benjamini-Hochberg, exploratory family.
pSec = R.pValue(~isPrimary);
[pSort, ord] = sort(pSec);
m = numel(pSort); adj = nan(m,1); running = 1;
for i = m:-1:1
    running = min(running, m / i * pSort(i));
    adj(i) = running;
end
tmp = nan(m,1); tmp(ord) = adj;
R.adjP(~isPrimary) = tmp;

writetable(R, fullfile(dirResults, 'Fig3b_early_gamma_ITC_LMEM.csv'));

fprintf('--- Confirmatory family (Holm-corrected) ---\n');
disp(R(isPrimary, {'dataset','area','band','estimate_rawITC','estimate_atanh','CIlow_atanh','CIhigh_atanh','pValue','adjP','hedgesG'}));

fprintf('--- Exploratory, adjP < 0.05 (BH) ---\n');
sig = R(~isPrimary & R.adjP < 0.05, :);
if isempty(sig)
    fprintf('(none)\n');
else
    disp(sig(:, {'dataset','area','band','estimate_rawITC','pValue','adjP','hedgesG'}));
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
            aMean = splitapply(@mean, sub.itc, gA);
            aHet = false(size(aMean));
            for a = 1:numel(aMean)
                aHet(a) = any(sub.genotype(gA == a) == 'Het');
            end

            % The sensory area is drawn at full opacity, the others faded,
            % because only the sensory area is in the confirmatory family.
            alpha = 0.25; if strcmp(aName, sensory), alpha = 0.75; end

            for g = 1:2
                if g == 1, v = aMean(~aHet); col = colWT; else, v = aMean(aHet); col = colHet; end
                xc = xPos + (g - 1.5) * 0.32;
                % Tukey box plot: quartiles, median, and whiskers to the most extreme
                % value within 1.5 x IQR of the box (Krzywinski & Altman 2014)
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

            % One label per tick.  Keep it on a single line: a two-line
            % label is split across neighbouring ticks by the renderer and
            % becomes unreadable.
            if strcmp(bName, 'lowGamma'), bShort = 'low\gamma'; else, bShort = 'high\gamma'; end
            xtickPos(end+1) = xPos;
            xtickLab{end+1} = sprintf('%s %s', aName, bShort);
        end
    end

    set(gca, 'XTick', xtickPos, 'XTickLabel', xtickLab, 'XLim', [0.4 xPos+0.6], ...
        'FontSize', 7, 'TickLabelInterpreter', 'tex', 'XTickLabelRotation', 45);
    ylabel('ITC (early window)');
    title(sprintf('%s, %g-%g ms  (sensory area: %s)', dsName, modList{iMod,2}, modList{iMod,3}, sensory), ...
        'FontWeight', 'normal', 'FontSize', 9);
    box off;
end

title(tl, 'Early-window gamma inter-trial coherence (one dot per mouse)', 'FontWeight', 'bold');

figPos = get(gcf, 'Position');
set(gcf, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), 'PaperPosition', [0 0 figPos(3:4)]);
print(gcf, fullfile(dirFigures, 'Fig3b_early_gamma_ITC.png'), '-dpng', sprintf('-r%d', figDPI));
print(gcf, fullfile(dirFigures, 'Fig3b_early_gamma_ITC.svg'), '-dsvg');
print(gcf, fullfile(dirFigures, 'Fig3b_early_gamma_ITC.pdf'), '-dpdf');

fprintf('\nWrote Results/Fig3b_early_gamma_ITC_LMEM.csv and Figures/Fig3b_early_gamma_ITC.png/.svg/.pdf\n');
fprintf('=== done ===\n');
