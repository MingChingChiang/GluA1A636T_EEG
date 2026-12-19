% Fig2_AEP_VEP.m
% -------------------------------------------------------------------------
% FIGURE 2: auditory (AEP) and visual (VEP) evoked potentials.
%
% Input : Results/derived/ERP_features_<WT|Het>_<AEP|VEP>.mat  (from S1)
%         Each file holds, per session, the baseline-corrected trial-average
%         waveform (8 channels x 8001 samples) and the peak amplitude and
%         latency of every ERP component inside fixed windows.
%
% PRIMARY MEASURE: the mean signed potential inside a fixed time window.
% A peak measure fails when the waveform changes shape, because the extremum
% can relocate to a different deflection or be censored at the edge of its
% search window (FigS4_peak_censoring.m shows this happening here).  The
% window mean integrates the waveform instead, so it has no such failure
% mode, and it is what the shaded bands in panels a and c mark.
%
% Panels
%   a  AEP grand averages per cortical area (both hemispheres averaged),
%      animal-level mean +/- SEM, WT vs Het.  Measurement windows shaded.
%   a1-a4  one panel per area; the sub-labels are cited in the text.
%   b  AEP genotype effect on the window means, 95 % CI.  The peak latencies
%      that used to sit to the right of b and d moved to Additional file 1:
%      Fig. S1 (FigS4_peak_censoring.m) after the 2026-09-28 meeting; their
%      statistics are still computed and written here.
%   c, d  the same for the VEP.
%   e  window means per mouse, both modalities, with corrected significance.
%      After the 2026-11-22 revision every dot has the same opacity and the
%      auditory and visual windows are two separate panels (e AEP, f VEP).
%
% Statistics: the two channels of an area are averaged and one linear
% mixed-effects model is fitted per measure x area
%       measure ~ genotype + cohort + (1 | animal)
% Sessions are the observations.  The window-mean family is corrected in two
% tiers: Holm across the two prioritised early means (AC for sound, VC for
% light) and Benjamini-Hochberg across the rest.  The peak measures keep
% their own per-panel FDR.%
% Every statistics table also carries the t value, its degrees of freedom
% (residual df of the mixed model, the df behind the reported p) and the
% number of animals and sessions per genotype, as the journal (Neurobiology
% of Disease) asks; Results/Fig2_ERP_sample_size.csv gives the number of
% sessions each animal contributed.
%
% STATISTICS AND PLOTTING ARE SEPARATE SCRIPTS (2026-12-19).  This script
% computes every number; Fig2_AEP_VEP_plot.m draws manuscript Fig. 3 from the
% saved results in seconds.
%
% Outputs: Results/Fig2_ERP_windowmean_LMEM.csv (primary measure)
%          Results/Fig2_<AEP|VEP>_components_area_LMEM.csv (area level)
%          Results/Fig2_<AEP|VEP>_components_channel_LMEM.csv (channel level)
%          Results/Fig2_<AEP|VEP>_timeresolved_LMEM.csv (bars under the waveforms)
%          Results/Fig2_ERP_sample_size.csv
%          Results/derived/erp_component_features.mat (used by later figures)
%          Results/derived/plotdata_Fig3.mat (what Fig2_AEP_VEP_plot.m draws)
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

datasets  = {'AEP', 'VEP'};
plotWin   = {[-50 400], [-50 650]};          % ms, x-axis range of the waveform panels
featStore = struct();                        % session-level features saved at the end

% ---- Measurement windows for the PRIMARY measure -------------------------
% The mean signed potential inside a fixed window is the primary evoked
% measure of this manuscript, because it has no peak-jumping failure mode
% (see Fig2b_ERP_window_means.m and FigS4_peak_censoring.m).  These are the
% windows shaded in panels a and c and tested in panels b, d and e.
winDef = struct( ...
    'AEP', {{'EarlyMean',  20,  80; 'LateMean',  100, 250}}, ...
    'VEP', {{'EarlyMean',  40, 140; 'LateMean',  150, 300; 'OffsetMean', 540, 640}});
winStore = struct();                         % per-dataset window-mean values and stats

plotStore = struct();                        % what the plot script needs, per dataset
sampleSize = table();                        % animals and sessions per genotype and dataset

for d = 1:2
    dataset = datasets{d};

    % ---- 1. Load WT and Het derived files and stack them -----------------
    W = load(fullfile(dirDerived, sprintf('ERP_features_WT_%s.mat',  dataset)));
    H = load(fullfile(dirDerived, sprintf('ERP_features_Het_%s.mat', dataset)));
    erp      = cat(1, W.erp, H.erp);                     % sessions x 8 x 8001
    compAmp  = cat(1, W.compAmp, H.compAmp);             % sessions x 8 x nComp
    compLat  = cat(1, W.compLat, H.compLat);
    info     = [W.sessionInfo; H.sessionInfo];           % session table rows
    compNames   = W.compNames;
    compWindows = W.compWindows;
    nComp = numel(compNames);
    nSess = height(info);
    genotype = categorical(info.genotype, {'WT','Het'});
    cohort   = categorical(info.cohort);
    animal   = categorical(info.animal);
    [animalList, ~, animalIdx] = unique(info.animal, 'stable');
    nAnimals = numel(animalList);
    animalGeno = strings(nAnimals, 1);
    for a = 1:nAnimals, animalGeno(a) = info.genotype{find(animalIdx == a, 1)}; end
    % sample size (journal requirement, 2026-12-19), added to every table
    nAnimalsWT  = sum(animalGeno == "WT");     nAnimalsHet  = sum(animalGeno == "Het");
    nSessionsWT = sum(genotype == 'WT');       nSessionsHet = sum(genotype == 'Het');
    sessPerAnimal = accumarray(animalIdx, 1);
    sampleSize = [sampleSize; table(repmat(string(dataset), 2, 1), ["WT"; "Het"], [nAnimalsWT; nAnimalsHet], ...
        [nSessionsWT; nSessionsHet], ...
        [min(sessPerAnimal(animalGeno == "WT")); min(sessPerAnimal(animalGeno == "Het"))], ...
        [max(sessPerAnimal(animalGeno == "WT")); max(sessPerAnimal(animalGeno == "Het"))], ...
        'VariableNames', {'dataset','genotype','nAnimals','nSessions','minSessionsPerAnimal','maxSessionsPerAnimal'})]; %#ok<AGROW>

    % ---- 2. Area-level values (average of the two channels of an area) ---
    ampArea = nan(nSess, 4, nComp); latArea = nan(nSess, 4, nComp); erpArea = nan(nSess, 4, nSamples);
    for a = 1:4
        chs = areaChannels.(areaNames{a});
        ampArea(:, a, :) = mean(compAmp(:, chs, :), 2);
        latArea(:, a, :) = mean(compLat(:, chs, :), 2);
        erpArea(:, a, :) = mean(erp(:, chs, :), 2);
    end

    % ---- 2b. PRIMARY measure: mean signed potential in fixed windows -----
    % Computed here so that the figure and its statistics come from one
    % script.  Fig2b_ERP_window_means.m runs the same analysis standalone and
    % produces identical numbers.
    wd = winDef.(dataset);
    nWin = size(wd, 1);
    winMean = nan(nSess, 4, nWin);
    for a = 1:4
        for w = 1:nWin
            inWin = tERPms >= wd{w, 2} & tERPms <= wd{w, 3};
            winMean(:, a, w) = mean(erpArea(:, a, inWin), 3);
        end
    end

    % One LMEM per window x area, same model as everywhere else in the project.
    wEst = nan(4, nWin); wLo = nan(4, nWin); wHi = nan(4, nWin);
    wP   = nan(4, nWin); wG  = nan(4, nWin);
    wT   = nan(4, nWin); wDF = nan(4, nWin);
    for a = 1:4
        for w = 1:nWin
            tbl = table(winMean(:, a, w), genotype, cohort, animal, ...
                'VariableNames', {'y','genotype','cohort','animal'});
            lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
            row = strcmp(lme.Coefficients.Name, 'genotype_Het');
            wEst(a, w) = lme.Coefficients.Estimate(row);
            wLo(a, w)  = lme.Coefficients.Lower(row);
            wHi(a, w)  = lme.Coefficients.Upper(row);
            wP(a, w)   = lme.Coefficients.pValue(row);
            wT(a, w)   = lme.Coefficients.tStat(row);
            wDF(a, w)  = lme.Coefficients.DF(row);

            % Hedges g on animal means, so a mouse counts once.
            am = accumarray(animalIdx, winMean(:, a, w), [nAnimals 1], @mean);
            xW = am(animalGeno == "WT"); xH = am(animalGeno == "Het");
            sp = sqrt(((numel(xW)-1)*var(xW) + (numel(xH)-1)*var(xH)) / (numel(xW)+numel(xH)-2));
            wG(a, w) = (mean(xH) - mean(xW)) / sp * (1 - 3/(4*(numel(xW)+numel(xH))-9));
        end
    end
    winStore.(dataset) = struct('winMean', winMean, 'est', wEst, 'lo', wLo, 'hi', wHi, ...
        'p', wP, 'g', wG, 'adjP', nan(4, nWin), 'names', {wd(:,1)'}, ...
        'lims', cell2mat(wd(:,2:3)), 'animalIdx', animalIdx, ...
        'animalGeno', animalGeno, 'nAnimals', nAnimals, 't', wT, 'df', wDF, ...
        'nAnimalsWT', nAnimalsWT, 'nAnimalsHet', nAnimalsHet, ...
        'nSessionsWT', nSessionsWT, 'nSessionsHet', nSessionsHet);

    % ---- 3. LMEM per component x area (amplitude and latency) ------------
    nRows = nComp * 4;
    resArea = table('Size', [2*nRows 10], ...
        'VariableTypes', {'string','string','string','double','double','double','double','double','double','double'}, ...
        'VariableNames', {'measure','component','area','estimate_Het_minus_WT','CI_low','CI_high','tStat','p','q_FDR','hedges_g'});
    resArea.df = nan(2*nRows, 1);                % added 2026-12-19 (journal requirement)
    r = 0;
    for m = 1:2
        if m == 1, vals = ampArea; mName = "amplitude"; else, vals = latArea; mName = "latency"; end
        for c = 1:nComp
            for a = 1:4
                y = vals(:, a, c);
                tbl = table(y, genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
                lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
                row = strcmp(lme.Coefficients.Name, 'genotype_Het');
                r = r + 1;
                resArea.measure(r) = mName; resArea.component(r) = compNames{c}; resArea.area(r) = areaNames{a};
                resArea.estimate_Het_minus_WT(r) = lme.Coefficients.Estimate(row);
                resArea.CI_low(r) = lme.Coefficients.Lower(row); resArea.CI_high(r) = lme.Coefficients.Upper(row);
                resArea.tStat(r) = lme.Coefficients.tStat(row); resArea.p(r) = lme.Coefficients.pValue(row);
                resArea.df(r) = lme.Coefficients.DF(row);
                % Hedges g on animal means
                am = accumarray(animalIdx, y, [nAnimals 1], @mean);
                x1 = am(animalGeno == "WT"); x2 = am(animalGeno == "Het");
                sp = sqrt(((numel(x1)-1)*var(x1) + (numel(x2)-1)*var(x2)) / (numel(x1)+numel(x2)-2));
                J  = 1 - 3 / (4*(numel(x1)+numel(x2)) - 9);
                resArea.hedges_g(r) = J * (mean(x2) - mean(x1)) / sp;
            end
        end
        % FDR within this measure family
        sel = find(resArea.measure == mName);
        p = resArea.p(sel); [pSorted, order] = sort(p); n = numel(p);
        q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q;
        resArea.q_FDR(sel) = q;
    end
    resArea.nAnimals_WT  = repmat(nAnimalsWT,  height(resArea), 1); resArea.nAnimals_Het  = repmat(nAnimalsHet,  height(resArea), 1);
    resArea.nSessions_WT = repmat(nSessionsWT, height(resArea), 1); resArea.nSessions_Het = repmat(nSessionsHet, height(resArea), 1);
    writetable(resArea, fullfile(dirResults, sprintf('Fig2_%s_components_area_LMEM.csv', dataset)));
    fprintf('\n%s components (area level):\n', dataset); disp(resArea);

    % ---- 4. LMEM per component x channel (table only) --------------------
    resCh = table('Size', [2*nComp*8 8], ...
        'VariableTypes', {'string','string','string','double','double','double','double','double'}, ...
        'VariableNames', {'measure','component','channel','estimate_Het_minus_WT','CI_low','CI_high','tStat','p'});
    resCh.df = nan(height(resCh), 1);            % added 2026-12-19 (journal requirement)
    r = 0;
    for m = 1:2
        if m == 1, vals = compAmp; mName = "amplitude"; else, vals = compLat; mName = "latency"; end
        for c = 1:nComp
            for ch = 1:8
                tbl = table(vals(:, ch, c), genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
                lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
                row = strcmp(lme.Coefficients.Name, 'genotype_Het');
                r = r + 1;
                resCh.measure(r) = mName; resCh.component(r) = compNames{c}; resCh.channel(r) = chanNames{ch};
                resCh.estimate_Het_minus_WT(r) = lme.Coefficients.Estimate(row);
                resCh.CI_low(r) = lme.Coefficients.Lower(row); resCh.CI_high(r) = lme.Coefficients.Upper(row);
                resCh.tStat(r) = lme.Coefficients.tStat(row); resCh.p(r) = lme.Coefficients.pValue(row);
                resCh.df(r) = lme.Coefficients.DF(row);
            end
        end
    end
    resCh.nAnimals_WT  = repmat(nAnimalsWT,  height(resCh), 1); resCh.nAnimals_Het  = repmat(nAnimalsHet,  height(resCh), 1);
    resCh.nSessions_WT = repmat(nSessionsWT, height(resCh), 1); resCh.nSessions_Het = repmat(nSessionsHet, height(resCh), 1);
    writetable(resCh, fullfile(dirResults, sprintf('Fig2_%s_components_channel_LMEM.csv', dataset)));

    % keep session-level features for the machine-learning / summary figures
    featStore.(dataset) = struct('info', info, 'ampArea', ampArea, 'latArea', latArea, ...
        'compAmp', compAmp, 'compLat', compLat, 'compNames', {compNames}, 'compWindows', compWindows, ...
        'resArea', resArea);

    % ---- 4b. Time-resolved genotype effect on the waveform ---------------
    % Besides the peak measures, the whole waveform is compared point by
    % point (every 5 ms inside the plotting window) with the same LMEM, and
    % the p values are FDR-corrected over all time points x areas of the
    % dataset.  Significant periods are drawn as a black bar under the
    % waveforms.  This catches genotype differences in the shape of the
    % response that a peak measure can miss (for example a faster decay).
    tStep = 5;                                                    % ms
    tTest = plotWin{d}(1):tStep:plotWin{d}(2);
    tTestIdx = round((tTest / 1000) * fs) + 4001;                 % sample index of each test time
    pTime = nan(4, numel(tTest)); tTime = nan(4, numel(tTest)); dfTime = nan(4, numel(tTest));
    for a = 1:4
        for i = 1:numel(tTest)
            tbl = table(erpArea(:, a, tTestIdx(i)), genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
            lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
            row = strcmp(lme.Coefficients.Name, 'genotype_Het');
            pTime(a, i) = lme.Coefficients.pValue(row); tTime(a, i) = lme.Coefficients.tStat(row);
            dfTime(a, i) = lme.Coefficients.DF(row);
        end
    end
    p = pTime(:); [pSorted, order] = sort(p); n = numel(p);
    q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; qTime = reshape(q, size(pTime));
    resTime = table(repelem(string(areaNames'), numel(tTest), 1), repmat(tTest', 4, 1), reshape(tTime', [], 1), reshape(pTime', [], 1), reshape(qTime', [], 1), ...
        'VariableNames', {'area','time_ms','tStat','p','q_FDR'});
    resTime.df = reshape(dfTime', [], 1);        % added 2026-12-19 (journal requirement)
    resTime.nAnimals_WT  = repmat(nAnimalsWT,  height(resTime), 1); resTime.nAnimals_Het  = repmat(nAnimalsHet,  height(resTime), 1);
    resTime.nSessions_WT = repmat(nSessionsWT, height(resTime), 1); resTime.nSessions_Het = repmat(nSessionsHet, height(resTime), 1);
    writetable(resTime, fullfile(dirResults, sprintf('Fig2_%s_timeresolved_LMEM.csv', dataset)));


    % what the plot script needs for this dataset
    plotStore.(dataset) = struct('erpArea', erpArea, 'animalIdx', animalIdx, 'animalGeno', animalGeno, ...
        'nAnimals', nAnimals, 'qTime', qTime, 'tTest', tTest);
end
writetable(sampleSize, fullfile(dirResults, 'Fig2_ERP_sample_size.csv'));
disp(sampleSize)


% ---- 7. Correction for the window-mean family (spans both modalities) ----
% Confirmatory (Holm): the early mean in the cortical area that receives the
% stimulus - AC for sound, VC for light.  Everything else is exploratory (BH).
sensoryArea = struct('AEP', 'AC', 'VEP', 'VC');
pPrim = []; kPrim = []; pSec = []; kSec = [];
for d = 1:2
    ds = datasets{d}; WS = winStore.(ds);
    for a = 1:4
        for w = 1:numel(WS.names)
            isPrim = strcmp(areaNames{a}, sensoryArea.(ds)) && strcmp(WS.names{w}, 'EarlyMean');
            if isPrim, pPrim(end+1) = WS.p(a,w); kPrim(end+1,:) = [d a w]; %#ok<SAGROW>
            else,      pSec(end+1)  = WS.p(a,w); kSec(end+1,:)  = [d a w]; %#ok<SAGROW>
            end
        end
    end
end
[ps, o] = sort(pPrim); m = numel(ps); adj = nan(m,1); run0 = 0;
for i = 1:m, run0 = max(run0, (m-i+1)*ps(i)); adj(i) = min(1, run0); end
tmp = nan(m,1); tmp(o) = adj;
for i = 1:m, k = kPrim(i,:); winStore.(datasets{k(1)}).adjP(k(2),k(3)) = tmp(i); end
[ps, o] = sort(pSec); m = numel(ps); adj = nan(m,1); run0 = 1;
for i = m:-1:1, run0 = min(run0, m/i*ps(i)); adj(i) = run0; end
tmp = nan(m,1); tmp(o) = adj;
for i = 1:m, k = kSec(i,:); winStore.(datasets{k(1)}).adjP(k(2),k(3)) = tmp(i); end

% ---- 8. Write the window-mean statistics table --------------------------
wRows = table();
for d = 1:2
    ds = datasets{d}; WS = winStore.(ds);
    for w = 1:numel(WS.names)
        for a = 1:4
            isPrim = strcmp(areaNames{a}, sensoryArea.(ds)) && strcmp(WS.names{w}, 'EarlyMean');
            wRows = [wRows; table(string(ds), string(WS.names{w}), string(areaNames{a}), ...
                WS.lims(w,1), WS.lims(w,2), WS.est(a,w), WS.lo(a,w), WS.hi(a,w), ...
                WS.p(a,w), WS.adjP(a,w), WS.g(a,w), "Secondary", ...
                WS.t(a,w), WS.df(a,w), WS.nAnimalsWT, WS.nAnimalsHet, WS.nSessionsWT, WS.nSessionsHet, ...
                'VariableNames', {'dataset','window','area','tStart_ms','tEnd_ms', ...
                    'estimate','CIlow','CIhigh','p','adjP','hedgesG','family', ...
                    'tStat','df','nAnimals_WT','nAnimals_Het','nSessions_WT','nSessions_Het'})]; %#ok<AGROW>
            if isPrim, wRows.family(end) = "Primary"; end
        end
    end
end
writetable(wRows, fullfile(dirResults, 'Fig2_ERP_windowmean_LMEM.csv'));
fprintf('\nWindow-mean contrasts (adjP < 0.05):\n');
disp(wRows(wRows.adjP < 0.05, {'dataset','window','area','estimate','CIlow','CIhigh','adjP','hedgesG','family'}));

save(fullfile(dirDerived, 'erp_component_features.mat'), '-struct', 'featStore');

% ---- 9. Save what the figure script needs -------------------------------
% (-v7.3 is not needed: the file is about 20 MB)
save(fullfile(dirDerived, 'plotdata_Fig3.mat'), 'plotStore', 'winStore', 'datasets', 'plotWin', 'sensoryArea');
fprintf('\nStatistics written to Results/; now run Fig2_AEP_VEP_plot.m to draw Fig. 3.\n');
