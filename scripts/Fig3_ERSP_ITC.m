% Fig3_ERSP_ITC.m
% -------------------------------------------------------------------------
% FIGURE 3: time-frequency analysis of the evoked responses.
%
% Input : Results/derived/ERP_features_<WT|Het>_<AEP|VEP>.mat (from S1),
%         fields ersp (sessions x 8 ch x freqs x times, dB relative to the
%         -1000..-200 ms baseline) and itc (inter-trial phase coherence,
%         0..1), both computed with EEGLAB newtimef (Morlet wavelets).
%
% FINAL PANEL LAYOUT (2026-12-19): this script computes the statistics for
% manuscript Fig. 4a-c (ERSP, evoked power) and Fig. 5a-e (ITC, phase
% locking); Fig3_ERSP_ITC_plot.m draws them.  The a-e letters below are the
% internal working labels of the original single-figure draft; they map to
% the final figures as follows:
%   Fig. 4 (ERSP):  a = Het - WT map (a1 sound/AC, a2 light/VC),
%                   b = per-area band box plots (b1-b8),
%                   c = band x area LMEM t map (c1 sound, c2 light)
%   Fig. 5 (ITC):   a, b, c = same three panel types for ITC,
%                   d, e = early-window gamma ITC (d sound, e light)
% (Layout simplified after the 2026-09-28 meeting: only the Het - WT
% difference is drawn, power and phase locking in separate figures, auditory
% left and visual right.)  Draft labels:
%   a  Het - WT ERSP maps, AC for sound and VC for light (animal-level grand
%      averages), with 2-D cluster-mass permutation clusters outlined (solid
%      p < 0.05, dashed 0.05 <= p < 0.10, so that every visible blob shows
%      how far it is from significance).
%   b  (draft; final Fig. 4c) LMEM t statistic of the genotype effect on evoked power for every
%      band x area (delta at the bottom); stars: q_FDR < 0.05.
%      Evoked window: 0-300 ms (AEP), 0-500 ms (VEP).
%   c, d  (draft; final Fig. 5a-c) the same for ITC.
%   e  (draft; final Fig. 5d, e) early-window gamma ITC, one dot per mouse (0-80 ms AEP, 0-140 ms VEP).
%
% Outlines in a and c: the maps used to carry pixel-wise t-tests with FDR over
%   all 3850 pixels.  That correction is so strict that extended blobs with
%   pixel p ~ 0.002 (e.g. auditory ITC near 24 Hz) were not outlined, and the
%   outlines did not match the colours (meeting item M4).  They are now 2-D
%   cluster-mass permutation clusters on animal means (Welch t, forming
%   threshold p < 0.05, 2000 label shuffles), the same logic as the
%   connectivity test.  They remain exploratory; panels b and d carry the
%   statistics.
%
% Statistics for panels b and d:   measure ~ genotype + cohort + (1 | animal)
%   with measure = mean ERSP (dB) or mean ITC inside band x window, the two
%   channels of an area averaged.  FDR is applied over the 24 band x area
%   cells of each map.
%
% Panel e: the early windows end where the early ERP windows end (0-80 ms,
%   0-140 ms).  They replaced 0-100 / 0-200 ms on 2026-11-02 (meeting item M6),
%   after the genotype results had been seen; see Fig3b_early_gamma_ITC.m.
%
% Wavelet setting (2026-12-05): set tfSource before running.
%   'C15' (primary)  own Morlet, 3 cycles at 2 Hz -> 15 at 100 Hz, from
%                    S1b_TF_rerun.m (Results/derived/TF_rerun_v2_*.mat)
%   'C30'            3 -> 30 cycles (= EEGLAB [3 0.8]), same file
%   'S1'             original EEGLAB newtimef [3 0.5] (3 -> 75 cycles),
%                    Results/derived/ERP_features_*.mat
%   Rule fixed before the rerun: gamma-range temporal FWHM <= 80 ms (the
%   shortest analysis window), which C15 meets.  C30 and S1 are sensitivity
%   settings; S1d_TF_robustness_table.m puts all three side by side.
%%
% Every statistics table also carries the t value, its degrees of freedom
% (residual df of the mixed model, the df behind the reported p) and the
% number of animals and sessions per genotype, as the journal (Neurobiology
% of Disease) asks.  The cluster table carries the cluster mass, its
% permutation p and the number of permutations.
%
% STATISTICS AND PLOTTING ARE SEPARATE SCRIPTS (2026-12-19).  This script
% computes every number (the cluster permutations take a few minutes);
% Fig3_ERSP_ITC_plot.m draws manuscript Fig. 4 (ERSP) and Fig. 5 (ITC) from
% the saved results.  Set tfSource the same way before running either one.
%
% Outputs:
%   tables      Results/Fig3_*<sfx>.csv; Results/derived/tf_features<sfx>.mat
%   for plots   Results/derived/plotdata_Fig4_5<sfx>.mat
%   <sfx> is empty for the primary setting C15 and '_C30' / '_S1' otherwise.
% -------------------------------------------------------------------------
if exist('tfSource', 'var'), tfSourceKeep = tfSource; end
clearvars -except tfSourceKeep; clc; close all;
if exist('tfSourceKeep', 'var'), tfSource = tfSourceKeep; clear tfSourceKeep; else, tfSource = 'C15'; end
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
assert(ismember(tfSource, {'C15','C30','S1'}), 'tfSource must be C15, C30 or S1');
if strcmp(tfSource, 'C15'), sfx = ''; else, sfx = ['_' tfSource]; end
fprintf('Fig. 4/5 time-frequency statistics, wavelet setting %s\n', tfSource);

datasets    = {'AEP', 'VEP'};
primaryArea = {'AC', 'VC'};                  % area shown in the maps
evokedWin   = {[0 300], [0 500]};            % ms, window for the band summary
mapTimeWin  = [-200 700];                    % ms, x-range of the maps
nBands      = size(bandEdges, 1);
featStore   = struct();

% Cluster test for the outlines of panels a and c (see the header).
nPermMap   = 2000;
clusterP   = 0.05;              % forming threshold, two-sided pixel p
mapStore   = cell(2, 2);        % dataset x measure(ERSP, ITC)
rng(3);

% Early windows for panel e.  Short windows isolate the part of the response
% in which a transient stimulus drives the cortex hardest, where the evoked
% window of panel d would dilute a phase-locking difference.  They end where
% the early ERP windows end (auditory 20-80 ms, visual 40-140 ms).
earlyWin  = {[0 80], [0 140]};      % ms, for AEP and VEP respectively
earlyITC  = struct();               % filled inside the dataset loop below
earlyERSP = struct();               % filled inside the dataset loop below
tSummary = nan(nBands, 4, 2, 2);   % band x area x measure(ERSP,ITC) x dataset(AEP,VEP)
qSummary = nan(nBands, 4, 2, 2);

% Blue-to-yellow colormap for every heatmap (parula, as in Jhong et al. 2026
% Fig. 1f).  The colour limits are symmetric about zero, so zero difference
% (or t = 0) always sits at the middle of the scale (green).
cmDiff = parula(256);

for d = 1:2
    dataset = datasets{d};
    [W.ersp, W.itc, tfT, tfF, W.sessionInfo] = loadTF(tfSource, 'WT',  dataset, dirDerived);
    [H.ersp, H.itc, ~,   ~,   H.sessionInfo] = loadTF(tfSource, 'Het', dataset, dirDerived);
    ersp = cat(1, W.ersp, H.ersp);           % sessions x 8 x nF x nT
    itc  = cat(1, W.itc,  H.itc);
    info = [W.sessionInfo; H.sessionInfo];
    clear W H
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

    % ---- 1. Het - WT maps for the primary area (both hemispheres averaged) ----
    chs = areaChannels.(primaryArea{d});
    tSel = tfT >= mapTimeWin(1) & tfT <= mapTimeWin(2);
    isH = animalGeno == "Het"; mNames = {'ERSP', 'ITC'};
    for m = 1:2
        if m == 1, M = squeeze(mean(ersp(:, chs, :, tSel), 2));
        else,      M = squeeze(mean(itc(:, chs, :, tSel), 2));  end
        animMap = nan(nAnimals, numel(tfF), sum(tSel));
        for k = 1:nAnimals, animMap(k, :, :) = mean(M(animalIdx == k, :, :), 1); end
        diffMap = squeeze(mean(animMap(isH, :, :), 1) - mean(animMap(~isH, :, :), 1));

        % 2-D cluster-mass permutation test.  Welch t at every pixel; pixels
        % with two-sided p < clusterP and the same sign form clusters (4-
        % connected); a cluster's mass is the sum of its t values.  Shuffling
        % genotype between animals gives the null distribution of the largest
        % absolute cluster mass.
        [~, pObs, ~, st] = ttest2(animMap(isH, :, :), animMap(~isH, :, :), 'Vartype', 'unequal');
        tObs = squeeze(st.tstat); pObs = squeeze(pObs);
        clusters = {}; masses = [];
        for sgn = [1 -1]
            cc = bwconncomp(pObs < clusterP & sign(tObs) == sgn, 4);
            for c = 1:cc.NumObjects
                clusters{end+1} = cc.PixelIdxList{c}; masses(end+1) = sum(tObs(cc.PixelIdxList{c})); %#ok<AGROW>
            end
        end
        nullMax = zeros(nPermMap, 1);
        for iPerm = 1:nPermMap
            sh = isH(randperm(nAnimals));
            [~, pP, ~, stP] = ttest2(animMap(sh, :, :), animMap(~sh, :, :), 'Vartype', 'unequal');
            tP = squeeze(stP.tstat); pP = squeeze(pP);
            best = 0;
            for sgn = [1 -1]
                cc = bwconncomp(pP < clusterP & sign(tP) == sgn, 4);
                for c = 1:cc.NumObjects, best = max(best, abs(sum(tP(cc.PixelIdxList{c})))); end
            end
            nullMax(iPerm) = best;
        end
        sigMask = false(size(tObs)); trendMask = sigMask; clusterRows = table();
        tWin = tfT(tSel);
        trendLab = zeros(0, 3);     % t, f, p of each 0.05 <= p < 0.10 cluster, written next to its outline
        for c = 1:numel(clusters)
            pClu = mean(nullMax >= abs(masses(c)));
            if pClu < 0.05, sigMask(clusters{c}) = true; elseif pClu < 0.10, trendMask(clusters{c}) = true; end
            [fi, ti] = ind2sub(size(tObs), clusters{c});
            if pClu >= 0.05 && pClu < 0.10
                trendLab(end+1, :) = [mean(tWin(ti)), max(tfF(fi)), pClu]; %#ok<AGROW>
            end
            clusterRows = [clusterRows; table(string(dataset), string(mNames{m}), masses(c), pClu, min(tfF(fi)), max(tfF(fi)), ...
                min(tWin(ti)), max(tWin(ti)), numel(fi), nPermMap, nAnimalsWT, nAnimalsHet, 'VariableNames', ...
                {'dataset','measure','mass','p_cluster','f_min','f_max','t_min','t_max','nPixels', ...
                 'nPermutations','nAnimals_WT','nAnimals_Het'})]; %#ok<AGROW> % last three added 2026-12-19
        end
        mapStore{d, m} = struct('diff', diffMap, 'mask', sigMask, 'trend', trendMask, 't', tWin, 'f', tfF, 'clusters', clusterRows, 'trendLab', trendLab);
        fprintf('%s %s map: %d clusters, %d with p < 0.05\n', dataset, mNames{m}, ...
            numel(clusters), sum(clusterRows.p_cluster < 0.05));
    end

    % ---- 2. Band x area summary with LMEM --------------------------------
    tEv = tfT >= evokedWin{d}(1) & tfT <= evokedWin{d}(2);
    erspBand = nan(nSess, 4, nBands); itcBand = nan(nSess, 4, nBands);
    for a = 1:4
        chs = areaChannels.(areaNames{a});
        for b = 1:nBands
            fSel = tfF >= bandEdges(b,1) & tfF <= bandEdges(b,2);   % inclusive edges
            erspBand(:, a, b) = mean(ersp(:, chs, fSel, tEv), [2 3 4]);
            itcBand(:, a, b)  = mean(itc(:, chs, fSel, tEv),  [2 3 4]);
        end
    end
    res = table('Size', [2*4*nBands 9], 'VariableTypes', {'string','string','string','double','double','double','double','double','double'}, ...
        'VariableNames', {'measure','area','band','estimate_Het_minus_WT','CI_low','CI_high','tStat','p','q_FDR'});
    res.df = nan(height(res), 1);                % added 2026-12-19 (journal requirement)
    tMaps = nan(nBands, 4, 2); qMaps = nan(nBands, 4, 2);
    r = 0;
    for m = 1:2
        if m == 1, vals = erspBand; mName = "ERSP"; else, vals = itcBand; mName = "ITC"; end
        for a = 1:4
            for b = 1:nBands
                tbl = table(vals(:, a, b), genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
                lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
                row = strcmp(lme.Coefficients.Name, 'genotype_Het');
                r = r + 1;
                res.measure(r) = mName; res.area(r) = areaNames{a}; res.band(r) = bandNames{b};
                res.estimate_Het_minus_WT(r) = lme.Coefficients.Estimate(row);
                res.CI_low(r) = lme.Coefficients.Lower(row); res.CI_high(r) = lme.Coefficients.Upper(row);
                res.tStat(r) = lme.Coefficients.tStat(row); res.p(r) = lme.Coefficients.pValue(row);
                res.df(r) = lme.Coefficients.DF(row);
                tMaps(b, a, m) = res.tStat(r);
            end
        end
        sel = find(res.measure == mName);
        p = res.p(sel); [pSorted, order] = sort(p); n = numel(p);
        q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; res.q_FDR(sel) = q;
        qMaps(:, :, m) = reshape(q, nBands, 4);
    end
    res.nAnimals_WT  = repmat(nAnimalsWT,  height(res), 1); res.nAnimals_Het  = repmat(nAnimalsHet,  height(res), 1);
    res.nSessions_WT = repmat(nSessionsWT, height(res), 1); res.nSessions_Het = repmat(nSessionsHet, height(res), 1);
    writetable(res, fullfile(dirResults, sprintf('Fig3_%s_ERSP_ITC_band_area_LMEM%s.csv', dataset, sfx)));
    fprintf('\n%s band x area LMEM:\n', dataset); disp(res(res.q_FDR < 0.05, :));
    featStore.(dataset) = struct('info', info, 'erspBand', erspBand, 'itcBand', itcBand, 'evokedWin', evokedWin{d}, 'res', res);

    % ---- 2b. Early-window gamma ERSP & ITC -------------------------------
    % Same measure as above but restricted to the first part of the response,
    % and only for the two gamma bands.  The four contrasts in the area that
    % receives the stimulus form a small confirmatory family (Holm); the
    % other areas are exploratory (Benjamini-Hochberg).
    tEarly = tfT >= earlyWin{d}(1) & tfT <= earlyWin{d}(2);
    gammaIdx = find(contains(bandNames, 'amma'));            % lowGamma, highGamma
    itcEarly  = nan(nSess, 4, numel(gammaIdx));
    erspEarly = nan(nSess, 4, numel(gammaIdx));
    for a = 1:4
        chsA = areaChannels.(areaNames{a});
        for bb = 1:numel(gammaIdx)
            b = gammaIdx(bb);
            fSel = tfF >= bandEdges(b,1) & tfF <= bandEdges(b,2);
            itcEarly(:, a, bb)  = mean(itc(:, chsA, fSel, tEarly), [2 3 4]);
            erspEarly(:, a, bb) = mean(ersp(:, chsA, fSel, tEarly), [2 3 4]);
        end
    end

    eEst = nan(4, numel(gammaIdx)); eP = nan(4, numel(gammaIdx)); eG = nan(4, numel(gammaIdx));
    eT = eEst; eDF = eEst; eLo = eEst; eHi = eEst;
    pEst = nan(4, numel(gammaIdx)); pP = nan(4, numel(gammaIdx)); pG = nan(4, numel(gammaIdx));
    pT = pEst; pDF = pEst; pLo = pEst; pHi = pEst;
    for a = 1:4
        for bb = 1:numel(gammaIdx)
            % atanh stabilises the variance of a bounded 0-1 coherence value.
            tbl = table(atanh(itcEarly(:, a, bb)), genotype, cohort, animal, ...
                'VariableNames', {'y','genotype','cohort','animal'});
            lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
            row = strcmp(lme.Coefficients.Name, 'genotype_Het');
            eEst(a, bb) = lme.Coefficients.Estimate(row);
            eP(a, bb)   = lme.Coefficients.pValue(row);
            eT(a, bb)   = lme.Coefficients.tStat(row);  eDF(a, bb) = lme.Coefficients.DF(row);
            eLo(a, bb)  = lme.Coefficients.Lower(row);  eHi(a, bb) = lme.Coefficients.Upper(row);

            % Hedges g on animal means, so one mouse counts once.
            am = accumarray(animalIdx, itcEarly(:, a, bb), [nAnimals 1], @mean);
            xW = am(animalGeno == "WT"); xH = am(animalGeno == "Het");
            sp = sqrt(((numel(xW)-1)*var(xW) + (numel(xH)-1)*var(xH)) / (numel(xW)+numel(xH)-2));
            eG(a, bb) = (mean(xH) - mean(xW)) / sp * (1 - 3/(4*(numel(xW)+numel(xH))-9));

            % Early-window gamma ERSP (dB, untransformed).
            tblP = table(erspEarly(:, a, bb), genotype, cohort, animal, ...
                'VariableNames', {'y','genotype','cohort','animal'});
            lmeP = fitlme(tblP, 'y ~ genotype + cohort + (1|animal)');
            rowP = strcmp(lmeP.Coefficients.Name, 'genotype_Het');
            pEst(a, bb) = lmeP.Coefficients.Estimate(rowP);
            pP(a, bb)   = lmeP.Coefficients.pValue(rowP);
            pT(a, bb)   = lmeP.Coefficients.tStat(rowP);  pDF(a, bb) = lmeP.Coefficients.DF(rowP);
            pLo(a, bb)  = lmeP.Coefficients.Lower(rowP);  pHi(a, bb) = lmeP.Coefficients.Upper(rowP);

            amP = accumarray(animalIdx, erspEarly(:, a, bb), [nAnimals 1], @mean);
            xWP = amP(animalGeno == "WT"); xHP = amP(animalGeno == "Het");
            spP = sqrt(((numel(xWP)-1)*var(xWP) + (numel(xHP)-1)*var(xHP)) / (numel(xWP)+numel(xHP)-2));
            pG(a, bb) = (mean(xHP) - mean(xWP)) / spP * (1 - 3/(4*(numel(xWP)+numel(xHP))-9));
        end
    end

    % The multiple-comparison correction is applied AFTER both modalities
    % have been fitted (see step 4b below), because the confirmatory family
    % spans both: two gamma bands x two sensory areas = four contrasts.
    earlyITC.(dataset) = struct('itc', itcEarly, 'est', eEst, 'p', eP, 'adjP', nan(size(eP)), 'g', eG, ...
        'win', earlyWin{d}, 'bands', {bandNames(gammaIdx)}, 'primary', primaryArea{d}, ...
        'animalIdx', animalIdx, 'animalGeno', animalGeno, 'nAnimals', nAnimals, ...
        't', eT, 'df', eDF, 'lo', eLo, 'hi', eHi, 'nAnimalsWT', nAnimalsWT, 'nAnimalsHet', nAnimalsHet, ...
        'nSessionsWT', nSessionsWT, 'nSessionsHet', nSessionsHet);
    earlyERSP.(dataset) = struct('ersp', erspEarly, 'est', pEst, 'p', pP, 'adjP', nan(size(pP)), 'g', pG, ...
        'win', earlyWin{d}, 'bands', {bandNames(gammaIdx)}, 'primary', primaryArea{d}, ...
        'animalIdx', animalIdx, 'animalGeno', animalGeno, 'nAnimals', nAnimals, ...
        't', pT, 'df', pDF, 'lo', pLo, 'hi', pHi, 'nAnimalsWT', nAnimalsWT, 'nAnimalsHet', nAnimalsHet, ...
        'nSessionsWT', nSessionsWT, 'nSessionsHet', nSessionsHet);

    % keep the summary statistics; they are all drawn together in panel e
    tSummary(:, :, :, d) = tMaps;
    qSummary(:, :, :, d) = qMaps;
end

% ---- 4b. Correction for the early-window gamma ITC family ---------------
% The confirmatory family spans BOTH modalities: the two gamma bands in the
% area that receives each stimulus (AC for sound, VC for light) = 4 tests,
% Holm-corrected together.  Everything else is exploratory (BH over the 12
% remaining area x band x modality cells).  Correcting across modalities is
% the conservative choice and is what the manuscript reports.
pPrimAll = []; primKey = [];
pSecAll  = []; secKey  = [];
for d = 1:2
    E = earlyITC.(datasets{d});
    for a = 1:4
        for bb = 1:numel(E.bands)
            if strcmp(areaNames{a}, E.primary)
                pPrimAll(end+1) = E.p(a, bb); primKey(end+1, :) = [d a bb]; %#ok<SAGROW>
            else
                pSecAll(end+1)  = E.p(a, bb); secKey(end+1, :)  = [d a bb]; %#ok<SAGROW>
            end
        end
    end
end
[ps, o] = sort(pPrimAll); mP = numel(ps); adj = nan(mP,1); run0 = 0;
for i = 1:mP, run0 = max(run0, (mP-i+1)*ps(i)); adj(i) = min(1, run0); end
tmp = nan(mP,1); tmp(o) = adj;
for i = 1:mP
    k = primKey(i, :); earlyITC.(datasets{k(1)}).adjP(k(2), k(3)) = tmp(i);
end
[ps, o] = sort(pSecAll); mS = numel(ps); adj = nan(mS,1); run0 = 1;
for i = mS:-1:1, run0 = min(run0, mS/i*ps(i)); adj(i) = run0; end
tmp = nan(mS,1); tmp(o) = adj;
for i = 1:mS
    k = secKey(i, :); earlyITC.(datasets{k(1)}).adjP(k(2), k(3)) = tmp(i);
end

% Same correction for early-window gamma ERSP (4 confirmatory Holm, 12 exploratory BH).
pPrimAllE = []; primKeyE = [];
pSecAllE  = []; secKeyE  = [];
for d = 1:2
    E = earlyERSP.(datasets{d});
    for a = 1:4
        for bb = 1:numel(E.bands)
            if strcmp(areaNames{a}, E.primary)
                pPrimAllE(end+1) = E.p(a, bb); primKeyE(end+1, :) = [d a bb]; %#ok<SAGROW>
            else
                pSecAllE(end+1)  = E.p(a, bb); secKeyE(end+1, :)  = [d a bb]; %#ok<SAGROW>
            end
        end
    end
end
[ps, o] = sort(pPrimAllE); mP = numel(ps); adj = nan(mP,1); run0 = 0;
for i = 1:mP, run0 = max(run0, (mP-i+1)*ps(i)); adj(i) = min(1, run0); end
tmp = nan(mP,1); tmp(o) = adj;
for i = 1:mP
    k = primKeyE(i, :); earlyERSP.(datasets{k(1)}).adjP(k(2), k(3)) = tmp(i);
end
[ps, o] = sort(pSecAllE); mS = numel(ps); adj = nan(mS,1); run0 = 1;
for i = mS:-1:1, run0 = min(run0, mS/i*ps(i)); adj(i) = run0; end
tmp = nan(mS,1); tmp(o) = adj;
for i = 1:mS
    k = secKeyE(i, :); earlyERSP.(datasets{k(1)}).adjP(k(2), k(3)) = tmp(i);
end

% ---- 5. Result tables ------------------------------------------------------
% Cluster table for the outlines of the maps (panels a)
mapClusters = table();
for d = 1:2, for m = 1:2, mapClusters = [mapClusters; mapStore{d, m}.clusters]; end, end %#ok<AGROW>
writetable(mapClusters, fullfile(dirResults, sprintf('Fig3_map_clusters%s.csv', sfx)));
disp(mapClusters(mapClusters.p_cluster < 0.05, :));


% Panels d, e of Fig. 5 (early gamma ITC) next to the other result tables.
fRows = table();
for d = 1:2
    E = earlyITC.(datasets{d});
    for a = 1:4
        for bb = 1:numel(E.bands)
            fRows = [fRows; table(string(datasets{d}), string(areaNames{a}), string(E.bands{bb}), ...
                E.est(a,bb), E.p(a,bb), E.adjP(a,bb), E.g(a,bb), ...
                E.lo(a,bb), E.hi(a,bb), E.t(a,bb), E.df(a,bb), ...
                E.nAnimalsWT, E.nAnimalsHet, E.nSessionsWT, E.nSessionsHet, ...
                'VariableNames', {'dataset','area','band','estimate_atanh','p','adjP','hedgesG', ...
                    'CIlow_atanh','CIhigh_atanh','tStat','df', ...
                    'nAnimals_WT','nAnimals_Het','nSessions_WT','nSessions_Het'})]; %#ok<AGROW>
        end
    end
end
writetable(fRows, fullfile(dirResults, sprintf('Fig3f_early_gamma_ITC%s.csv', sfx)));
fprintf('\nPanel f (early gamma ITC), adjP < 0.05:\n'); disp(fRows(fRows.adjP < 0.05, :));
save(fullfile(dirDerived, sprintf('tf_features%s.mat', sfx)), '-struct', 'featStore');

% ---- 6. Save what the figure script needs --------------------------------
% rngState: the random-number state at the point where the figure used to be
% drawn, so the horizontal jitter of the dots is exactly as before the split.
rngState = rng;
save(fullfile(dirDerived, sprintf('plotdata_Fig4_5%s.mat', sfx)), 'mapStore', 'tSummary', 'qSummary', ...
    'earlyITC', 'earlyERSP', 'featStore', 'datasets', 'primaryArea', 'earlyWin', 'nBands', 'rngState');
fprintf('\nStatistics written to Results/; now run Fig3_ERSP_ITC_plot.m (same tfSource) to draw Fig. 4 and 5.\n');

% =========================================================================
function [ersp, itc, tfT, tfF, info] = loadTF(tfSource, genotype, dataset, dirDerived)
% Load ERSP (dB) and ITC as sessions x 8 x freqs x times, times in ms.
if strcmp(tfSource, 'S1')
    S = load(fullfile(dirDerived, sprintf('ERP_features_%s_%s.mat', genotype, dataset)), ...
        'ersp', 'itc', 'tfTimes', 'tfFreqs', 'sessionInfo');
    ersp = S.ersp; itc = S.itc; tfT = S.tfTimes; tfF = S.tfFreqs; info = S.sessionInfo;
else
    S = load(fullfile(dirDerived, sprintf('TF_rerun_v2_%s_%s.mat', genotype, dataset)), ...
        'ersp', 'itc', 'tOut', 'freqs', 'sessionInfo', 'vNames');
    v = find(strcmp(S.vNames, tfSource));
    assert(numel(v) == 1, 'variant %s not found in TF_rerun_v2_%s_%s.mat', tfSource, genotype, dataset);
    ersp = S.ersp(:, :, :, :, v, 1);     % baseline -1000..-200 ms
    itc  = S.itc(:, :, :, :, v);
    tfT  = S.tOut * 1000;                % s -> ms
    tfF  = S.freqs;
    info = S.sessionInfo;
end
assert(~any(isnan(itc(:))) && ~any(isnan(ersp(:))), 'NaN in %s %s %s', tfSource, genotype, dataset);
end
