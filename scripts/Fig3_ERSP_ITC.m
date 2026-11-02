% Fig3_ERSP_ITC.m
% -------------------------------------------------------------------------
% FIGURE 3: time-frequency analysis of the evoked responses.
%
% Input : Results/derived/ERP_features_<WT|Het>_<AEP|VEP>.mat (from S1),
%         fields ersp (sessions x 8 ch x freqs x times, dB relative to the
%         -1000..-200 ms baseline) and itc (inter-trial phase coherence,
%         0..1), both computed with EEGLAB newtimef (Morlet wavelets).
%
% Panels (manuscript v8.2 Fig. 4; simplified after the 2026-09-28 meeting:
% only the Het - WT difference is drawn, power and phase locking in separate
% blocks, auditory left and visual right)
%   a  Het - WT ERSP maps, AC for sound and VC for light (animal-level grand
%      averages), with 2-D cluster-mass permutation clusters outlined (solid
%      p < 0.05, dashed 0.05 <= p < 0.10, so that every visible blob shows
%      how far it is from significance).
%   b  LMEM t statistic of the genotype effect on evoked power for every
%      band x area (delta at the bottom); stars: q_FDR < 0.05.
%      Evoked window: 0-300 ms (AEP), 0-500 ms (VEP).
%   c, d  the same for ITC.
%   e  early-window gamma ITC, one dot per mouse (0-80 ms AEP, 0-140 ms VEP).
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
% Outputs: Figures/Fig3_ERSP_ITC.png/.svg, Results/Fig3_*.csv,
%          Results/derived/tf_features.mat
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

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
tSummary = nan(nBands, 4, 2, 2);   % band x area x measure(ERSP,ITC) x dataset(AEP,VEP)
qSummary = nan(nBands, 4, 2, 2);

% red-white-blue colormap for difference / t maps
cmDiff = [linspace(0,1,64)' linspace(0,1,64)' ones(64,1); ones(64,1) linspace(1,0,64)' linspace(1,0,64)'];

for d = 1:2
    dataset = datasets{d};
    W = load(fullfile(dirDerived, sprintf('ERP_features_WT_%s.mat',  dataset)), 'ersp', 'itc', 'tfTimes', 'tfFreqs', 'sessionInfo');
    H = load(fullfile(dirDerived, sprintf('ERP_features_Het_%s.mat', dataset)), 'ersp', 'itc', 'sessionInfo');
    ersp = cat(1, W.ersp, H.ersp);           % sessions x 8 x nF x nT
    itc  = cat(1, W.itc,  H.itc);
    info = [W.sessionInfo; H.sessionInfo];
    tfT  = W.tfTimes; tfF = W.tfFreqs;
    nSess = height(info);
    genotype = categorical(info.genotype, {'WT','Het'});
    cohort   = categorical(info.cohort);
    animal   = categorical(info.animal);
    [animalList, ~, animalIdx] = unique(info.animal, 'stable');
    nAnimals = numel(animalList);
    animalGeno = strings(nAnimals, 1);
    for a = 1:nAnimals, animalGeno(a) = info.genotype{find(animalIdx == a, 1)}; end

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
        for c = 1:numel(clusters)
            pClu = mean(nullMax >= abs(masses(c)));
            if pClu < 0.05, sigMask(clusters{c}) = true; elseif pClu < 0.10, trendMask(clusters{c}) = true; end
            [fi, ti] = ind2sub(size(tObs), clusters{c});
            clusterRows = [clusterRows; table(string(dataset), string(mNames{m}), masses(c), pClu, min(tfF(fi)), max(tfF(fi)), ...
                min(tWin(ti)), max(tWin(ti)), numel(fi), 'VariableNames', ...
                {'dataset','measure','mass','p_cluster','f_min','f_max','t_min','t_max','nPixels'})]; %#ok<AGROW>
        end
        mapStore{d, m} = struct('diff', diffMap, 'mask', sigMask, 'trend', trendMask, 't', tWin, 'f', tfF, 'clusters', clusterRows);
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
                tMaps(b, a, m) = res.tStat(r);
            end
        end
        sel = find(res.measure == mName);
        p = res.p(sel); [pSorted, order] = sort(p); n = numel(p);
        q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; res.q_FDR(sel) = q;
        qMaps(:, :, m) = reshape(q, nBands, 4);
    end
    writetable(res, fullfile(dirResults, sprintf('Fig3_%s_ERSP_ITC_band_area_LMEM.csv', dataset)));
    fprintf('\n%s band x area LMEM:\n', dataset); disp(res(res.q_FDR < 0.05, :));
    featStore.(dataset) = struct('info', info, 'erspBand', erspBand, 'itcBand', itcBand, 'evokedWin', evokedWin{d}, 'res', res);

    % ---- 2b. Early-window gamma ITC (panel f) ----------------------------
    % Same measure as above but restricted to the first part of the response,
    % and only for the two gamma bands.  The four contrasts in the area that
    % receives the stimulus form a small confirmatory family (Holm); the
    % other areas are exploratory (Benjamini-Hochberg).
    tEarly = tfT >= earlyWin{d}(1) & tfT <= earlyWin{d}(2);
    gammaIdx = find(contains(bandNames, 'amma'));            % lowGamma, highGamma
    itcEarly = nan(nSess, 4, numel(gammaIdx));
    for a = 1:4
        chsA = areaChannels.(areaNames{a});
        for bb = 1:numel(gammaIdx)
            b = gammaIdx(bb);
            fSel = tfF >= bandEdges(b,1) & tfF <= bandEdges(b,2);
            itcEarly(:, a, bb) = mean(itc(:, chsA, fSel, tEarly), [2 3 4]);
        end
    end

    eEst = nan(4, numel(gammaIdx)); eP = nan(4, numel(gammaIdx)); eG = nan(4, numel(gammaIdx));
    for a = 1:4
        for bb = 1:numel(gammaIdx)
            % atanh stabilises the variance of a bounded 0-1 coherence value.
            tbl = table(atanh(itcEarly(:, a, bb)), genotype, cohort, animal, ...
                'VariableNames', {'y','genotype','cohort','animal'});
            lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
            row = strcmp(lme.Coefficients.Name, 'genotype_Het');
            eEst(a, bb) = lme.Coefficients.Estimate(row);
            eP(a, bb)   = lme.Coefficients.pValue(row);

            % Hedges g on animal means, so one mouse counts once.
            am = accumarray(animalIdx, itcEarly(:, a, bb), [nAnimals 1], @mean);
            xW = am(animalGeno == "WT"); xH = am(animalGeno == "Het");
            sp = sqrt(((numel(xW)-1)*var(xW) + (numel(xH)-1)*var(xH)) / (numel(xW)+numel(xH)-2));
            eG(a, bb) = (mean(xH) - mean(xW)) / sp * (1 - 3/(4*(numel(xW)+numel(xH))-9));
        end
    end

    % The multiple-comparison correction is applied AFTER both modalities
    % have been fitted (see step 4b below), because the confirmatory family
    % spans both: two gamma bands x two sensory areas = four contrasts.
    earlyITC.(dataset) = struct('itc', itcEarly, 'est', eEst, 'p', eP, 'adjP', nan(size(eP)), 'g', eG, ...
        'win', earlyWin{d}, 'bands', {bandNames(gammaIdx)}, 'primary', primaryArea{d}, ...
        'animalIdx', animalIdx, 'animalGeno', animalGeno, 'nAnimals', nAnimals);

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

% ---- 5. Draw the figure ---------------------------------------------------
% Two blocks, power above and phase locking below, each holding the Het - WT
% map of the receiving area and the band x area summary under it; auditory
% left, visual right.  Panel e (early-window gamma ITC) spans the bottom.
% 21 rows: block 1 = rows 1-7 (map 1-4, summary 5-7), spacer 8, block 2 =
% rows 9-15, spacer 16, panel e = rows 17-21.
fig = figure('Units', 'centimeters', 'Position', [2 2 17 22], 'Color', 'w');
tl  = tiledlayout(fig, 21, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
blockRow  = [1 9];
colTitle  = {'Auditory stimulation, auditory cortex', 'Visual stimulation, visual cortex'};
mapTitle  = {'Het - WT evoked power', 'Het - WT phase locking'};
mapCLim   = {[-2 2], [-0.15 0.15]};
mapLabel  = {'\Delta ERSP (dB)', '\Delta ITC'};
letters   = {'a', 'b'; 'c', 'd'};          % block x (map, summary)

for m = 1:2
    r0 = blockRow(m);
    for d = 1:2
        S = mapStore{d, m};
        % Het - WT map with the significant clusters outlined
        ax = nexttile(tl, (r0 - 1) * 2 + d, [4 1]);
        imagesc(ax, S.t, S.f, S.diff); axis(ax, 'xy');
        colormap(ax, cmDiff); clim(ax, mapCLim{m}); hold(ax, 'on');
        if any(S.mask(:))
            contour(ax, S.t, S.f, double(S.mask), [0.5 0.5], 'k-', 'LineWidth', 0.9);
        end
        if any(S.trend(:))
            contour(ax, S.t, S.f, double(S.trend), [0.5 0.5], 'k--', 'LineWidth', 0.7);
        end
        xline(ax, 0, 'k:'); if d == 2, xline(ax, 500, 'k:'); end
        set(ax, 'FontSize', 7, 'TickDir', 'out', 'YTick', 0:20:100);
        xlabel(ax, 'Time (ms)', 'FontSize', 7);
        if d == 1, ylabel(ax, 'Frequency (Hz)', 'FontSize', 7); end
        if d == 2, cb = colorbar(ax); cb.FontSize = 6; cb.Label.String = mapLabel{m}; end
        % The top row carries the column header (modality and area) above the
        % map title.
        if m == 1
            title(ax, {['\bf' colTitle{d}], ['\rm' mapTitle{m}]}, 'FontSize', 7.5);
        else
            title(ax, mapTitle{m}, 'FontSize', 7.5, 'FontWeight', 'normal');
        end
        if d == 1
            text(ax, -0.22, 1.09, letters{m, 1}, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);
        end

        % band x area LMEM t map, delta at the bottom
        ax = nexttile(tl, (r0 + 4 - 1) * 2 + d, [3 1]);
        imagesc(ax, tSummary(:, :, m, d)); axis(ax, 'xy');
        colormap(ax, cmDiff); clim(ax, [-5 5]); hold(ax, 'on');
        for b = 1:nBands, for a = 1:4
            if qSummary(b, a, m, d) < 0.05
                text(ax, a, b - 0.12, '*', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                    'FontSize', 10, 'FontWeight', 'bold');
            end
        end, end
        set(ax, 'XTick', 1:4, 'XTickLabel', areaNames, 'YTick', 1:nBands, 'YTickLabel', bandLabels, ...
            'TickLength', [0 0], 'FontSize', 6.5);
        if d == 2, set(ax, 'YTickLabel', []); cb = colorbar(ax); cb.FontSize = 6; cb.Label.String = 't (Het vs WT)'; end
        if d == 1
            text(ax, -0.22, 1.10, letters{m, 2}, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);
        end
    end
end

% Panel e: early-window gamma ITC, one dot per mouse.  The area that receives
% the stimulus is drawn solid because only it is in the confirmatory family.
axF = nexttile(tl, (17 - 1) * 2 + 1, [5 2]);
hold(axF, 'on');
xPos = 0; xtickPos = []; xtickLab = {};
for d = 1:2
    E = earlyITC.(datasets{d});
    for a = 1:4
        for bb = 1:numel(E.bands)
            xPos = xPos + 1;
            am = accumarray(E.animalIdx, E.itc(:, a, bb), [E.nAnimals 1], @mean);
            isH = E.animalGeno == "Het";
            alph = 0.25; if strcmp(areaNames{a}, E.primary), alph = 0.8; end
            scatter(axF, xPos - 0.17 + 0.05*randn(sum(~isH),1), am(~isH), 9, colWT,  'filled', 'MarkerFaceAlpha', alph);
            scatter(axF, xPos + 0.17 + 0.05*randn(sum( isH),1), am( isH), 9, colHet, 'filled', 'MarkerFaceAlpha', alph);
            plot(axF, xPos - 0.17 + [-0.1 0.1], mean(am(~isH))*[1 1], '-', 'Color', colWT,  'LineWidth', 1.6);
            plot(axF, xPos + 0.17 + [-0.1 0.1], mean(am( isH))*[1 1], '-', 'Color', colHet, 'LineWidth', 1.6);
            if E.adjP(a, bb) < 0.05
                if E.adjP(a, bb) < 0.001, st = '***'; elseif E.adjP(a, bb) < 0.01, st = '**'; else, st = '*'; end
                text(axF, xPos, max(am) + 0.06*range(am), st, 'HorizontalAlignment', 'center', 'FontSize', 9);
            end
            if strcmp(E.bands{bb}, 'lowGamma'), bs = 'low-\gamma'; else, bs = 'high-\gamma'; end
            xtickPos(end+1) = xPos;                                  %#ok<SAGROW>
            xtickLab{end+1}  = sprintf('%s %s', areaNames{a}, bs);   %#ok<SAGROW>
        end
    end
    if d == 1, xline(axF, xPos + 0.5, 'k', 'LineWidth', 1.2); end
end
set(axF, 'XTick', xtickPos, 'XTickLabel', xtickLab, 'XLim', [0.4 xPos+0.6], ...
    'FontSize', 6.5, 'TickLabelInterpreter', 'tex', 'XTickLabelRotation', 45);
ylabel(axF, 'ITC (early window)', 'FontSize', 7);
for k = 1:2
    text(axF, (k - 0.5)/2, 0.99, sprintf('%s  %g-%g ms', datasets{k}, earlyWin{k}(1), earlyWin{k}(2)), ...
        'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontSize', 7.5, 'FontWeight', 'bold');
end
text(axF, -0.08, 1.10, 'e', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);
text(axF, 0.5, 1.10, 'Early-window gamma phase locking (one dot per mouse)', ...
    'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold');
box(axF, 'off');

% Cluster table for the outlines of panels a and c
mapClusters = table();
for d = 1:2, for m = 1:2, mapClusters = [mapClusters; mapStore{d, m}.clusters]; end, end %#ok<AGROW>
writetable(mapClusters, fullfile(dirResults, 'Fig3_map_clusters.csv'));
disp(mapClusters(mapClusters.p_cluster < 0.05, :));


% Write the panel e statistics next to the other result tables.
fRows = table();
for d = 1:2
    E = earlyITC.(datasets{d});
    for a = 1:4
        for bb = 1:numel(E.bands)
            fRows = [fRows; table(string(datasets{d}), string(areaNames{a}), string(E.bands{bb}), ...
                E.est(a,bb), E.p(a,bb), E.adjP(a,bb), E.g(a,bb), ...
                'VariableNames', {'dataset','area','band','estimate_atanh','p','adjP','hedgesG'})]; %#ok<AGROW>
        end
    end
end
writetable(fRows, fullfile(dirResults, 'Fig3f_early_gamma_ITC.csv'));
fprintf('\nPanel f (early gamma ITC), adjP < 0.05:\n'); disp(fRows(fRows.adjP < 0.05, :));

save(fullfile(dirDerived, 'tf_features.mat'), '-struct', 'featStore');
% Match the paper to the figure before printing.  Without this, -dpdf falls
% back to A4 and the figure sits on a 595 x 842 pt sheet with a wide band of
% white below it; \includegraphics then scales that white space along with the
% artwork, so the figure printed far smaller than its caption width.
figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), ...
         'PaperPosition', [0 0 figPos(3:4)]);
print(fig, fullfile(dirFigures, 'Fig3_ERSP_ITC.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'Fig3_ERSP_ITC.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'Fig3_ERSP_ITC.pdf'), '-dpdf');   % vector PDF for the LaTeX manuscript
fprintf('Figure 3 saved to %s\n', dirFigures);
