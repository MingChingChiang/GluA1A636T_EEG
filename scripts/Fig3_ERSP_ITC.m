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
% Wavelet setting (2026-12-05): set tfSource before running.
%   'C15' (primary)  own Morlet, 3 cycles at 2 Hz -> 15 at 100 Hz, from
%                    S1b_TF_rerun.m (Results/derived/TF_rerun_v2_*.mat)
%   'C30'            3 -> 30 cycles (= EEGLAB [3 0.8]), same file
%   'S1'             original EEGLAB newtimef [3 0.5] (3 -> 75 cycles),
%                    Results/derived/ERP_features_*.mat
%   Rule fixed before the rerun: gamma-range temporal FWHM <= 80 ms (the
%   shortest analysis window), which C15 meets.  C30 and S1 are sensitivity
%   settings; S1d_TF_robustness_table.m puts all three side by side.
%
% Outputs (manuscript Fig. 4 ERSP and Fig. 5 ITC):
%   composite   Figures/Fig3_ERSP_ITC<sfx>.png/.svg/.pdf
%   panels      Figures/Fig4[/<setting>]/Fig4*.svg/.png and
%               Figures/Fig5[/<setting>]/Fig5*.svg/.png, one file pair per
%               subplot, named by the final panel letters:
%               a1/a2 maps (sound/light), b1-b8 per-area box plots,
%               c1/c2 band x area t maps; Fig5d/Fig5e early gamma ITC
%   tables      Results/Fig3_*<sfx>.csv; Results/derived/tf_features<sfx>.mat
%   <sfx> is empty for the primary setting C15 and '_C30' / '_S1' otherwise.
% -------------------------------------------------------------------------
if exist('tfSource', 'var'), tfSourceKeep = tfSource; end
clearvars -except tfSourceKeep; clc; close all;
if exist('tfSourceKeep', 'var'), tfSource = tfSourceKeep; clear tfSourceKeep; else, tfSource = 'C15'; end
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
assert(ismember(tfSource, {'C15','C30','S1'}), 'tfSource must be C15, C30 or S1');
if strcmp(tfSource, 'C15'), sfx = ''; else, sfx = ['_' tfSource]; end
% Final figure numbers (2026-12-19): the evoked-power (ERSP) panels go to
% Figures/Fig4 and the phase-locking (ITC) panels to Figures/Fig5.  File
% names follow the final panel letters of each figure:
%   a1, a2   Het - WT time-frequency map (1 = sound/AC, 2 = light/VC)
%   b1-b8    per-area band box plots (b1-b4 sound, b5-b8 light; PFC SSC AC VC)
%   c1, c2   band x area t map (areas on y, bands on x)
%   Fig5d, Fig5e  early-window gamma ITC (sound, light)
panelDir4 = fullfile(dirFigures, 'Fig4');
panelDir5 = fullfile(dirFigures, 'Fig5');
if ~strcmp(tfSource, 'C15')
    panelDir4 = fullfile(panelDir4, ['sensitivity_' tfSource]);
    panelDir5 = fullfile(panelDir5, ['sensitivity_' tfSource]);
end
if ~exist(panelDir4, 'dir'), mkdir(panelDir4); end
if ~exist(panelDir5, 'dir'), mkdir(panelDir5); end
fprintf('Fig. 4 time-frequency, wavelet setting %s\n', tfSource);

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
                min(tWin(ti)), max(tWin(ti)), numel(fi), 'VariableNames', ...
                {'dataset','measure','mass','p_cluster','f_min','f_max','t_min','t_max','nPixels'})]; %#ok<AGROW>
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
    writetable(res, fullfile(dirResults, sprintf('Fig3_%s_ERSP_ITC_band_area_LMEM%s.csv', dataset, sfx)));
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
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 22], 'Color', 'w');
% MATLAB R2025a+ can draw figures in a dark theme (dark text, black axes);
% force the light theme so the printed figure looks the same in every release.
if ~isMATLABReleaseOlderThan('R2025a'), theme(fig, 'light'); end
tl  = tiledlayout(fig, 21, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
blockRow  = [1 9];
colTitle  = {'Auditory stimulation, auditory cortex', 'Visual stimulation, visual cortex'};
mapTitle  = {'Het - WT evoked power', 'Het - WT phase locking'};
mapCLim   = {[-2 2], [-0.15 0.15]};
mapLabel  = {'\Delta ERSP (dB)', '\Delta ITC'};
letters   = {'a', 'b'; 'c', 'd'};          % block x (map, summary)
panelList = cell(0, 6);                    % axes, file name, colour-bar label, size (cm), y tick labels, y label

for m = 1:2
    r0 = blockRow(m);
    for d = 1:2
        S = mapStore{d, m};
        % Het - WT map with the significant clusters outlined
        ax = nexttile(tl, (r0 - 1) * 2 + d, [4 1]);
        imagesc(ax, S.t, S.f, S.diff); axis(ax, 'xy');
        colormap(ax, cmDiff); clim(ax, mapCLim{m}); hold(ax, 'on');
        % 2026-12-19 meeting: one fixed outline style in every power and
        % phase-locking map (solid black, 0.8 pt).  Clusters with p < 0.05 and
        % clusters with 0.05 <= p < 0.10 share the style; the latter carry
        % their cluster p value as text, so no line style has to be decoded.
        if any(S.mask(:) | S.trend(:))
            contour(ax, S.t, S.f, double(S.mask | S.trend), [0.5 0.5], 'k-', 'LineWidth', 0.8);
        end
        for c = 1:size(S.trendLab, 1)
            text(ax, S.trendLab(c, 1), min(S.trendLab(c, 2), 94), sprintf('p = %.3f', S.trendLab(c, 3)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 6);
        end
        % Stimulus on and off: dotted lines at onset and offset, and a black
        % bar above the map for the time the stimulus is on (white-noise
        % burst 100 ms, LED 500 ms).
        if d == 1, stimDur = stimDurAEP; else, stimDur = stimDurVEP; end
        xline(ax, 0, 'k:'); xline(ax, stimDur, 'k:');
        ylim(ax, [min(S.f) 100]);
        plot(ax, [0 stimDur], [103 103], 'k-', 'LineWidth', 3, 'Clipping', 'off');
        panelList(end+1, :) = {ax, sprintf('Fig%da%d', 3 + m, d), mapLabel{m}, [8.5 6.5], {}, 'Frequency (Hz)'}; %#ok<SAGROW>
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
        % lift the title so the stimulus bar fits between it and the map
        ax.Title.VerticalAlignment = 'bottom'; ax.Title.Units = 'data'; ax.Title.Position(2) = 106;
        if d == 1
            text(ax, -0.22, 1.09, letters{m, 1}, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
        end

        % band x area LMEM t map, delta at the bottom
        ax = nexttile(tl, (r0 + 4 - 1) * 2 + d, [3 1]);
        % 2026-12-19 meeting: frequency bands on the x axis (delta left),
        % areas on the y axis (PFC top), as in Fig. 2c.
        imagesc(ax, tSummary(:, :, m, d)'); axis(ax, 'ij');
        panelList(end+1, :) = {ax, sprintf('Fig%dc%d', 3 + m, d), 't (Het vs WT)', [8.5 6.5], areaNames, ''}; %#ok<SAGROW>
        colormap(ax, cmDiff); clim(ax, [-5 5]); hold(ax, 'on');
        for b = 1:nBands, for a = 1:4
            if qSummary(b, a, m, d) < 0.05
                text(ax, b, a + 0.12, '*', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                    'FontSize', 12, 'FontWeight', 'bold');
            end
        end, end
        set(ax, 'YTick', 1:4, 'YTickLabel', areaNames, 'XTick', 1:nBands, 'XTickLabel', bandTicks, ...
            'XTickLabelRotation', 0, 'TickLength', [0 0], 'FontSize', 6.5);
        if d == 2, set(ax, 'YTickLabel', []); cb = colorbar(ax); cb.FontSize = 6; cb.Label.String = 't (Het vs WT)'; end
        if d == 1
            text(ax, -0.22, 1.10, letters{m, 2}, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
        end
    end
end

% Panels e (auditory) and f (visual): early-window gamma ITC, one dot per
% mouse.  The area that receives the stimulus is drawn solid because only it
% is in the confirmatory family.
eLetters = {'e', 'f'};
for d = 1:2
    axF = nexttile(tl, (17 - 1) * 2 + d, [5 1]);
    hold(axF, 'on');
    E = earlyITC.(datasets{d});
    xPos = 0; xtickPos = []; xtickLab = {};
    for a = 1:4
        for bb = 1:numel(E.bands)
            xPos = xPos + 1;
            am = accumarray(E.animalIdx, E.itc(:, a, bb), [E.nAnimals 1], @mean);
            isH = E.animalGeno == "Het";
            alph = 0.25; if strcmp(areaNames{a}, E.primary), alph = 0.8; end
            % 2026-12-17: Tukey box plot per genotype (as Fig. 2d, e and Fig. 3e, f):
            % box = 25-75%, line = median, whiskers to the most extreme mouse
            % within 1.5 x IQR of the box.  Areas outside the confirmatory
            % family are drawn faint.
            lineAlph = 0.35; if strcmp(areaNames{a}, E.primary), lineAlph = 1; end
            boxW = 0.26;
            for g = 1:2
                if g == 1, v = am(~isH); col = colWT; xc = xPos - 0.17;
                else,      v = am( isH); col = colHet; xc = xPos + 0.17; end
                qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                pc = [min(v(v >= qs(1) - 1.5 * iq)), qs, max(v(v <= qs(3) + 1.5 * iq))];
                plot(axF, xc * [1 1], pc([1 2]), '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                plot(axF, xc * [1 1], pc([4 5]), '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                plot(axF, xc + boxW/4*[-1 1], [pc(1) pc(1)], '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                plot(axF, xc + boxW/4*[-1 1], [pc(5) pc(5)], '-', 'Color', [col lineAlph], 'LineWidth', 0.8);
                patch(axF, xc + boxW/2*[-1 1 1 -1], [pc(2) pc(2) pc(4) pc(4)], col, ...
                    'FaceAlpha', 0.15 * lineAlph, 'EdgeColor', col, 'EdgeAlpha', lineAlph, 'LineWidth', 0.8);
                plot(axF, xc + boxW/2*[-1 1], [pc(3) pc(3)], '-', 'Color', [col lineAlph], 'LineWidth', 1.6);
                scatter(axF, xc + (rand(numel(v), 1) - 0.5) * boxW * 0.8, v, 9, col, 'filled', 'MarkerFaceAlpha', alph);
            end
            if E.adjP(a, bb) < 0.05
                if E.adjP(a, bb) < 0.001, st = '***'; elseif E.adjP(a, bb) < 0.01, st = '**'; else, st = '*'; end
                text(axF, xPos, max(am) + 0.06*range(am), st, 'HorizontalAlignment', 'center', 'FontSize', 9);
            end
            if strcmp(E.bands{bb}, 'lowGamma'), bs = 'low-\gamma'; else, bs = 'high-\gamma'; end
            xtickPos(end+1) = xPos;                                  %#ok<SAGROW>
            xtickLab{end+1}  = sprintf('%s %s', areaNames{a}, bs);   %#ok<SAGROW>
        end
    end
    set(axF, 'XTick', xtickPos, 'XTickLabel', xtickLab, 'XLim', [0.4 xPos+0.6], ...
        'FontSize', 6.5, 'TickLabelInterpreter', 'tex', 'XTickLabelRotation', 45);
    if d == 1, ylabel(axF, 'ITC (early window)', 'FontSize', 7); end
    title(axF, sprintf('%s  %g-%g ms', datasets{d}, earlyWin{d}(1), earlyWin{d}(2)), 'FontSize', 7.5);
    text(axF, -0.15, 1.10, eLetters{d}, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
    box(axF, 'off');
    panelList(end+1, :) = {axF, ['Fig5' char('c' + d)], '', [8.5 6.5], {}, 'ITC (early window)'}; %#ok<SAGROW>
end

% ---- 5b. Quantification of the band x area summaries (2026-12-19) -------
% The meeting asked for the numbers behind the heatmaps of panels b and d,
% in every area: one box plot per area, frequency bands on the x axis, WT
% and Het side by side, one dot per mouse (mean over that mouse's
% sessions).  The stars repeat the q_FDR of the heatmap cell (LMEM on
% sessions, see step 2), so the boxes and the heatmap tell the same story.
% Files: Fig4g1-g4 ERSP auditory, Fig4h1-h4 ERSP visual, Fig4i1-i4 ITC
% auditory, Fig4j1-j4 ITC visual (1-4 = PFC, SSC, AC, VC).  Areas share one
% y range within a file group so they can be compared by eye.
quantLetters = {'g', 'h'; 'i', 'j'};          % measure (ERSP, ITC) x dataset (AEP, VEP)
quantFigs = gobjects(0); quantNames = {};
for m = 1:2
    for d = 1:2
        F = featStore.(datasets{d});
        if m == 1, vals = F.erspBand; yLab = 'Evoked power (dB)'; else, vals = F.itcBand; yLab = 'ITC'; end
        [aList, ~, aIdx] = unique(F.info.animal, 'stable');
        aGeno = strings(numel(aList), 1);
        for k = 1:numel(aList), aGeno(k) = F.info.genotype{find(aIdx == k, 1)}; end
        isHa = aGeno == "Het";
        % animal means: animals x areas x bands
        am = nan(numel(aList), 4, nBands);
        for a = 1:4, for b = 1:nBands
            am(:, a, b) = accumarray(aIdx, vals(:, a, b), [numel(aList) 1], @mean);
        end, end
        yr = [min(am(:)) max(am(:))]; yr = yr + [-0.05 0.15] * range(yr);
        mName = ["ERSP", "ITC"];
        for a = 1:4
            fq = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 6.0 5.0]);
            if ~isMATLABReleaseOlderThan('R2025a'), theme(fq, 'light'); end
            axQ = axes(fq, 'Units', 'centimeters', 'Position', [1.3 1.3 4.5 3.1]); hold(axQ, 'on');
            boxW = 0.30;
            for b = 1:nBands
                for g = 1:2
                    if g == 1, v = am(~isHa, a, b); col = colWT; xc = b - 0.19;
                    else,      v = am( isHa, a, b); col = colHet; xc = b + 0.19; end
                    qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                    pc = [min(v(v >= qs(1) - 1.5 * iq)), qs, max(v(v <= qs(3) + 1.5 * iq))];
                    plot(axQ, xc * [1 1], pc([1 2]), '-', 'Color', col, 'LineWidth', 0.6);
                    plot(axQ, xc * [1 1], pc([4 5]), '-', 'Color', col, 'LineWidth', 0.6);
                    patch(axQ, xc + boxW/2*[-1 1 1 -1], [pc(2) pc(2) pc(4) pc(4)], col, ...
                        'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.6);
                    plot(axQ, xc + boxW/2*[-1 1], [pc(3) pc(3)], '-', 'Color', col, 'LineWidth', 1.2);
                    scatter(axQ, xc + (rand(numel(v), 1) - 0.5) * boxW * 0.7, v, 6, col, 'filled', 'MarkerFaceAlpha', 0.7);
                end
                row = F.res.measure == mName(m) & F.res.area == areaNames{a} & F.res.band == bandNames{b};
                qv = F.res.q_FDR(row);
                if qv < 0.05
                    if qv < 0.001, st = '***'; elseif qv < 0.01, st = '**'; else, st = '*'; end
                    text(axQ, b, max(am(:, a, b)) + 0.04 * range(yr), st, 'HorizontalAlignment', 'center', ...
                        'VerticalAlignment', 'bottom', 'FontSize', 10);
                end
            end
            if m == 1, yline(axQ, 0, ':', 'Color', [0.6 0.6 0.6]); end
            set(axQ, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'XLim', [0.4 nBands + 0.6], 'YLim', yr, ...
                'FontSize', 6.5, 'TickDir', 'out', 'XTickLabelRotation', 0);
            box(axQ, 'off');
            ylabel(axQ, yLab, 'FontSize', 7);
            % the area that receives the stimulus (AC for sound, VC for light)
            % is named in bold, the others in normal weight
            if strcmp(areaNames{a}, primaryArea{d}), tw = 'bold'; else, tw = 'normal'; end
            title(axQ, areaNames{a}, 'FontSize', 7.5, 'FontWeight', tw);
            quantFigs(end+1) = fq; %#ok<SAGROW>
            quantNames{end+1} = sprintf('Fig%db%d', 3 + m, a + 4*(d - 1)); %#ok<SAGROW>
        end
    end
end

% Cluster table for the outlines of panels a and c
mapClusters = table();
for d = 1:2, for m = 1:2, mapClusters = [mapClusters; mapStore{d, m}.clusters]; end, end %#ok<AGROW>
writetable(mapClusters, fullfile(dirResults, sprintf('Fig3_map_clusters%s.csv', sfx)));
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
writetable(fRows, fullfile(dirResults, sprintf('Fig3f_early_gamma_ITC%s.csv', sfx)));
fprintf('\nPanel f (early gamma ITC), adjP < 0.05:\n'); disp(fRows(fRows.adjP < 0.05, :));

save(fullfile(dirDerived, sprintf('tf_features%s.mat', sfx)), '-struct', 'featStore');
% Match the paper to the figure before printing.  Without this, -dpdf falls
% back to A4 and the figure sits on a 595 x 842 pt sheet with a wide band of
% white below it; \includegraphics then scales that white space along with the
% artwork, so the figure printed far smaller than its caption width.
% Never overwrite earlier figures (standing rule, 2026-12-05): move every
% existing file of this figure into <figure folder>/archive/<timestamp>/
% before writing the new ones.
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
% Fig. 4 folder (with the whole-figure preview files) and Fig. 5 folder
oldFiles = [dir(fullfile(panelDir4, 'Fig4*.*')); dir(fullfile(dirFigures, ['Fig3_ERSP_ITC' sfx '.*']))];
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir4, 'archive', stamp); mkdir(archiveDir);
    for k = 1:numel(oldFiles)
        movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir);
    end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end
oldFiles = dir(fullfile(panelDir5, 'Fig5*.*'));
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir5, 'archive', stamp); mkdir(archiveDir);
    for k = 1:numel(oldFiles)
        movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir);
    end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end
figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), ...
         'PaperPosition', [0 0 figPos(3:4)]);
print(fig, fullfile(dirFigures, ['Fig3_ERSP_ITC' sfx '.png']), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, ['Fig3_ERSP_ITC' sfx '.svg']), '-dsvg');
print(fig, fullfile(dirFigures, ['Fig3_ERSP_ITC' sfx '.pdf']), '-dpdf');   % vector PDF for the LaTeX manuscript
fprintf('Figure 3 (manuscript Fig. 4) saved to %s\n', dirFigures);

% Every subplot on its own, as SVG and PNG, for layout in Inkscape.
for k = 1:size(panelList, 1)
    % Fig4* files go to the Fig. 4 folder, Fig5* files to the Fig. 5 folder
    if panelList{k, 2}(4) == '4', panelDir = panelDir4; else, panelDir = panelDir5; end
    exportPanel(panelList{k, 1}, panelDir, panelList{k, 2}, panelList{k, 3}, panelList{k, 4}, ...
        panelList{k, 5}, panelList{k, 6}, figDPI);
end
fprintf('%d panels saved to %s and %s\n', size(panelList, 1), panelDir4, panelDir5);
for k = 1:numel(quantFigs)
    if quantNames{k}(4) == '4', panelDir = panelDir4; else, panelDir = panelDir5; end
    set(quantFigs(k), 'PaperUnits', 'centimeters', 'PaperSize', [6.0 5.0], 'PaperPosition', [0 0 6.0 5.0]);
    print(quantFigs(k), fullfile(panelDir, [quantNames{k} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(quantFigs(k), fullfile(panelDir, [quantNames{k} '.svg']), '-dsvg');
    close(quantFigs(k));
end
fprintf('%d quantification panels saved to %s and %s\n', numel(quantFigs), panelDir4, panelDir5);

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

function exportPanel(ax, outDir, name, cbLabel, sizeCm, yTickLab, yLab, dpi)
% Copy one axes into its own figure and save it as .svg and .png.
f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 sizeCm]);
if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % see the main figure
ax2 = copyobj(ax, f2);
delete(findobj(ax2, 'Tag', 'panelLetter'));          % letters are added in Inkscape
colormap(ax2, colormap(ax));
% the right-hand column of the composite drops shared y labels; restore them
if ~isempty(yTickLab)
    % band x area heatmaps (b, d): no axis equal/square, so the 4 x 6 cells
    % fill the same plot box as the other panels
    set(ax2, 'YTickLabel', yTickLab);
    axis(ax2, 'normal');
end
if ~isempty(yLab), ylabel(ax2, yLab, 'FontSize', 7); end
% 2026-12-17: every panel on an 85 x 65 mm canvas with the plot box fixed at
% 46 x 40 mm, 19 mm from the left and 15 mm from the bottom, so labels and
% colour bars never change the size of the box.  The colour bar sits at a
% fixed place right of the box.
if ~isempty(cbLabel)
    cb = colorbar(ax2); cb.FontSize = 6; cb.Label.String = cbLabel;
    % MATLAB has no 'millimeters' unit for axes or colour bars; the same
    % positions in cm: [67 15 3 40] mm
    cb.Units = 'centimeters';
    cb.Position = [6.7, 1.5, 0.3, 4.0];
end
ax2.Units = 'centimeters';
ax2.Position = [1.9, 1.5, 4.6, 4.0];      % [19 15 46 40] mm; set after the colour bar, which can move the axes
set(f2, 'PaperUnits', 'centimeters', 'PaperSize', sizeCm, 'PaperPosition', [0 0 sizeCm]);
print(f2, fullfile(outDir, [name '.png']), '-dpng', sprintf('-r%d', dpi));
print(f2, fullfile(outDir, [name '.svg']), '-dsvg');
close(f2);
end
