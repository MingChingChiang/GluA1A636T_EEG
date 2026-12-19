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
% their own per-panel FDR.
%
% Outputs: Figures/Fig2_AEP_VEP.png/.svg/.pdf
%          Figures/Fig3/Fig3<panel>.svg/.png: every subplot on its own for
%          layout (final manuscript Fig. 3, 2026-12-19): a1-a4 AEP
%          waveforms, b1-b4 VEP waveforms, c AEP and d VEP window-mean
%          effects, e AEP and f VEP window means per mouse (box plots).  Earlier files are first moved to
%          Figures/Fig3/archive/<timestamp>/.
%          Results/Fig2_ERP_windowmean_LMEM.csv (primary measure)
%          Results/Fig2_<AEP|VEP>_components_area_LMEM.csv (area level)
%          Results/Fig2_<AEP|VEP>_components_channel_LMEM.csv (channel level)
%          Results/derived/erp_component_features.mat (used by later figures)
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

fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 26], 'Color', 'w');
% Layout from the user's sketch (2026-12-05): for each modality a 2 x 2 block
% of waveforms (one per area) with the tall window-mean forest plot to its
% right; below both, the per-mouse window means, AEP left and VEP right.
% The grid has 6 columns: waveforms take 2 columns, the forest 2 columns and
% 2 rows, panels e and f 3 columns each.
tl  = tiledlayout(fig, 5, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
waveTiles = [1 3 7 9; 13 15 19 21];        % tile of each area, AEP row 1, VEP row 2
forestTile = [5 17];
% 5 rows: AEP waveforms (1), AEP effects (2), VEP waveforms (3),
% VEP effects (4), and the per-mouse window means of both modalities (5).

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
        'animalGeno', animalGeno, 'nAnimals', nAnimals);

    % ---- 3. LMEM per component x area (amplitude and latency) ------------
    nRows = nComp * 4;
    resArea = table('Size', [2*nRows 10], ...
        'VariableTypes', {'string','string','string','double','double','double','double','double','double','double'}, ...
        'VariableNames', {'measure','component','area','estimate_Het_minus_WT','CI_low','CI_high','tStat','p','q_FDR','hedges_g'});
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
    writetable(resArea, fullfile(dirResults, sprintf('Fig2_%s_components_area_LMEM.csv', dataset)));
    fprintf('\n%s components (area level):\n', dataset); disp(resArea);

    % ---- 4. LMEM per component x channel (table only) --------------------
    resCh = table('Size', [2*nComp*8 8], ...
        'VariableTypes', {'string','string','string','double','double','double','double','double'}, ...
        'VariableNames', {'measure','component','channel','estimate_Het_minus_WT','CI_low','CI_high','tStat','p'});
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
            end
        end
    end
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
    pTime = nan(4, numel(tTest)); tTime = nan(4, numel(tTest));
    for a = 1:4
        for i = 1:numel(tTest)
            tbl = table(erpArea(:, a, tTestIdx(i)), genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
            lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
            row = strcmp(lme.Coefficients.Name, 'genotype_Het');
            pTime(a, i) = lme.Coefficients.pValue(row); tTime(a, i) = lme.Coefficients.tStat(row);
        end
    end
    p = pTime(:); [pSorted, order] = sort(p); n = numel(p);
    q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; qTime = reshape(q, size(pTime));
    resTime = table(repelem(string(areaNames'), numel(tTest), 1), repmat(tTest', 4, 1), reshape(tTime', [], 1), reshape(pTime', [], 1), reshape(qTime', [], 1), ...
        'VariableNames', {'area','time_ms','tStat','p','q_FDR'});
    writetable(resTime, fullfile(dirResults, sprintf('Fig2_%s_timeresolved_LMEM.csv', dataset)));

    % ---- 5. Panels: waveforms per area ---------------------------------

    for a = 1:4
        ax = nexttile(tl, waveTiles(d, a), [1 2]); hold(ax, 'on');
        animWave = nan(nAnimals, nSamples);
        for k = 1:nAnimals, animWave(k, :) = mean(erpArea(animalIdx == k, a, :), 1); end
        tIn = tERPms >= plotWin{d}(1) & tERPms <= plotWin{d}(2);
        % Shade the MEASUREMENT windows of the primary measure (the mean
        % signed potential), not the old peak-search windows.
        WS = winStore.(dataset);
        for w = 1:size(WS.lims, 1)
            patch(ax, [WS.lims(w,1) WS.lims(w,2) WS.lims(w,2) WS.lims(w,1)], ...
                [-1000 -1000 1000 1000], [0.90 0.90 0.94], 'EdgeColor', 'none');
        end
        hLine = gobjects(1, 2); yMin = inf; yMax = -inf;
        for g = 1:2
            sel = animalGeno == genoNames{g};
            m = mean(animWave(sel, :), 1); se = std(animWave(sel, :), 0, 1) / sqrt(sum(sel));
            fill(ax, [tERPms(tIn) fliplr(tERPms(tIn))], [m(tIn)+se(tIn) fliplr(m(tIn)-se(tIn))], genoColors(g,:), ...
                'FaceAlpha', 0.25, 'EdgeColor', 'none');
            hLine(g) = plot(ax, tERPms(tIn), m(tIn), 'Color', genoColors(g,:), 'LineWidth', 1.1);
            yMin = min(yMin, min(m(tIn) - se(tIn))); yMax = max(yMax, max(m(tIn) + se(tIn)));
        end
        % 2026-12-19 meeting: stimulus on and off.  Dotted lines at onset and
        % offset, and a black bar along the top of the axes for the time the
        % stimulus is on (white-noise burst 100 ms, LED 500 ms).
        if strcmp(dataset, 'AEP'), stimDur = stimDurAEP; else, stimDur = stimDurVEP; end
        xline(ax, 0, 'k:'); xline(ax, stimDur, 'k:'); yline(ax, 0, 'k:');
        yr = yMax - yMin;
        yl = [yMin - 0.18*yr, yMax + 0.15*yr];
        set(ax, 'XLim', plotWin{d}, 'YLim', yl, 'Layer', 'top');
        % stimulus bar just above the axes (outside the data area)
        plot(ax, [0 stimDur], (yl(2) + 0.04*diff(yl)) * [1 1], 'k-', 'LineWidth', 3, 'Clipping', 'off', 'Tag', 'stimBar');
        % Significant genotype effect (time-resolved LMEM, q < 0.05): one
        % thick black bar per run of significant time points, always in the
        % same row just above the x axis (option A of 2026-12-19).
        sig = qTime(a, :) < 0.05;
        if any(sig)
            yBar = yMin - 0.1*yr; dtT = median(diff(tTest));
            runEdges = diff([0 sig 0]); runOn = find(runEdges == 1); runOff = find(runEdges == -1) - 1;
            for r = 1:numel(runOn)
                plot(ax, [tTest(runOn(r)) - dtT/2, tTest(runOff(r)) + dtT/2], yBar * [1 1], 'k-', ...
                    'LineWidth', 2.5, 'Tag', 'sigBar');
            end
        end
        % title above the stimulus bar and the window labels
        title(ax, sprintf('%s %s', dataset, areaNames{a}), 'VerticalAlignment', 'bottom');
        ax.Title.Units = 'data'; ax.Title.Position(2) = yl(2) + 0.20*diff(yl);
        xlabel(ax, 'Time (ms)'); ylabel(ax, 'Amplitude (\muV)');
        text(ax, -0.28, 1.1, sprintf('%s%d', char('a' + 2*(d-1)), a), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 10, 'Tag', 'panelLetter');
        axWave(d, a) = ax;                   %#ok<SAGROW> % kept for the single-panel export
        if a <= 2
            % Label the measurement windows ABOVE the axes of the top row
            % (2026-12-19 meeting), centred on their shading.
            for w = 1:size(WS.lims, 1)
                text(ax, mean(WS.lims(w, :)), yl(2) + 0.08*diff(yl), strrep(WS.names{w}, 'Mean', ''), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                    'FontSize', 7, 'Color', [0.30 0.30 0.40], 'Clipping', 'off');
            end
        end
        if a == 4, legend(ax, hLine, {'WT', 'Het'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 6.5); end
    end

    % ---- 6a. Panel: genotype effect on the WINDOW MEANS (primary) --------
    % This replaces the old peak-amplitude forest plot as the headline
    % statistic of the figure.
    WS = winStore.(dataset);
    axW = nexttile(tl, forestTile(d), [2 2]); hold(axW, 'on');
    axWin(d) = axW;                      %#ok<SAGROW> % kept so step 7 can add the stars
    % 2026-12-19 meeting: no colour code for the areas.  The area that
    % receives the stimulus (AC for sound, VC for light) is drawn black and
    % its name in bold; the other areas are grey.  Window blocks are
    % separated by a wider gap (gapW rows) and named above each block.
    recvArea = struct('AEP', 'AC', 'VEP', 'VC');
    % 2026-12-19 (later note): the plot is turned by 90 degrees, so the areas
    % run along the x axis and the Het - WT difference is on the y axis.
    nW = size(WS.lims, 1); gapW = 0.9;
    % x positions: 4 areas per window, one unit apart, plus an extra gap of
    % gapW units between windows
    xPosW = (1:4*nW) + gapW * floor((0:4*nW-1) / 4);
    i = 0; tickLab = cell(1, 4 * nW);
    for w = 1:nW
        for a = 1:4
            i = i + 1;
            if strcmp(areaNames{a}, recvArea.(dataset)), cA = [0 0 0]; tickLab{i} = ['\bf' areaNames{a}];
            else, cA = [0.60 0.60 0.60]; tickLab{i} = areaNames{a}; end
            errorbar(axW, xPosW(i), WS.est(a, w), WS.est(a, w) - WS.lo(a, w), WS.hi(a, w) - WS.est(a, w), ...
                'o', 'Color', cA, 'MarkerFaceColor', cA, ...
                'MarkerSize', 3.5, 'LineWidth', 0.9, 'CapSize', 3);
            % Significance stars are added in step 7, once the correction
            % has been applied across both modalities together.
        end
    end
    yline(axW, 0, 'k:');
    % y range with room above the highest CI for the stars and window names
    yLo = min(WS.lo(:)); yHi = max(WS.hi(:)); ySpan = yHi - yLo;
    ylW = [yLo - 0.08*ySpan, yHi + 0.30*ySpan];
    for w = 1:nW
        text(axW, mean(xPosW((w-1)*4 + (1:4))), ylW(2), strrep(WS.names{w}, 'Mean', ''), ...
            'FontWeight', 'bold', 'FontSize', 7, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
        if w < nW, xline(axW, xPosW(w*4) + 0.5 + gapW/2, 'Color', [0.85 0.85 0.85]); end
    end
    set(axW, 'XTick', xPosW, 'XTickLabel', tickLab, 'TickLabelInterpreter', 'tex', 'XTickLabelRotation', 0, ...
        'XLim', [0.4, max(xPosW) + 0.6], 'YLim', ylW, 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
    ylabel(axW, {'Het - WT mean potential', '(\muV, 95% CI)'}, 'FontSize', 7);
    text(axW, -0.06, 1.04, char('b' + 2*(d-1)), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');


end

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

% Add the significance stars now that the corrected p values exist.  The axes
% handles were kept in step 6a: calling nexttile again would create a new
% axes on top of the forest plot instead of reusing it.
for d = 1:2
    WS = winStore.(datasets{d});
    axW = axWin(d); hold(axW, 'on');
    nW = numel(WS.names); gapW = 0.9;
    % the same x positions as in step 6a
    xPosW = (1:4*nW) + gapW * floor((0:4*nW-1) / 4);
    ySpan = max(WS.hi(:)) - min(WS.lo(:));
    i = 0;
    for w = 1:numel(WS.names)
        for a = 1:4
            i = i + 1;
            if WS.adjP(a,w) < 0.001, st = '***'; elseif WS.adjP(a,w) < 0.01, st = '**'; elseif WS.adjP(a,w) < 0.05, st = '*'; else, st = ''; end
            if ~isempty(st)
                text(axW, xPosW(i), WS.hi(a,w) + 0.02*ySpan, st, 'FontSize', 11, 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom', 'Tag', 'star');
            end
        end
    end
end

% ---- 8. Panels e, f: window means per mouse, one panel per modality ------
% 2026-11-22 revision: every dot has the same opacity (the cortical area that
% receives the stimulus is no longer drawn darker), and the auditory (e) and
% visual (f) windows are separate panels.  Only the drawing changed: the
% corrected p values still come from the single family of step 7, which spans
% both modalities.
rng(1);                                         % reproducible horizontal jitter
dotAlpha = 0.6;
eTiles = [25 28];
axE = gobjects(1, 2);
for d = 1:2
    ds = datasets{d}; WS = winStore.(ds);
    axE(d) = nexttile(tl, eTiles(d), [1 3]); ax = axE(d); hold(ax, 'on');
    xPos = 0; xtP = []; xtL = {};
    winLab = struct('x', {}, 'txt', {});
    for w = 1:numel(WS.names)
        for a = 1:4
            xPos = xPos + 1;
            am = accumarray(WS.animalIdx, WS.winMean(:, a, w), [WS.nAnimals 1], @mean);
            isH = WS.animalGeno == "Het";
            for g = 1:2
                v = am(WS.animalGeno == genoNames{g}); col = genoColors(g, :);
                xc = xPos + (g - 1.5) * 0.34;
                % Tukey box plot: quartiles, median, and whiskers to the most extreme
                % value within 1.5 x IQR of the box (Krzywinski & Altman 2014)
                qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                pc = [min(v(v >= qs(1) - 1.5*iq)), qs, max(v(v <= qs(3) + 1.5*iq))];
                plot(ax, xc*[1 1], pc([1 2]), '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc*[1 1], pc([4 5]), '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc + 0.24/4*[-1 1], pc([1 1]), '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc + 0.24/4*[-1 1], pc([5 5]), '-', 'Color', col, 'LineWidth', 0.8);
                patch(ax, xc + 0.24/2*[-1 1 1 -1], pc([2 2 4 4]), col, 'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
                plot(ax, xc + 0.24/2*[-1 1], pc([3 3]), '-', 'Color', col, 'LineWidth', 1.6);
                scatter(ax, xc + (rand(numel(v),1)-0.5)*0.24*0.8, v, 6, col, 'filled', 'MarkerFaceAlpha', dotAlpha);
            end
            if WS.adjP(a,w) < 0.05
                if WS.adjP(a,w) < 0.001, st = '***'; elseif WS.adjP(a,w) < 0.01, st = '**'; else, st = '*'; end
                text(ax, xPos, max(am) + 0.07*range(am), st, 'HorizontalAlignment', 'center', 'FontSize', 8);
            end
            xtP(end+1) = xPos;                          %#ok<SAGROW>
            xtL{end+1} = areaNames{a};                  %#ok<SAGROW>
        end
        % Name the window once, below its block of four areas, instead of
        % repeating it on every tick.
        winLab(end+1) = struct('x', xPos - 1.5, ...
            'txt', sprintf('%s %s', ds, strrep(WS.names{w}, 'Mean', '')));  %#ok<SAGROW>
        if w < numel(WS.names), xline(ax, xPos + 0.5, 'Color', [0.85 0.85 0.85]); end
    end
    yline(ax, 0, ':', 'Color', [0.6 0.6 0.6]);
    set(ax, 'XTick', xtP, 'XTickLabel', xtL, 'XLim', [0.4 xPos+0.6], 'FontSize', 6, 'XTickLabelRotation', 0);
    ylabel(ax, 'mean potential (\muV)', 'FontSize', 7);
    yl = ylim(ax);
    for k = 1:numel(winLab)
        text(ax, winLab(k).x, yl(1) - 0.16*diff(yl), winLab(k).txt, ...
            'HorizontalAlignment', 'center', 'FontSize', 6.5, 'FontWeight', 'bold');
    end
    ylim(ax, [yl(1) - 0.22*diff(yl), yl(2) + 0.05*diff(yl)]);   % headroom: the top dot was clipped
    text(ax, -0.11, 1.10, char('e' + d - 1), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11, 'Tag', 'panelLetter');
    title(ax, sprintf('%s: fixed-window mean signed potential, one dot per mouse (Tukey box)', ds), 'FontSize', 7.5);
    box(ax, 'off');
end

% ---- 9. Write the window-mean statistics table --------------------------
wRows = table();
for d = 1:2
    ds = datasets{d}; WS = winStore.(ds);
    for w = 1:numel(WS.names)
        for a = 1:4
            isPrim = strcmp(areaNames{a}, sensoryArea.(ds)) && strcmp(WS.names{w}, 'EarlyMean');
            wRows = [wRows; table(string(ds), string(WS.names{w}), string(areaNames{a}), ...
                WS.lims(w,1), WS.lims(w,2), WS.est(a,w), WS.lo(a,w), WS.hi(a,w), ...
                WS.p(a,w), WS.adjP(a,w), WS.g(a,w), "Secondary", ...
                'VariableNames', {'dataset','window','area','tStart_ms','tEnd_ms', ...
                    'estimate','CIlow','CIhigh','p','adjP','hedgesG','family'})]; %#ok<AGROW>
            if isPrim, wRows.family(end) = "Primary"; end
        end
    end
end
writetable(wRows, fullfile(dirResults, 'Fig2_ERP_windowmean_LMEM.csv'));
fprintf('\nWindow-mean contrasts (adjP < 0.05):\n');
disp(wRows(wRows.adjP < 0.05, {'dataset','window','area','estimate','CIlow','CIhigh','adjP','hedgesG','family'}));

save(fullfile(dirDerived, 'erp_component_features.mat'), '-struct', 'featStore');
% Never overwrite earlier figures: the whole-figure files and the single
% panels of manuscript Fig. 3 are first moved to Figures/Fig3/archive/<timestamp>/.
panelDir = fullfile(dirFigures, 'Fig3');
if ~exist(panelDir, 'dir'), mkdir(panelDir); end
oldFiles = [dir(fullfile(panelDir, 'Fig3*.png')); dir(fullfile(panelDir, 'Fig3*.svg')); ...
            dir(fullfile(dirFigures, 'Fig2_AEP_VEP.*'))];
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
    mkdir(archiveDir);
    for k = 1:numel(oldFiles), movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir); end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end
% The whole figure is a layout preview; panel letters are added in Inkscape.
delete(findobj(fig, 'Tag', 'panelLetter'));
figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), 'PaperPosition', [0 0 figPos(3:4)]);
print(fig, fullfile(dirFigures, 'Fig2_AEP_VEP.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'Fig2_AEP_VEP.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'Fig2_AEP_VEP.pdf'), '-dpdf');   % vector PDF for the LaTeX manuscript
fprintf('Figure 2 saved to %s\n', dirFigures);

% ---- 10. Every subplot on its own, as SVG and PNG, for layout in Inkscape --
% Manuscript Fig. 3 after the 2026-11-22 revision.  Each axes is copied with
% its legend into a figure of its own; the panel letters are deleted from the
% copy because they are added in Inkscape.  Old panels are never overwritten:
% they are first moved to Figures/Fig3/archive/<timestamp>/.
% {axes, file name, width x height in cm}
% Final letters (2026-12-19): a sound traces, b light traces, c sound window
% means, d light window means; e, f are the box plots of step 11.
panelList = {axWave(1,1), 'Fig3a1', [4.5 4.6]; axWave(1,2), 'Fig3a2', [4.5 4.6]; ...
             axWave(1,3), 'Fig3a3', [4.5 4.6]; axWave(1,4), 'Fig3a4', [4.5 4.6]; ...
             axWave(2,1), 'Fig3b1', [4.5 4.6]; axWave(2,2), 'Fig3b2', [4.5 4.6]; ...
             axWave(2,3), 'Fig3b3', [4.5 4.6]; axWave(2,4), 'Fig3b4', [4.5 4.6]; ...
             axWin(1),    'Fig3c',  [7.4 5.5]; ...
             axWin(2),    'Fig3d',  [10.8 5.5]};
for k = 1:size(panelList, 1)
    ax = panelList{k, 1}; sizeCm = panelList{k, 3};
    objs = ax;
    if ~isempty(ax.Legend), objs = [objs ax.Legend]; end %#ok<AGROW>
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 sizeCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    delete(findobj(ax2, 'Tag', 'panelLetter'));
    % one font size for every stand-alone panel (the composite used larger
    % type for the waveforms), so the panels match when placed side by side
    set(ax2, 'FontSize', 8, 'TitleFontSizeMultiplier', 1.1);   % 2026-12-19: larger axis text
    if startsWith(panelList{k, 2}, 'Fig3a') || startsWith(panelList{k, 2}, 'Fig3b')
        % waveforms: fixed plot box with room above it for the stimulus bar,
        % the window labels and the title (2026-12-19)
        set(ax2, 'Units', 'centimeters', 'Position', [1.25 1.0 sizeCm(1)-1.45 sizeCm(2)-2.1]);
    elseif strcmp(panelList{k, 2}, 'Fig3c') || strcmp(panelList{k, 2}, 'Fig3d')
        % window means, areas on x: fixed plot box with room above it for the
        % window names, as in the box plots e, f; smaller area names so they
        % do not touch
        set(ax2, 'Units', 'centimeters', 'Position', [1.7 0.8 sizeCm(1)-1.9 sizeCm(2)-1.5]);
        ax2.XAxis.FontSize = 7;
    else
        set(ax2, 'Units', 'normalized', 'OuterPosition', [0 0 1 1]);
    end
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', sizeCm, 'PaperPosition', [0 0 sizeCm]);
    print(f2, fullfile(panelDir, [panelList{k, 2} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelDir, [panelList{k, 2} '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDir);

% ---- 11. Alternative style for panels e, f: scatter + box plot -----------
% Requested 2026-12-05 to compare with the dot + mean-bar style above.  For
% each genotype x area x window: the box spans the 25th-75th percentile of
% the animal means, the line inside it is the median, the whiskers reach the
% most extreme mouse within 1.5 x IQR of the box (Tukey; 2026-12-05, replacing
% 5th-95th percentiles, which 12-13 mice per group cannot estimate),
% and every mouse is drawn as a dot on top.  The
% significance stars are the same corrected values as in panels e, f.
% Outputs: Figures/Fig3/Fig3e.svg/.png (AEP), Fig3f.svg/.png (VEP), the final panels e, f.
rng(1);                                         % reproducible horizontal jitter
boxW = 0.26;                                    % box width (x units)
for d = 1:2
    ds = datasets{d}; WS = winStore.(ds);
    % width follows the number of windows (AEP 2, VEP 3) so the area names fit
    if d == 1, sizeCm = [7.4 5.5]; else, sizeCm = [10.8 5.5]; end
    f3 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 sizeCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f3, 'light'); end
    ax = axes(f3); hold(ax, 'on');
    xPos = 0; xtP = []; xtL = {}; winX = []; winTxt = {}; sepX = [];
    allVals = [];
    gapX = 0.9;                                  % extra space between window blocks (2026-12-19)
    for w = 1:numel(WS.names)
        if w > 1, sepX(end+1) = xPos + 0.5 + gapX/2; xPos = xPos + gapX; end %#ok<SAGROW>
        for a = 1:4
            xPos = xPos + 1;
            am = accumarray(WS.animalIdx, WS.winMean(:, a, w), [WS.nAnimals 1], @mean);
            allVals = [allVals; am]; %#ok<AGROW>
            for g = 1:2
                v = am(WS.animalGeno == genoNames{g});
                xc = xPos + (g - 1.5) * 0.36;
                % Tukey box plot: quartiles, median, and whiskers to the most extreme
                % animal within 1.5 x IQR of the box (Krzywinski & Altman 2014)
                qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                pc = [min(v(v >= qs(1) - 1.5*iq)), qs, max(v(v <= qs(3) + 1.5*iq))];
                col = genoColors(g, :);
                % whiskers (Tukey, 1.5 x IQR) with short caps
                plot(ax, [xc xc], [pc(1) pc(2)], '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, [xc xc], [pc(4) pc(5)], '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc + boxW/4*[-1 1], [pc(1) pc(1)], '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc + boxW/4*[-1 1], [pc(5) pc(5)], '-', 'Color', col, 'LineWidth', 0.8);
                % box (25th-75th percentile) and median
                patch(ax, xc + boxW/2*[-1 1 1 -1], [pc(2) pc(2) pc(4) pc(4)], col, ...
                    'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
                plot(ax, xc + boxW/2*[-1 1], [pc(3) pc(3)], '-', 'Color', col, 'LineWidth', 1.6);
                % one dot per mouse, same opacity for every dot
                scatter(ax, xc + (rand(numel(v),1)-0.5)*boxW*0.8, v, 6, col, 'filled', 'MarkerFaceAlpha', 0.6);
            end
            if WS.adjP(a,w) < 0.05
                if WS.adjP(a,w) < 0.001, st = '***'; elseif WS.adjP(a,w) < 0.01, st = '**'; else, st = '*'; end
                text(ax, xPos, max(am) + 0.05*range(am), st, 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom', 'FontSize', 11);
            end
            xtP(end+1) = xPos; %#ok<SAGROW>
            if strcmp(areaNames{a}, sensoryArea.(ds)), xtL{end+1} = ['\bf' areaNames{a}]; else, xtL{end+1} = areaNames{a}; end %#ok<SAGROW>
        end
        winX(end+1) = xPos - 1.5; winTxt{end+1} = strrep(WS.names{w}, 'Mean', ''); %#ok<SAGROW>
    end
    for k = 1:numel(sepX), xline(ax, sepX(k), 'Color', [0.85 0.85 0.85]); end
    yline(ax, 0, ':', 'Color', [0.6 0.6 0.6]);
    % 2026-12-19 (later note): a wider y range, so the boxes and whiskers do
    % not fill the whole height of the panel
    yl = [min(allVals) max(allVals)] + [-0.20 0.40] * range(allVals);
    % window names above their block (as in panels a-d); the box-plot key
    % (box = 25-75 %, line = median, whiskers = 1.5 x IQR) is in the legend
    for k = 1:numel(winX)
        text(ax, winX(k), yl(2), winTxt{k}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontSize', 8, 'FontWeight', 'bold', 'Clipping', 'off');
    end
    ylim(ax, yl);
    set(ax, 'XTick', xtP, 'XTickLabel', xtL, 'XLim', [0.4 xPos+0.6], 'FontSize', 8, 'TickDir', 'out', 'Box', 'off', ...
        'XTickLabelRotation', 0, 'TickLabelInterpreter', 'tex');
    ylabel(ax, 'Mean potential (\muV)');
    % same plot box as panels c, d (files Fig3b, Fig3d); smaller area names
    set(ax, 'Units', 'centimeters', 'Position', [1.7 0.8 sizeCm(1)-1.9 sizeCm(2)-1.5]);
    ax.XAxis.FontSize = 7;
    set(f3, 'PaperUnits', 'centimeters', 'PaperSize', sizeCm, 'PaperPosition', [0 0 sizeCm]);
    nm = sprintf('Fig3%s', char('e' + d - 1));   % final panels e, f (earlier files Fig3e_box, Fig3f_box)
    print(f3, fullfile(panelDir, [nm '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f3, fullfile(panelDir, [nm '.svg']), '-dsvg');
    close(f3);
end
fprintf('Box-plot versions of e and f saved to %s\n', panelDir);

