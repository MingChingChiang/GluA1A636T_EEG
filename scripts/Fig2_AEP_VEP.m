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

fig = figure('Units', 'centimeters', 'Position', [2 2 17 26], 'Color', 'w');
tl  = tiledlayout(fig, 5, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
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
    rowOffset = (d - 1) * 8;                  % AEP uses tiles 1-8, VEP tiles 9-16
    for a = 1:4
        ax = nexttile(tl, rowOffset + a); hold(ax, 'on');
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
        xline(ax, 0, 'k:'); yline(ax, 0, 'k:');
        if strcmp(dataset, 'VEP'), xline(ax, 500, 'k:'); end     % LED off
        yr = yMax - yMin;
        yl = [yMin - 0.18*yr, yMax + 0.15*yr];
        set(ax, 'XLim', plotWin{d}, 'YLim', yl, 'Layer', 'top');
        % black bar = time points with a significant genotype effect (q < 0.05)
        sig = qTime(a, :) < 0.05;
        if any(sig)
            yBar = yMin - 0.1*yr;
            plot(ax, tTest(sig), yBar * ones(1, sum(sig)), 's', 'MarkerSize', 2.2, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
        end
        title(ax, sprintf('%s %s', dataset, areaNames{a}));
        xlabel(ax, 'Time (ms)'); if a == 1, ylabel(ax, 'Amplitude (\muV)'); end
        text(ax, -0.28, 1.1, sprintf('%s%d', char('a' + 2*(d-1)), a), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 10);
        if a == 1
            % Label the measurement windows above the shading.
            for w = 1:size(WS.lims, 1)
                text(ax, mean(WS.lims(w, :)), yl(2), strrep(WS.names{w}, 'Mean', ''), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
                    'FontSize', 6, 'Color', [0.35 0.35 0.45]);
            end
        end
        if a == 4, legend(ax, hLine, {'WT', 'Het'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 6.5); end
    end

    % ---- 6a. Panel: genotype effect on the WINDOW MEANS (primary) --------
    % This replaces the old peak-amplitude forest plot as the headline
    % statistic of the figure.
    WS = winStore.(dataset);
    axW = nexttile(tl, rowOffset + 4 + 1, [1 4]); hold(axW, 'on');
    axWin(d) = axW;                      %#ok<SAGROW> % kept so step 7 can add the stars
    colA = [0.20 0.20 0.20; 0.35 0.55 0.35; 0.75 0.55 0.15; 0.75 0.30 0.30];
    nWrow = 4 * size(WS.lims, 1);
    yPos = nWrow:-1:1; i = 0;
    for w = 1:size(WS.lims, 1)
        for a = 1:4
            i = i + 1;
            errorbar(axW, WS.est(a, w), yPos(i), WS.est(a, w) - WS.lo(a, w), WS.hi(a, w) - WS.est(a, w), ...
                'horizontal', 'o', 'Color', colA(a,:), 'MarkerFaceColor', colA(a,:), ...
                'MarkerSize', 3.5, 'LineWidth', 0.9, 'CapSize', 2);
            % Significance stars are added in step 7, once the correction
            % has been applied across both modalities together.
        end
    end
    xline(axW, 0, 'k:');
    for w = 2:size(WS.lims, 1), yline(axW, nWrow - (w-1)*4 + 0.5, 'Color', [0.8 0.8 0.8]); end
    for w = 1:size(WS.lims, 1)
        text(axW, max(xlim(axW)), nWrow - (w-1)*4 - 1.5, [strrep(WS.names{w}, 'Mean', '') ' window '], ...
            'FontWeight', 'bold', 'FontSize', 7, 'HorizontalAlignment', 'right');
    end
    set(axW, 'YTick', fliplr(yPos), 'YTickLabel', repmat(fliplr(areaNames), 1, size(WS.lims,1)), ...
        'YLim', [0.5 nWrow+0.5], 'FontSize', 7);
    xlabel(axW, 'Het - WT mean potential (\muV, 95% CI)', 'FontSize', 7);
    text(axW, -0.06, 1.04, char('b' + 2*(d-1)), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);
    title(axW, 'primary measure: fixed-window mean', 'FontWeight', 'normal', 'FontSize', 7.5);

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
    nWrow = 4 * numel(WS.names); yPos = nWrow:-1:1; i = 0;
    for w = 1:numel(WS.names)
        for a = 1:4
            i = i + 1;
            if WS.adjP(a,w) < 0.001, st = '***'; elseif WS.adjP(a,w) < 0.01, st = '**'; elseif WS.adjP(a,w) < 0.05, st = '*'; else, st = ''; end
            if ~isempty(st)
                text(axW, WS.hi(a,w), yPos(i), ['  ' st], 'FontSize', 8, 'VerticalAlignment', 'middle');
            end
        end
    end
end

% ---- 8. Panel e: window means per mouse, both modalities ----------------
axE = nexttile(tl, 17, [1 4]); hold(axE, 'on');
xPos = 0; xtP = []; xtL = {};
winLab = struct('x', {}, 'txt', {});
for d = 1:2
    ds = datasets{d}; WS = winStore.(ds);
    for w = 1:numel(WS.names)
        for a = 1:4
            xPos = xPos + 1;
            am = accumarray(WS.animalIdx, WS.winMean(:, a, w), [WS.nAnimals 1], @mean);
            isH = WS.animalGeno == "Het";
            alph = 0.25; if strcmp(areaNames{a}, sensoryArea.(ds)), alph = 0.8; end
            scatter(axE, xPos - 0.17 + 0.05*randn(sum(~isH),1), am(~isH), 6, colWT,  'filled', 'MarkerFaceAlpha', alph);
            scatter(axE, xPos + 0.17 + 0.05*randn(sum( isH),1), am( isH), 6, colHet, 'filled', 'MarkerFaceAlpha', alph);
            plot(axE, xPos - 0.17 + [-0.1 0.1], mean(am(~isH))*[1 1], '-', 'Color', colWT,  'LineWidth', 1.4);
            plot(axE, xPos + 0.17 + [-0.1 0.1], mean(am( isH))*[1 1], '-', 'Color', colHet, 'LineWidth', 1.4);
            if WS.adjP(a,w) < 0.05
                if WS.adjP(a,w) < 0.001, st = '***'; elseif WS.adjP(a,w) < 0.01, st = '**'; else, st = '*'; end
                text(axE, xPos, max(am) + 0.07*range(am), st, 'HorizontalAlignment', 'center', 'FontSize', 8);
            end
            xtP(end+1) = xPos;                          %#ok<SAGROW>
            xtL{end+1} = areaNames{a};                  %#ok<SAGROW>
        end
        % Name the window once, above its block of four areas, instead of
        % repeating it on every tick.
        winLab(end+1) = struct('x', xPos - 1.5, ...
            'txt', sprintf('%s %s', ds, strrep(WS.names{w}, 'Mean', '')));  %#ok<SAGROW>
        if w < numel(WS.names), xline(axE, xPos + 0.5, 'Color', [0.85 0.85 0.85]); end
    end
    if d == 1, xline(axE, xPos + 0.5, 'k', 'LineWidth', 1.2); end
end
yline(axE, 0, ':', 'Color', [0.6 0.6 0.6]);
set(axE, 'XTick', xtP, 'XTickLabel', xtL, 'XLim', [0.4 xPos+0.6], 'FontSize', 6, 'XTickLabelRotation', 0);
ylabel(axE, 'mean potential (\muV)', 'FontSize', 7);
yl = ylim(axE);
for k = 1:numel(winLab)
    text(axE, winLab(k).x, yl(1) - 0.16*diff(yl), winLab(k).txt, ...
        'HorizontalAlignment', 'center', 'FontSize', 6.5, 'FontWeight', 'bold');
end
ylim(axE, [yl(1) - 0.22*diff(yl), yl(2)]);
text(axE, -0.055, 1.10, 'e', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);
text(axE, 0.5, 1.10, 'Fixed-window mean signed potential, one dot per mouse (AEP left, VEP right)', ...
    'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold');
box(axE, 'off');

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
figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), 'PaperPosition', [0 0 figPos(3:4)]);
print(fig, fullfile(dirFigures, 'Fig2_AEP_VEP.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'Fig2_AEP_VEP.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'Fig2_AEP_VEP.pdf'), '-dpdf');   % vector PDF for the LaTeX manuscript
fprintf('Figure 2 saved to %s\n', dirFigures);
