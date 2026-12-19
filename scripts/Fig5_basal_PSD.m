% Fig5_basal_PSD.m
% -------------------------------------------------------------------------
% FIGURE 5: resting-state (basal) EEG power spectra.
%
% Data: Data/raw/basal_PSD/Basal_PSD.mat
%   WT_PSD  : 24 sessions x 8 channels x 501 frequencies (0-100 Hz, 0.2 Hz)
%   Het_PSD : 26 sessions x 8 channels x 501 frequencies
%   The stored values are ALREADY log10(power) (Welch PSD of 2-s epochs).
%
% Panels
%   a  grand-average spectra per cortical area, WT vs Het (animal-level mean +/- SEM)
%   b  band power (all channels averaged): LMEM estimate of the genotype effect with 95 % CI
%   c  band x area map of the genotype effect (t statistic, hemispheres averaged), FDR-marked
%   d, e  aperiodic slope and the level of the fit at 55 Hz per area (offset kept in the table)
%
% Statistics: for every measure one linear mixed-effects model
%       measure ~ genotype + cohort + (1 | animal)
%   sessions are the observations, animal is a random intercept (each animal
%   contributed 1-4 sessions), cohort (2021 vs 2022) is a fixed covariate.
%   P values of the genotype term are corrected with Benjamini-Hochberg FDR
%   inside each panel family.  Effect size = Hedges g computed on animal means.
%
% Outputs: Figures/Fig5_basal_PSD.png/.svg, Results/Fig5_*.csv
%          Figures/FigS1/FigS1a1-a4, b, c, d, e .svg/.png: every subplot on
%          its own for layout in Inkscape.  After the 2026-11-22 revision
%          this figure (all animals, post-stimulation block) is
%          Supplementary Fig. S1; earlier files are first moved to
%          Figures/FigS1/archive/<timestamp>/.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'session_table.mat'), 'T');

% ---- 1. Load the spectra and build one long table ------------------------
B = load(fullfile(dirRaw, 'basal_PSD', 'Basal_PSD.mat'));
B = B.Basal_PSD;
faxis = B.faxis(:)';                       % 1 x 501
% We use the un-notched spectra and simply ignore 55-65 Hz (line noise)
% in every band and in every fit.  The "filtered_*" fields subtract the
% 60 Hz peak and can become negative, so they are not used.
logPSD = cat(1, B.WT_PSD, B.Het_PSD);      % 50 sessions x 8 channels x 501 freqs, log10 units
sessFiles = [{B.WT_sessions.name}, {B.Het_sessions.name}]';

% match each session with the session table (animal, cohort ...)
Tb = T(strcmp(T.dataset, 'basal'), :);
[tf, loc] = ismember(sessFiles, Tb.file);
assert(all(tf), 'basal session names not found in the session table');
Tb = Tb(loc, :);                           % now row i of Tb corresponds to row i of logPSD
nSess = height(Tb);
genotype = categorical(Tb.genotype, {'WT','Het'});     % WT is the reference level
cohort   = categorical(Tb.cohort);
animal   = categorical(Tb.animal);

% ---- 2. Band power and aperiodic (1/f) parameters per session x channel --
nBands = size(bandEdges, 1);
bandPower = nan(nSess, 8, nBands);         % log10 of the mean linear power in the band
for b = 1:nBands
    % band edges are inclusive at both ends (see config_project.m)
    fIn = faxis >= bandEdges(b,1) & faxis <= bandEdges(b,2);
    bandPower(:, :, b) = log10(mean(10.^logPSD(:, :, fIn), 3));
end

% Aperiodic component: straight line fitted to log10(power) versus log10(f)
% between 30 and 100 Hz (line noise 55-65 Hz excluded).  In this range the
% spectrum has no clear oscillatory peak, so the slope reflects the 1/f
% "background" (related to the excitation/inhibition balance) and the
% offset reflects broadband power.
fitRange = faxis >= 30 & faxis <= 100 & ~(faxis > 55 & faxis < 65);
xFit = log10(faxis(fitRange))';
apSlope  = nan(nSess, 8);
apOffset = nan(nSess, 8);
for s = 1:nSess
    for ch = 1:8
        yFit = squeeze(logPSD(s, ch, fitRange));
        p = polyfit(xFit, yFit, 1);          % p(1) = slope, p(2) = intercept at log10(f)=0
        apSlope(s, ch)  = p(1);
        apOffset(s, ch) = p(2);
    end
end
% Level of the fitted line at the centre of the fit range (~55 Hz, inside it),
% a measure of broadband aperiodic power that does not move with the slope;
% the offset (at 1 Hz) does: offset = level55 - log10(55) x slope.
fcLevel = sqrt(30 * 100);
apLevel55 = apOffset + apSlope * log10(fcLevel);

% ---- 3. Helper values used by all panels ---------------------------------
% Animal-level averages (for plotting and for Hedges g).  Every animal gets
% one number per measure = mean over its sessions.
[animalList, ~, animalIdx] = unique(Tb.animal, 'stable');
nAnimals = numel(animalList);
animalGeno = strings(nAnimals, 1);
for a = 1:nAnimals, animalGeno(a) = Tb.genotype{find(animalIdx == a, 1)}; end
isWTanimal  = animalGeno == "WT";
isHetanimal = animalGeno == "Het";

% Benjamini-Hochberg FDR is written inline wherever it is needed (no extra
% function).  The three lines are always the same:
%   [pSorted, order] = sort(p); n = numel(p);
%   q = pSorted .* n ./ (1:n)';  q = flipud(cummin(flipud(q)));  q(order) = q;
% i.e. sort the p values, multiply by n/rank, enforce monotonicity from the
% largest p downwards, and put the q values back in the original order.

% ---- 4. LMEM: band power, all channels averaged (panel b) ----------------
bandPowerAvg = squeeze(mean(bandPower, 2));         % sessions x bands
resB = table('Size', [nBands 9], 'VariableTypes', {'string','double','double','double','double','double','double','double','double'}, ...
    'VariableNames', {'band','estimate_Het_minus_WT','CI_low','CI_high','tStat','df','p','q_FDR','hedges_g'});
for b = 1:nBands
    tbl = table(bandPowerAvg(:, b), genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
    lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
    row = strcmp(lme.Coefficients.Name, 'genotype_Het');
    resB.band(b)       = bandNames{b};
    resB.estimate_Het_minus_WT(b) = lme.Coefficients.Estimate(row);
    resB.CI_low(b)     = lme.Coefficients.Lower(row);
    resB.CI_high(b)    = lme.Coefficients.Upper(row);
    resB.tStat(b)      = lme.Coefficients.tStat(row);
    resB.df(b)         = lme.Coefficients.DF(row);
    resB.p(b)          = lme.Coefficients.pValue(row);
    % Hedges g on animal means
    am = accumarray(animalIdx, bandPowerAvg(:, b), [nAnimals 1], @mean);
    x1 = am(isWTanimal); x2 = am(isHetanimal);
    sp = sqrt(((numel(x1)-1)*var(x1) + (numel(x2)-1)*var(x2)) / (numel(x1)+numel(x2)-2));
    J  = 1 - 3 / (4*(numel(x1)+numel(x2)) - 9);          % small-sample correction
    resB.hedges_g(b) = J * (mean(x2) - mean(x1)) / sp;
end
% FDR over the 6 bands
p = resB.p; [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; resB.q_FDR = q;
writetable(resB, fullfile(dirResults, 'Fig5b_bandpower_allchannels_LMEM.csv'));
disp(resB)

% ---- 5. LMEM: band power per channel (panel c) ---------------------------
tMap = nan(nBands, 8); pMap = nan(nBands, 8); estMap = nan(nBands, 8);
for b = 1:nBands
    for ch = 1:8
        tbl = table(bandPower(:, ch, b), genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
        lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        tMap(b, ch)   = lme.Coefficients.tStat(row);
        pMap(b, ch)   = lme.Coefficients.pValue(row);
        estMap(b, ch) = lme.Coefficients.Estimate(row);
    end
end
p = pMap(:); [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; qMap = reshape(q, size(pMap));
resC = table(repmat(bandNames', 8, 1), repelem(chanNames', nBands, 1), estMap(:), tMap(:), pMap(:), qMap(:), ...
    'VariableNames', {'band','channel','estimate_Het_minus_WT','tStat','p','q_FDR'});
writetable(resC, fullfile(dirResults, 'Fig5c_bandpower_perchannel_LMEM.csv'));

% ---- Band power per AREA (panel c) -----------------------------------------
% The two hemispheres of an area are averaged (meeting item M9); the per-
% channel table above is kept for reference but no longer drawn.
tMapA = nan(nBands, 4); pMapA = nan(nBands, 4); estMapA = nan(nBands, 4);
for b = 1:nBands
    for a = 1:4
        y = mean(bandPower(:, areaChannels.(areaNames{a}), b), 2);
        tbl = table(y, genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
        lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        tMapA(b, a) = lme.Coefficients.tStat(row); pMapA(b, a) = lme.Coefficients.pValue(row);
        estMapA(b, a) = lme.Coefficients.Estimate(row);
    end
end
p = pMapA(:); [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; qMapA = reshape(q, size(pMapA));
resCA = table(repmat(bandNames', 4, 1), repelem(string(areaNames'), nBands, 1), estMapA(:), tMapA(:), pMapA(:), qMapA(:), ...
    'VariableNames', {'band','area','estimate_Het_minus_WT','tStat','p','q_FDR'});
writetable(resCA, fullfile(dirResults, 'Fig5c_bandpower_perarea_LMEM.csv'));
fprintf('Band x area cells with q < 0.05: %d of %d\n', sum(qMapA(:) < 0.05), numel(qMapA));
disp(resCA(resCA.q_FDR < 0.05, :));

% ---- 6. LMEM: aperiodic slope and offset per area (panel d) --------------
resD = table('Size', [12 8], 'VariableTypes', {'string','string','double','double','double','double','double','double'}, ...
    'VariableNames', {'measure','area','estimate_Het_minus_WT','CI_low','CI_high','tStat','p','q_FDR'});
apSlopeArea  = nan(nSess, 4); apOffsetArea = nan(nSess, 4); apLevel55Area = nan(nSess, 4);
r = 0;
for a = 1:4
    chs = areaChannels.(areaNames{a});
    apSlopeArea(:, a)  = mean(apSlope(:, chs), 2);
    apLevel55Area(:, a) = mean(apLevel55(:, chs), 2);
    apOffsetArea(:, a) = mean(apOffset(:, chs), 2);
    for m = 1:3
        if m == 1, y = apSlopeArea(:, a); nm = "slope"; elseif m == 2, y = apOffsetArea(:, a); nm = "offset";
        else, y = apLevel55Area(:, a); nm = "level55"; end
        tbl = table(y, genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
        lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        r = r + 1;
        resD.measure(r) = nm; resD.area(r) = areaNames{a};
        resD.estimate_Het_minus_WT(r) = lme.Coefficients.Estimate(row);
        resD.CI_low(r) = lme.Coefficients.Lower(row); resD.CI_high(r) = lme.Coefficients.Upper(row);
        resD.tStat(r) = lme.Coefficients.tStat(row); resD.p(r) = lme.Coefficients.pValue(row);
    end
end
% FDR families: the slope and the 55 Hz level, which are drawn (panels d, e),
% form one family of 8; the offset, kept in the table for continuity, its own.
for fam = {["slope" "level55"], "offset"}
    sel = find(ismember(resD.measure, fam{1}));
    p = resD.p(sel); [pSorted, order] = sort(p); n = numel(p);
    q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; resD.q_FDR(sel) = q;
end
writetable(resD, fullfile(dirResults, 'Fig5d_aperiodic_LMEM.csv'));
disp(resD)

% Save the session-level measures for the machine-learning and summary figures
save(fullfile(dirDerived, 'basal_features.mat'), 'Tb', 'bandPower', 'bandPowerAvg', 'apSlope', 'apOffset', ...
    'apSlopeArea', 'apOffsetArea', 'apLevel55Area', 'bandNames', 'bandEdges', 'areaNames');

% ---- 7. Figure -----------------------------------------------------------
% 4 rows x 2 columns.  Panel a is the four area spectra as a 2 x 2 block
% (rows 1-2); b and c sit side by side on row 3, d and e on row 4, as before.
% The earlier 3 x 4 grid put the four spectra in a single row of narrow tiles,
% which left no width for a linear 1-100 Hz frequency axis.
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 20], 'Color', 'w');
tl = tiledlayout(fig, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) spectra per area: animal-level mean +/- SEM, drawn as ONE continuous
% trace from 1 to 100 Hz.
%
% Earlier versions blanked 52-68 Hz and drew two separate segments.  A broken
% curve reads as missing or removed data, which invites exactly the suspicion
% the gap was meant to avoid.  The display therefore uses the notch-filtered
% spectra (`filtered_*`), where 60 Hz line noise shows as a narrow downward
% dip -- visibly a filtered artefact rather than a hole.  Outside 55-65 Hz the
% filtered and unfiltered spectra are identical to within 0.001 log units, so
% nothing but the notch itself is affected.
%
% IMPORTANT: this substitution is for the panel a curves only.  Every
% statistic in this script (band power, the 1/f fit, panels b-e) continues to
% use the unfiltered `logPSD` with 55-65 Hz excluded, because the notch
% pushes power slightly negative inside the stop band.
logPSD_display = cat(1, B.filtered_WT, B.filtered_Het);
fDraw = faxis >= 1 & faxis <= 100;
% Tiles 1,2 (row 1) and 3,4 (row 2) give the 2 x 2 block: PFC SSC on top,
% AC VC beneath.
aTiles = [1 2 3 4];
for a = 1:4
    ax = nexttile(tl, aTiles(a)); hold(ax, 'on');
    chs = areaChannels.(areaNames{a});
    sessArea = squeeze(mean(logPSD_display(:, chs, :), 2));          % sessions x freq
    animArea = nan(nAnimals, numel(faxis));
    for k = 1:nAnimals, animArea(k, :) = mean(sessArea(animalIdx == k, :), 1); end
    hLine = gobjects(1, 2);
    for g = 1:2
        sel = animalGeno == genoNames{g};
        m = mean(animArea(sel, :), 1); se = std(animArea(sel, :), 0, 1) / sqrt(sum(sel));
        fill(ax, [faxis(fDraw) fliplr(faxis(fDraw))], ...
            [m(fDraw)+se(fDraw) fliplr(m(fDraw)-se(fDraw))], genoColors(g,:), ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none');
        hLine(g) = plot(ax, faxis(fDraw), m(fDraw), 'Color', genoColors(g,:), 'LineWidth', 1.2);
    end
    % Linear frequency axis.  A log axis compresses 30-100 Hz into the last
    % third of the width, which is where the genotype difference lives; on a
    % linear axis the gamma range gets the space it needs to be read.
    set(ax, 'XScale', 'linear', 'XLim', [1 100], 'XTick', 0:20:100, 'YLim', [-0.5 2.6]);
    title(ax, areaNames{a});
    % Only the bottom row of the 2 x 2 block carries the x label, and only the
    % left column the y label, so the four panels are not fringed with
    % repeated text.
    if a >= 3, xlabel(ax, 'Frequency (Hz)'); end
    if mod(a, 2) == 1, ylabel(ax, 'log_{10} power (\muV^2/Hz)'); end
    if a == 4, legend(ax, hLine, {'WT', 'Het'}, 'Location', 'northeast', 'Box', 'off'); end
    if a == 1, panelLetter(fig, ax, 'a'); end
    axA(a) = ax;                                        %#ok<SAGROW> % kept for the single-panel export
end

% (b) forest plot of the genotype effect on band power (all channels)
ax = nexttile(tl, 5); hold(ax, 'on');             % row 3, left
% 2026-12-19 meeting: same style as Fig. 2b -- bands on the x axis (delta
% left), estimate on the y axis, larger stars clear of the intervals.
xPos = 1:nBands;
errorbar(ax, xPos, resB.estimate_Het_minus_WT, resB.estimate_Het_minus_WT - resB.CI_low, resB.CI_high - resB.estimate_Het_minus_WT, ...
    'o', 'Color', colHet, 'MarkerFaceColor', colHet, 'LineWidth', 1.2, 'CapSize', 3);
yline(ax, 0, 'k:');
yRangeB = [min(resB.CI_low) max(resB.CI_high)]; ySpanB = max(yRangeB(2), 0) - yRangeB(1);
for b = 1:nBands
    if resB.q_FDR(b) < 0.001, star = '***'; elseif resB.q_FDR(b) < 0.01, star = '**'; elseif resB.q_FDR(b) < 0.05, star = '*'; else, star = ''; end
    text(ax, xPos(b), resB.CI_high(b) + 0.06 * ySpanB, star, 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Tag', 'star');
end
set(ax, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'XLim', [0.5 nBands+0.5], ...
    'YLim', [yRangeB(1) - 0.08 * ySpanB, max(yRangeB(2), 0) + 0.30 * ySpanB]);
ylabel(ax, 'Het - WT, log_{10} power (95% CI)'); title(ax, 'Band power, all channels');
panelLetter(fig, ax, 'b');
axB = ax;

% (c) band x channel map of the t statistic
ax = nexttile(tl, 6);                             % row 3, right
imagesc(ax, tMapA'); axis(ax, 'ij');         % bands on x (delta left), areas on y (PFC top), as Fig. 2c
% Blue-to-yellow colormap (parula), as for the other heatmaps of the article
% after the 2026-11-22 revision; symmetric limits keep t = 0 mid-scale.
colormap(ax, parula(256));
cl = max(abs(tMapA(:))); clim(ax, [-cl cl]); cb = colorbar(ax); cb.Label.String = 't (Het vs WT)';
set(ax, 'YTick', 1:4, 'YTickLabel', areaNames, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'TickLength', [0 0]);
hold(ax, 'on');
for b = 1:nBands, for a = 1:4
    % white star on the dark (blue) end of the colormap, black elsewhere
    if (tMapA(b, a) + cl) / (2 * cl) < 0.35, stCol = 'w'; else, stCol = 'k'; end
    if qMapA(b, a) < 0.05, text(ax, b, a + 0.12, '*', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold', 'Color', stCol, 'Tag', 'star'); end
end, end
title(ax, 'Genotype effect per area (* q_{FDR} < 0.05)');
panelLetter(fig, ax, 'c');
axC = ax;

% (d, e) slope and 55 Hz level per area as scatter + box plots, the same style
% as Fig. 3e, f (user's choice, 2026-12-05, replacing the Neuron-style bars):
% for each genotype the box spans the 25th-75th percentile of the animal
% means, the line inside it is the median, the whiskers reach the most
% extreme animal within 1.5 x IQR of the box (Tukey; 2026-12-05, replacing
% 5th-95th percentiles, which n = 5-13 animals cannot estimate),
% and every animal is a dot; WT blue, Het magenta.  Stars
% give the FDR-corrected LMEM result (* < 0.05, ** < 0.01, *** < 0.001).
% The statistics are unchanged: the LMEM on sessions above.
rng(1);                                         % reproducible horizontal jitter
measureNames = {'slope', 'level55'};
for m = 1:2
    ax = nexttile(tl, 6 + m); hold(ax, 'on');                    % row 4: tiles 7 and 8
    if m == 1, vals = apSlopeArea; ttl = '1/f slope (30-100 Hz)'; else, vals = apLevel55Area; ttl = '1/f level at 55 Hz'; end
    % animal means of every area, used for the dots and for the axis range
    amAll = nan(nAnimals, 4);
    for a = 1:4, amAll(:, a) = accumarray(animalIdx, vals(:, a), [nAnimals 1], @mean); end
    yR = max(amAll(:)) - min(amAll(:));
    for a = 1:4
        for g = 1:2
            xc = a + (g - 1.5) * 0.36;
            v = amAll(animalGeno == genoNames{g}, a);
            % Tukey box plot: quartiles, median, and whiskers to the most extreme
            % animal within 1.5 x IQR of the box (Krzywinski & Altman 2014)
            qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
            pc = [min(v(v >= qs(1) - 1.5*iq)), qs, max(v(v <= qs(3) + 1.5*iq))];
            col = genoColors(g, :); boxW = 0.26;
            % whiskers (Tukey, 1.5 x IQR) with short caps
            plot(ax, [xc xc], [pc(1) pc(2)], '-', 'Color', col, 'LineWidth', 0.8);
            plot(ax, [xc xc], [pc(4) pc(5)], '-', 'Color', col, 'LineWidth', 0.8);
            plot(ax, xc + boxW/4*[-1 1], [pc(1) pc(1)], '-', 'Color', col, 'LineWidth', 0.8);
            plot(ax, xc + boxW/4*[-1 1], [pc(5) pc(5)], '-', 'Color', col, 'LineWidth', 0.8);
            % box (25th-75th percentile) and median
            patch(ax, xc + boxW/2*[-1 1 1 -1], [pc(2) pc(2) pc(4) pc(4)], col, ...
                'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
            plot(ax, xc + boxW/2*[-1 1], [pc(3) pc(3)], '-', 'Color', col, 'LineWidth', 1.6);
            % one dot per animal, same opacity for every dot
            scatter(ax, xc + (rand(numel(v),1)-0.5)*boxW*0.8, v, 10, col, 'filled', 'MarkerFaceAlpha', 0.6);
        end
        rowD = strcmp(resD.area, areaNames{a}) & strcmp(resD.measure, measureNames{m});
        q = resD.q_FDR(rowD);
        if q < 0.05
            if q < 0.001, st = '***'; elseif q < 0.01, st = '**'; else, st = '*'; end
            text(ax, a, max(amAll(:, a)) + 0.05*yR, st, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
        end
    end
    ylim(ax, [min(amAll(:)) - 0.06*yR, max(amAll(:)) + 0.18*yR]);  % room for the stars
    yline(ax, 0, ':', 'Color', [0.6 0.6 0.6]);
    hL = [plot(ax, nan, nan, 's', 'Color', colWT, 'MarkerFaceColor', colWT, 'MarkerSize', 5), ...
          plot(ax, nan, nan, 's', 'Color', colHet, 'MarkerFaceColor', colHet, 'MarkerSize', 5)];
    legend(ax, hL, {'WT', 'Het'}, 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 7);
    set(ax, 'XTick', 1:4, 'XTickLabel', areaNames, 'XLim', [0.4 4.6], 'TickDir', 'out', 'Box', 'off'); title(ax, ttl);
    if m == 1, ylabel(ax, 'slope (log-log)'); else, ylabel(ax, 'level (log_{10} \muV^2/Hz)'); end
    panelLetter(fig, ax, char('c' + m));
    axDE(m) = ax;                                       %#ok<SAGROW>
end

% ---- 8. Export -----------------------------------------------------------
% Match the paper to the figure, otherwise -dpdf falls back to A4 and the
% artwork sits inside a wide band of white that \includegraphics then scales
% along with it (see the same fix in Fig3_ERSP_ITC.m).
% Never overwrite earlier figures: the whole-figure files and the single
% panels are first moved to Figures/FigS1/archive/<timestamp>/.
panelDir = fullfile(dirFigures, 'FigS1');
if ~exist(panelDir, 'dir'), mkdir(panelDir); end
oldFiles = [dir(fullfile(dirFigures, 'Fig5_basal_PSD.*')); dir(fullfile(panelDir, 'FigS1*.png')); dir(fullfile(panelDir, 'FigS1*.svg'))];
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
    mkdir(archiveDir);
    for k = 1:numel(oldFiles), movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir); end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end
figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), ...
         'PaperPosition', [0 0 figPos(3:4)]);
print(fig, fullfile(dirFigures, 'Fig5_basal_PSD.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'Fig5_basal_PSD.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'Fig5_basal_PSD.pdf'), '-dpdf');   % vector PDF for the LaTeX manuscript
fprintf('Figure 5 saved to %s\n', dirFigures);

% Every subplot on its own, as SVG and PNG.  2026-12-19: the same cell sizes,
% margins and text rules as Fig. 2 (Fig5pre_prestim_basal_PSD.m), so the two
% resting-state figures look alike; the 1/f panels d and e are no longer
% exported (1/f removed from the article on 2026-12-19).
% {axes, file name, cell [width height] cm, margins [left bottom right top] cm, keep y label, keep legend}
cellA = [4.575 3.4]; marginA = [0.95 0.75 0.30 0.40];
panelList = {axA(1), 'FigS1a1', cellA, marginA, true,  false; ...
             axA(2), 'FigS1a2', cellA, marginA, false, false; ...
             axA(3), 'FigS1a3', cellA, marginA, false, false; ...
             axA(4), 'FigS1a4', cellA, marginA, false, true; ...     % genotype key on the VC panel
             axB,    'FigS1b',  [8.00 4.6], [1.30 1.05 0.15 0.45], true,  false; ...
             axC,    'FigS1c',  [8.00 4.6], [0.85 1.05 1.05 0.45], false, false};
for k = 1:size(panelList, 1)
    ax = panelList{k, 1}; cellCm = panelList{k, 3}; mg = panelList{k, 4};
    objs = ax;
    if ~isempty(ax.Colorbar), objs = [objs ax.Colorbar]; end %#ok<AGROW>
    if ~isempty(ax.Legend) && panelList{k, 6}, objs = [objs ax.Legend]; end %#ok<AGROW>
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 cellCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    set(ax2, 'FontName', 'Arial', 'FontSize', 7, 'TitleFontSizeMultiplier', 1, 'LabelFontSizeMultiplier', 1);
    set(ax2, 'LineWidth', 0.5, 'TickDir', 'out', 'TickLength', [0.02 0.02]);
    hasWidth = findobj(ax2, '-property', 'LineWidth');
    hasWidth(hasWidth == ax2) = [];
    for h = 1:numel(hasWidth), hasWidth(h).LineWidth = 0.75 * hasWidth(h).LineWidth; end
    txt = findobj(ax2, 'Type', 'text');
    for t = 1:numel(txt)    % stars keep their larger size
        txt(t).FontName = 'Arial';
        if ~strcmp(txt(t).Tag, 'star'), txt(t).FontSize = min(txt(t).FontSize, 7); end
    end
    if startsWith(panelList{k, 2}, 'FigS1a')
        xlabel(ax2, 'Frequency (Hz)'); ylabel(ax2, 'log_{10} power (\muV^2/Hz)');
    end
    if ~panelList{k, 5}, ylabel(ax2, ''); end
    if strcmp(panelList{k, 2}, 'FigS1b')
        title(ax2, 'All channels'); ylabel(ax2, ['Het ' char(8722) ' WT (log_{10} power)']);
        set(ax2, 'XTickLabelRotation', 0);
    end
    if strcmp(panelList{k, 2}, 'FigS1c')
        title(ax2, 'Per area'); set(ax2, 'XTickLabelRotation', 0);
        ax2.Colorbar.Label.String = 't value';
    end
    set(ax2, 'Units', 'centimeters', 'Position', [mg(1) mg(2) cellCm(1)-mg(1)-mg(3) cellCm(2)-mg(2)-mg(4)]);
    lg = findobj(f2, 'Type', 'legend');
    set(lg, 'FontName', 'Arial', 'FontSize', 7, 'ItemTokenSize', [12 8]);
    cb2 = findobj(f2, 'Type', 'colorbar');
    if ~isempty(cb2)
        set(cb2, 'FontName', 'Arial', 'FontSize', 7, 'LineWidth', 0.5, 'Units', 'centimeters', ...
            'Position', [cellCm(1)-mg(3)+0.12, mg(2), 0.18, cellCm(2)-mg(2)-mg(4)]);
    end
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', cellCm, 'PaperPosition', [0 0 cellCm]);
    print(f2, fullfile(panelDir, [panelList{k, 2} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelDir, [panelList{k, 2} '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDir);

% ---- helper --------------------------------------------------------------
function panelLetter(fig, ax, letter)
% Place a bold panel letter just above and left of an axis.
%
% Axis-normalised placement (the old text(ax, -0.25, 1.08, ...)) breaks as
% soon as the layout changes: for the full-width panels b-e, x = -0.32 falls
% outside the figure and the letter was simply not drawn.  Anchoring to the
% axis position in figure coordinates keeps every letter a fixed distance
% from its panel whatever the tile geometry does.
drawnow;
pos = get(ax, 'Position');
% Sit the letter above the axis and slightly left of it.  Clamping at 0.005
% rather than 0 keeps a right-column letter from being pushed so far left
% that it lands on the neighbouring panel.
annotation(fig, 'textbox', ...
    [max(pos(1) - 0.055, 0.005), min(pos(2) + pos(4) + 0.012, 0.975), 0.04, 0.02], ...
    'String', letter, 'FontWeight', 'bold', 'FontSize', 11, ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'middle');
end

function s = qLabel(q)
% q value label for the dot plots; '0.000' carried no information.
if q < 0.001, s = 'q<0.001'; else, s = sprintf('q=%.2g', q); end
end
