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
%%
% Outputs: Results/Fig5*.csv (statistics), Results/FigS1_sample_size.csv,
%          Results/derived/basal_features.mat (session-level measures),
%          Results/derived/plotdata_FigS1.mat (what Fig5_basal_PSD_plot.m draws).
%          After the 2026-11-22 revision this figure (all animals, post-
%          stimulation block) is Supplementary Fig. S1.
%
% STATISTICS AND PLOTTING ARE SEPARATE SCRIPTS (2026-12-19).  This script
% computes every number and writes the tables; Fig5_basal_PSD_plot.m draws
% the panels from the saved results.  Every statistics table carries, for
% the journal (Neurobiology of Disease), the t value, its degrees of freedom
% and the number of animals and sessions per genotype behind each test.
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

% Sample size, written into every statistics table below and summarised in
% Results/FigS1_sample_size.csv (number of sessions each animal contributed).
nAnimalsWT  = sum(isWTanimal);             nAnimalsHet  = sum(isHetanimal);
nSessionsWT = sum(genotype == 'WT');       nSessionsHet = sum(genotype == 'Het');
sessPerAnimal = accumarray(animalIdx, 1);
sampleSize = table(["WT"; "Het"], [nAnimalsWT; nAnimalsHet], [nSessionsWT; nSessionsHet], ...
    [min(sessPerAnimal(isWTanimal)); min(sessPerAnimal(isHetanimal))], ...
    [max(sessPerAnimal(isWTanimal)); max(sessPerAnimal(isHetanimal))], ...
    'VariableNames', {'genotype','nAnimals','nSessions','minSessionsPerAnimal','maxSessionsPerAnimal'});
writetable(sampleSize, fullfile(dirResults, 'FigS1_sample_size.csv'));
disp(sampleSize)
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
resB.nAnimals_WT  = repmat(nAnimalsWT,  height(resB), 1); resB.nAnimals_Het  = repmat(nAnimalsHet,  height(resB), 1);
resB.nSessions_WT = repmat(nSessionsWT, height(resB), 1); resB.nSessions_Het = repmat(nSessionsHet, height(resB), 1);
writetable(resB, fullfile(dirResults, 'Fig5b_bandpower_allchannels_LMEM.csv'));
disp(resB)

% ---- 5. LMEM: band power per channel (panel c) ---------------------------
tMap = nan(nBands, 8); pMap = nan(nBands, 8); estMap = nan(nBands, 8);
loMap = nan(nBands, 8); hiMap = nan(nBands, 8); dfMap = nan(nBands, 8);
for b = 1:nBands
    for ch = 1:8
        tbl = table(bandPower(:, ch, b), genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
        lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        tMap(b, ch)   = lme.Coefficients.tStat(row);
        pMap(b, ch)   = lme.Coefficients.pValue(row);
        estMap(b, ch) = lme.Coefficients.Estimate(row);
        loMap(b, ch)  = lme.Coefficients.Lower(row);
        hiMap(b, ch)  = lme.Coefficients.Upper(row);
        dfMap(b, ch)  = lme.Coefficients.DF(row);
    end
end
p = pMap(:); [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; qMap = reshape(q, size(pMap));
% the columns after q_FDR were added on 2026-12-19 (journal requirement)
resC = table(repmat(bandNames', 8, 1), repelem(chanNames', nBands, 1), estMap(:), tMap(:), pMap(:), qMap(:), ...
    loMap(:), hiMap(:), dfMap(:), ...
    'VariableNames', {'band','channel','estimate_Het_minus_WT','tStat','p','q_FDR','CI_low','CI_high','df'});
resC.nAnimals_WT  = repmat(nAnimalsWT,  height(resC), 1); resC.nAnimals_Het  = repmat(nAnimalsHet,  height(resC), 1);
resC.nSessions_WT = repmat(nSessionsWT, height(resC), 1); resC.nSessions_Het = repmat(nSessionsHet, height(resC), 1);
writetable(resC, fullfile(dirResults, 'Fig5c_bandpower_perchannel_LMEM.csv'));

% ---- Band power per AREA (panel c) -----------------------------------------
% The two hemispheres of an area are averaged (meeting item M9); the per-
% channel table above is kept for reference but no longer drawn.
tMapA = nan(nBands, 4); pMapA = nan(nBands, 4); estMapA = nan(nBands, 4);
loMapA = nan(nBands, 4); hiMapA = nan(nBands, 4); dfMapA = nan(nBands, 4);
for b = 1:nBands
    for a = 1:4
        y = mean(bandPower(:, areaChannels.(areaNames{a}), b), 2);
        tbl = table(y, genotype, cohort, animal, 'VariableNames', {'y','genotype','cohort','animal'});
        lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        tMapA(b, a) = lme.Coefficients.tStat(row); pMapA(b, a) = lme.Coefficients.pValue(row);
        estMapA(b, a) = lme.Coefficients.Estimate(row);
        loMapA(b, a) = lme.Coefficients.Lower(row); hiMapA(b, a) = lme.Coefficients.Upper(row);
        dfMapA(b, a) = lme.Coefficients.DF(row);
    end
end
p = pMapA(:); [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; qMapA = reshape(q, size(pMapA));
resCA = table(repmat(bandNames', 4, 1), repelem(string(areaNames'), nBands, 1), estMapA(:), tMapA(:), pMapA(:), qMapA(:), ...
    loMapA(:), hiMapA(:), dfMapA(:), ...
    'VariableNames', {'band','area','estimate_Het_minus_WT','tStat','p','q_FDR','CI_low','CI_high','df'});
resCA.nAnimals_WT  = repmat(nAnimalsWT,  height(resCA), 1); resCA.nAnimals_Het  = repmat(nAnimalsHet,  height(resCA), 1);
resCA.nSessions_WT = repmat(nSessionsWT, height(resCA), 1); resCA.nSessions_Het = repmat(nSessionsHet, height(resCA), 1);
writetable(resCA, fullfile(dirResults, 'Fig5c_bandpower_perarea_LMEM.csv'));
fprintf('Band x area cells with q < 0.05: %d of %d\n', sum(qMapA(:) < 0.05), numel(qMapA));
disp(resCA(resCA.q_FDR < 0.05, :));

% ---- 6. LMEM: aperiodic slope and offset per area (panel d) --------------
% (1/f analysis is no longer shown in the article (2026-12-19); the table is
% kept for reference.)
resD = table('Size', [12 9], 'VariableTypes', {'string','string','double','double','double','double','double','double','double'}, ...
    'VariableNames', {'measure','area','estimate_Het_minus_WT','CI_low','CI_high','tStat','p','q_FDR','df'});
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
        resD.df(r) = lme.Coefficients.DF(row);
    end
end
% FDR families: the slope and the 55 Hz level, which are drawn (panels d, e),
% form one family of 8; the offset, kept in the table for continuity, its own.
for fam = {["slope" "level55"], "offset"}
    sel = find(ismember(resD.measure, fam{1}));
    p = resD.p(sel); [pSorted, order] = sort(p); n = numel(p);
    q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; resD.q_FDR(sel) = q;
end
resD.nAnimals_WT  = repmat(nAnimalsWT,  height(resD), 1); resD.nAnimals_Het  = repmat(nAnimalsHet,  height(resD), 1);
resD.nSessions_WT = repmat(nSessionsWT, height(resD), 1); resD.nSessions_Het = repmat(nSessionsHet, height(resD), 1);
writetable(resD, fullfile(dirResults, 'Fig5d_aperiodic_LMEM.csv'));
disp(resD)

% Save the session-level measures for the machine-learning and summary figures
save(fullfile(dirDerived, 'basal_features.mat'), 'Tb', 'bandPower', 'bandPowerAvg', 'apSlope', 'apOffset', ...
    'apSlopeArea', 'apOffsetArea', 'apLevel55Area', 'bandNames', 'bandEdges', 'areaNames');

% ---- 7. Save what the figure script needs --------------------------------
% Panel a draws the notch-filtered spectra (see Fig5_basal_PSD_plot.m); the
% statistics above all use the unfiltered spectra with 55-65 Hz excluded.
logPSD_display = cat(1, B.filtered_WT, B.filtered_Het);
save(fullfile(dirDerived, 'plotdata_FigS1.mat'), 'faxis', 'logPSD_display', 'animalIdx', 'nAnimals', ...
    'animalGeno', 'resB', 'tMapA', 'qMapA');
fprintf('\nStatistics written to Results/; now run Fig5_basal_PSD_plot.m to draw Fig. S1.\n');
