% Fig5prepost_paired_PSD.m
% -------------------------------------------------------------------------
% Resting EEG spectra BEFORE (basal1) vs AFTER (basal2) the auditory and
% visual blocks, in the same animals, WT vs Het.
%
% Question: is the genotype difference of Fig. 5 (post-stimulation) already
% present before stimulation, and does stimulation change it?  In
% particular, the 1/f slope and offset differ between genotypes after
% stimulation (Fig. 5d, e) but not before (Fig5pre): is that a real change,
% or a by-product of different animals and different pre-processing?
%
% Analysis A (primary): same-day pairs, identical pipeline.
%   Both basal1 and basal2 are read from the Open Ephys raw files and go
%   through exactly the same steps as Fig5pre_prestim_basal_PSD.m (0.5 Hz
%   high-pass, 2-s Hamming epochs with 50 % overlap, Welch at 0.2 Hz,
%   automatic epoch rejection).  A pair = one animal-day with a qualifying
%   basal1 in Pre-Stim_Basal/{WT,Het} and its basal2 in
%   Pre-Stim_Basal/Cohort3 recorded ~38 min later on the same day.
%   Model:  y ~ genotype * block + (1|animal) + (1|day)
% Analysis B (secondary): all 41 basal1 sessions vs the post-stimulation
%   spectra of Fig. 5 (Basal_PSD.mat: ICA-cleaned, manually inspected) for
%   the same animals.  Pre-processing differs between blocks, so the block
%   effect is not interpretable here; only the genotype effect inside each
%   block and its change are.   Model: y ~ genotype * block + (1|animal)
%
% Aperiodic parameters: straight-line fit of log10 power vs log10 f over
%   30-100 Hz (55-65 Hz excluded), as in Fig. 5.  Besides slope and offset
%   (the intercept at f = 1 Hz, i.e. extrapolated far outside the fit range)
%   we report the LEVEL of the fitted line at the centre of the fit range,
%   fc = sqrt(30*100) = 54.8 Hz:  level = offset + slope * log10(fc).
%   The offset is therefore  offset = level - 1.74 * slope,  so a flatter
%   (less negative) slope lowers the offset even when the power inside
%   30-100 Hz is unchanged.  The level is the slope-independent measure.
%
% Contrasts reported for each measure (Satterthwaite df, 95 % CI):
%   G_pre  = Het - WT before stimulation
%   G_post = Het - WT after stimulation
%   GxB    = G_post - G_pre (does the genotype difference change?)
%   B_WT, B_Het = post - pre within each genotype (analysis A only)
%   BH-FDR across the 6 bands, and across the 12 area x aperiodic cells,
%   separately for each contrast.
%
% Every contrast row also carries its t value (estimate / SE, tested on the
% Satterthwaite df given in the table) and the animals and sessions per
% genotype and block, as the journal asks (2026-12-19).
%
% Outputs: Results/Fig5prepost_*.csv, Results/derived/poststim_raw_PSD.mat,
%          Results/derived/plotdata_Fig2def.mat (what the plot script draws).
%
% STATISTICS AND PLOTTING ARE SEPARATE SCRIPTS (2026-12-19).  This script
% computes every number; Fig5prepost_paired_PSD_plot.m draws Fig. 2 d-f
% (analysis A) from the saved results in seconds.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

dirPre    = fullfile(dirRaw, 'Pre-Stim_Basal');
preCache  = fullfile(dirDerived, 'prestim_PSD.mat');
postCache = fullfile(dirDerived, 'poststim_raw_PSD.mat');
assert(oeLoaderAvailable, 'Open Ephys analysis-tools not found, see config_project.m');
assert(exist(preCache, 'file') > 0, 'run Fig5pre_prestim_basal_PSD.m first');
PRE = load(preCache);

nBands = size(bandEdges, 1);
fc = sqrt(30 * 100);                                  % centre of the 1/f fit range (Hz)
apNames = {'slope', 'offset', 'level55'};
apLabels = {'1/f slope', '1/f offset (at 1 Hz)', sprintf('1/f level at %.0f Hz', fc)};

% ---- 1. Same-day pairs ---------------------------------------------------
opts = detectImportOptions(fullfile(dirPre, 'PreStim_Basal_crosscheck.csv'), 'Delimiter', ',');
opts = setvartype(opts, opts.VariableNames, 'string');            % keep "095", dates as text
X = readtable(fullfile(dirPre, 'PreStim_Basal_crosscheck.csv'), opts);
dayKey = X.animal + "_" + extractBefore(X.start, 11);
isPre  = X.status == "PASS";
isPost = startsWith(X.folder, "Cohort3") & X.type == "basal2";
[tf, loc] = ismember(dayKey(isPost), dayKey(isPre));
postRows = find(isPost); postRows = postRows(tf);
preRows  = find(isPre);  preRows  = preRows(loc(tf));
nPairs = numel(postRows);
pairPreName  = extractAfter(X.moved_to(preRows), "/");          % e.g. Het095_4_..._basal1
pairPostDir  = fullfile(dirPre, X.folder(postRows));
pairGeno     = X.genotype(preRows);
pairAnimal   = pairGeno + X.animal(preRows);
pairDay      = dayKey(preRows);
fprintf('%d same-day pairs: %d WT, %d Het; animals %s\n', nPairs, sum(pairGeno == "WT"), sum(pairGeno == "Het"), ...
    strjoin(unique(pairAnimal, 'stable'), ' '));
[~, preIdxInCache] = ismember(pairPreName, PRE.sessName);
assert(all(preIdxInCache > 0), 'pre session missing from the pre-stimulus cache');

% ---- 2. Post-stimulation raw spectra, same pipeline as the pre block -----
if exist(postCache, 'file')
    Q = load(postCache);
    assert(isequal(Q.postDir, pairPostDir), 'pair list changed - delete %s', postCache);
else
    Q.postDir = pairPostDir;
    Q.logPSD = nan(nPairs, 8, numel(PRE.faxis)); Q.logPSD_notch = Q.logPSD;
    Q.fracRejected = nan(nPairs, 1);
    for k = 1:nPairs
        [Q.logPSD(k, :, :), Q.logPSD_notch(k, :, :), Q.fracRejected(k)] = ...
            sessionPSD(pairPostDir(k), PRE.oeChannels, PRE.madK, PRE.nfft, PRE.faxis);
        fprintf('  %-45s %4.1f %% epochs rejected\n', X.folder(postRows(k)), 100 * Q.fracRejected(k));
    end
    save(postCache, '-struct', 'Q');
end
fracPre = PRE.qc.fracRejected(preIdxInCache);
fprintf('Rejected epochs, median: pre %.1f %%, post %.1f %%\n', 100*median(fracPre), 100*median(Q.fracRejected));

% ---- 3. Analysis A: long table (pair x block) ---------------------------
faxis = PRE.faxis;
LA = cat(1, PRE.logPSD(preIdxInCache, :, :), Q.logPSD);            % 2*nPairs x 8 x f
LA_display = cat(1, PRE.logPSD_notch(preIdxInCache, :, :), Q.logPSD_notch);
TA = table([pairGeno; pairGeno], [pairAnimal; pairAnimal], [pairDay; pairDay], ...
    [repmat("pre", nPairs, 1); repmat("post", nPairs, 1)], 'VariableNames', {'genotype','animal','day','block'});
TA = prepTable(TA);
[bpA, apA] = spectralMeasures(LA, faxis, bandEdges, areaChannels, areaNames, fc);
resA = runContrasts(TA, bpA, apA, 'y ~ genotype*block + (1|animal) + (1|day)', true, bandNames, areaNames, apNames);
% Sample size of analysis A (journal requirement, 2026-12-19): animals and
% sessions per genotype in each block, added to every row of the table.
resA.nAnimals_WT  = repmat(numel(unique(TA.animal(TA.genotype == 'WT'))),  height(resA), 1);
resA.nAnimals_Het = repmat(numel(unique(TA.animal(TA.genotype == 'Het'))), height(resA), 1);
resA.nSessionsPre_WT   = repmat(sum(TA.genotype == 'WT'  & TA.block == 'pre'),  height(resA), 1);
resA.nSessionsPre_Het  = repmat(sum(TA.genotype == 'Het' & TA.block == 'pre'),  height(resA), 1);
resA.nSessionsPost_WT  = repmat(sum(TA.genotype == 'WT'  & TA.block == 'post'), height(resA), 1);
resA.nSessionsPost_Het = repmat(sum(TA.genotype == 'Het' & TA.block == 'post'), height(resA), 1);
writetable(resA, fullfile(dirResults, 'Fig5prepost_A_paired_rawraw_contrasts.csv'));

% ---- 4. Analysis B: all pre sessions vs Fig. 5 post spectra --------------
B = load(fullfile(dirRaw, 'basal_PSD', 'Basal_PSD.mat')); B = B.Basal_PSD;
assert(max(abs(B.faxis(:)' - faxis)) < 1e-9, 'frequency axes differ');
postNames = string([{B.WT_sessions.name}, {B.Het_sessions.name}])';
postLog   = cat(1, B.WT_PSD, B.Het_PSD);
postLogD  = cat(1, B.filtered_WT, B.filtered_Het);
tok = regexp(postNames, '^(?:HetWT|Het|WT)(\d+)_', 'tokens', 'once');
postNum = string(cellfun(@(t) t{1}, tok, 'UniformOutput', false));
preNum  = regexprep(PRE.animalID, '^\D+', '');
keepPost = ismember(postNum, preNum);
[~, mapA] = ismember(postNum(keepPost), preNum);
preAnimalOfPost = PRE.animalID(mapA);                              % genotype-prefixed ID as in the pre table
preGeno  = regexprep(PRE.animalID, '\d', '');
LB = cat(1, PRE.logPSD, postLog(keepPost, :, :));
TB = table([preGeno; regexprep(preAnimalOfPost, '\d', '')], [PRE.animalID; preAnimalOfPost], ...
    [repmat("pre", numel(PRE.animalID), 1); repmat("post", sum(keepPost), 1)], 'VariableNames', {'genotype','animal','block'});
TB = prepTable(TB);
fprintf('Analysis B: %d pre sessions (%d animals), %d Fig. 5 post sessions (%d animals)\n', ...
    numel(PRE.animalID), numel(unique(PRE.animalID)), sum(keepPost), numel(unique(preAnimalOfPost)));
[bpB, apB] = spectralMeasures(LB, faxis, bandEdges, areaChannels, areaNames, fc);
resB = runContrasts(TB, bpB, apB, 'y ~ genotype*block + (1|animal)', false, bandNames, areaNames, apNames);
% Sample size of analysis B (journal requirement, 2026-12-19): animals and
% sessions per genotype in each block, added to every row of the table.
resB.nAnimals_WT  = repmat(numel(unique(TB.animal(TB.genotype == 'WT'))),  height(resB), 1);
resB.nAnimals_Het = repmat(numel(unique(TB.animal(TB.genotype == 'Het'))), height(resB), 1);
resB.nSessionsPre_WT   = repmat(sum(TB.genotype == 'WT'  & TB.block == 'pre'),  height(resB), 1);
resB.nSessionsPre_Het  = repmat(sum(TB.genotype == 'Het' & TB.block == 'pre'),  height(resB), 1);
resB.nSessionsPost_WT  = repmat(sum(TB.genotype == 'WT'  & TB.block == 'post'), height(resB), 1);
resB.nSessionsPost_Het = repmat(sum(TB.genotype == 'Het' & TB.block == 'post'), height(resB), 1);
writetable(resB, fullfile(dirResults, 'Fig5prepost_B_allpre_vs_Fig5post_contrasts.csv'));

% ---- 5. Fig. 5 itself, re-expressed with the level at 55 Hz ---------------
% Same data and model as Fig5_basal_PSD.m (all 25 animals, cohort term),
% to show how much of the published offset effect is the slope effect.
F5 = load(fullfile(dirDerived, 'basal_features.mat'));
g5 = categorical(F5.Tb.genotype, {'WT','Het'}); c5 = categorical(F5.Tb.cohort); a5 = categorical(F5.Tb.animal);
res5 = table('Size', [12 6], 'VariableTypes', {'string','string','double','double','double','double'}, ...
    'VariableNames', {'measure','area','estimate_Het_minus_WT','CI_low','CI_high','p'});
res5.tStat = nan(12, 1); res5.df = nan(12, 1);     % added 2026-12-19 (journal requirement)
r = 0;
for a = 1:4
    lev = F5.apOffsetArea(:, a) + F5.apSlopeArea(:, a) * log10(fc);
    vals = {F5.apSlopeArea(:, a), F5.apOffsetArea(:, a), lev};
    for m = 1:3
        lme = fitlme(table(vals{m}, g5, c5, a5, 'VariableNames', {'y','genotype','cohort','animal'}), 'y ~ genotype + cohort + (1|animal)');
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        r = r + 1;
        res5.measure(r) = apNames{m}; res5.area(r) = areaNames{a};
        res5.estimate_Het_minus_WT(r) = lme.Coefficients.Estimate(row);
        res5.CI_low(r) = lme.Coefficients.Lower(row); res5.CI_high(r) = lme.Coefficients.Upper(row);
        res5.p(r) = lme.Coefficients.pValue(row);
        res5.tStat(r) = lme.Coefficients.tStat(row); res5.df(r) = lme.Coefficients.DF(row);
    end
end
res5.nAnimals_WT   = repmat(numel(unique(a5(g5 == 'WT'))),  12, 1);
res5.nAnimals_Het  = repmat(numel(unique(a5(g5 == 'Het'))), 12, 1);
res5.nSessions_WT  = repmat(sum(g5 == 'WT'),  12, 1);
res5.nSessions_Het = repmat(sum(g5 == 'Het'), 12, 1);
writetable(res5, fullfile(dirResults, 'Fig5prepost_Fig5_level55_decomposition.csv'));
fprintf('\nFig. 5 (all animals), aperiodic genotype effects incl. level at %.0f Hz:\n', fc); disp(res5)

% ---- 6. Console summary ---------------------------------------------------
showC = {'G_pre','G_post','GxB','B_WT','B_Het'};
for analysis = 1:2
    if analysis == 1, R = resA; ttl = 'A: same-day pairs, raw-raw'; cs = showC; else, R = resB; ttl = 'B: all pre vs Fig. 5 post'; cs = showC(1:3); end
    fprintf('\n===== %s =====\n', ttl);
    for c = cs
        S = R(R.contrast == c{1}, :);
        fprintf('-- %s\n', c{1});
        disp(S(:, {'measure','area','estimate','CI_low','CI_high','p','q_FDR'}))
    end
end

% ---- 7. Save what the figure script needs --------------------------------
save(fullfile(dirDerived, 'plotdata_Fig2def.mat'), 'faxis', 'LA_display', 'TA', 'resA');
fprintf('\nStatistics written to Results/; now run Fig5prepost_paired_PSD_plot.m to draw Fig. 2 d-f.\n');

% =========================================================================
function T = prepTable(T)
% Categorical coding with WT and pre as reference levels.
T.genotype = categorical(T.genotype, {'WT','Het'});
T.block    = categorical(T.block, {'pre','post'});
T.animal   = categorical(T.animal);
if any(strcmp(T.Properties.VariableNames, 'day')), T.day = categorical(T.day); end
end

function [bp, ap] = spectralMeasures(L, faxis, bandEdges, areaChannels, areaNames, fc)
% Band power averaged over the 8 channels, and aperiodic fit per area.
nB = size(bandEdges, 1); n = size(L, 1);
bp = nan(n, nB);
for b = 1:nB
    fIn = faxis >= bandEdges(b,1) & faxis <= bandEdges(b,2);
    bp(:, b) = mean(log10(mean(10.^L(:, :, fIn), 3)), 2);
end
fitRange = faxis >= 30 & faxis <= 100 & ~(faxis > 55 & faxis < 65);
xFit = log10(faxis(fitRange))';
slope = nan(n, 8); offset = nan(n, 8);
for s = 1:n
    for ch = 1:8
        p = polyfit(xFit, squeeze(L(s, ch, fitRange)), 1);
        slope(s, ch) = p(1); offset(s, ch) = p(2);
    end
end
ap.slope = nan(n, 4); ap.offset = nan(n, 4);
for a = 1:4
    chs = areaChannels.(areaNames{a});
    ap.slope(:, a) = mean(slope(:, chs), 2);
    ap.offset(:, a) = mean(offset(:, chs), 2);
end
ap.level55 = ap.offset + ap.slope * log10(fc);
end

function res = runContrasts(T, bp, ap, formula, withBlock, bandNames, areaNames, apNames)
% Fit the genotype x block model for every measure and return the contrasts.
cNames = {'G_pre','G_post','GxB'};
if withBlock, cNames = [cNames, {'B_WT','B_Het'}]; end
rows = {};
for b = 1:numel(bandNames)
    rows = [rows; fitOne(T, bp(:, b), formula, cNames, "bandpower_" + bandNames{b}, "all")]; %#ok<AGROW>
end
for m = 1:numel(apNames)
    for a = 1:4
        rows = [rows; fitOne(T, ap.(apNames{m})(:, a), formula, cNames, string(apNames{m}), string(areaNames{a}))]; %#ok<AGROW>
    end
end
res = vertcat(rows{:});
% FDR inside each contrast: bands together, aperiodic cells together
res.q_FDR = nan(height(res), 1);
isBand = startsWith(res.measure, "bandpower_");
for c = cNames
    for fam = [true false]
        idx = find(res.contrast == c{1} & isBand == fam);
        p = res.p(idx); [pSorted, order] = sort(p); n = numel(p);
        q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q;
        res.q_FDR(idx) = q;
    end
end
% t = estimate / SE of the contrast (its square is the F that coefTest
% tests); kept after q_FDR so the earlier columns keep their order
res = movevars(res, 'tStat', 'After', 'q_FDR');
end

function rows = fitOne(T, y, formula, cNames, measure, area)
T.y = y;
lme = fitlme(T, formula);
nm = lme.Coefficients.Name;
e = @(name) double(strcmp(nm, name))';
H.G_pre  = e('genotype_Het');
H.GxB    = e('genotype_Het:block_post');
H.G_post = H.G_pre + H.GxB;
H.B_WT   = e('block_post');
H.B_Het  = H.B_WT + H.GxB;
rows = cell(numel(cNames), 1);
for c = 1:numel(cNames)
    h = H.(cNames{c});
    est = h * lme.fixedEffects;
    se  = sqrt(h * lme.CoefficientCovariance * h');
    [p, ~, ~, df] = coefTest(lme, h, 0, 'DFMethod', 'satterthwaite');
    tc = tinv(0.975, df);
    rows{c} = table(measure, area, string(cNames{c}), est, est - tc*se, est + tc*se, df, p, est / se, ...
        'VariableNames', {'measure','area','contrast','estimate','CI_low','CI_high','df','p','tStat'});
end
rows = vertcat(rows{:});
rows = {rows};
end

function [logP, logPn, fracRej] = sessionPSD(folder, oeChannels, madK, nfft, faxis)
% Identical to the computation in Fig5pre_prestim_basal_PSD.m.
fsRaw = 2000; epochLen = 2 * fsRaw; epochHop = epochLen / 2; edgeTrim = 5 * fsRaw;
notchQ = 100;                                      % same display notch as Fig5pre
[bz, bp, bk] = butter(4, 0.5 / (fsRaw/2), 'high'); sosHP = zp2sos(bz, bp, bk);
[bN, aN] = iirnotch(60 / (fsRaw/2), (60 / (fsRaw/2)) / notchQ);
win = hamming(epochLen); U = sum(win.^2);
faxisFull = (0:nfft/2) * fsRaw / nfft;
keepF = faxisFull <= 100;
assert(isequal(round(faxisFull(keepF), 6), round(faxis, 6)));
X = [];
for ch = 1:8
    x = load_open_ephys_data_faster(fullfile(folder, sprintf('100_CH%d.continuous', oeChannels(ch))));
    if isempty(X), X = zeros(8, numel(x)); end
    X(ch, :) = x(1:size(X, 2));
end
X = X(:, edgeTrim+1:end-edgeTrim)';
X = X - mean(X, 1);
Xbp = filtfilt(sosHP, 1, X);
Xnt = filtfilt(bN, aN, Xbp);
starts = 1:epochHop:(size(Xbp, 1) - epochLen + 1);
nEp = numel(starts);
peakAbs = zeros(nEp, 8);
for e = 1:nEp, peakAbs(e, :) = max(abs(Xbp(starts(e):starts(e)+epochLen-1, :)), [], 1); end
thr = median(peakAbs, 1) + madK * 1.4826 * mad(peakAbs, 1, 1);
good = all(peakAbs <= thr, 2);
P = zeros(numel(faxisFull), 8); Pn = P;
for e = find(good)'
    seg  = Xbp(starts(e):starts(e)+epochLen-1, :); seg  = (seg  - mean(seg, 1))  .* win;
    segN = Xnt(starts(e):starts(e)+epochLen-1, :); segN = (segN - mean(segN, 1)) .* win;
    F  = fft(seg, nfft);  P  = P  + abs(F(1:nfft/2+1, :)).^2;
    FN = fft(segN, nfft); Pn = Pn + abs(FN(1:nfft/2+1, :)).^2;
end
oneSided = @(Qm) [Qm(1, :); 2 * Qm(2:end-1, :); Qm(end, :)] / (fsRaw * U * sum(good));
P = oneSided(P); Pn = oneSided(Pn);
logP  = permute(log10(P(keepF, :)), [3 2 1]);
logPn = permute(log10(Pn(keepF, :)), [3 2 1]);
fracRej = mean(~good);
end
