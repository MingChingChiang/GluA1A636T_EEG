% Fig5pre_prestim_basal_PSD.m
% -------------------------------------------------------------------------
% PRE-STIMULUS resting-state (basal1) EEG power spectra, WT vs Het.
% Same analysis as Fig5_basal_PSD.m, applied to the basal block recorded
% BEFORE the auditory and visual blocks instead of the one recorded after.
%
% Data: Data/raw/Pre-Stim_Basal/{WT,Het}/<session>/100_CH*.continuous
%   Open Ephys raw (2 kHz, uV).  Only sessions that passed the cross-check
%   against Raw_Data_List.txt (basal1 starts before the AEP/VEP of the same
%   animal and day) were moved into the WT and Het folders; see
%   Data/raw/Pre-Stim_Basal/PreStim_Basal_crosscheck.csv.  The genotype is
%   taken from the folder, not the file name: WT098 and WT143 are Het
%   animals (Raw_Data_List.txt lists them as Het098 / Het143).
%
% Channels: only the 8 epidural electrodes.  Of the 32 headstage inputs,
%   CH10-15, CH18 and CH23 carry signal; the other 24 are unconnected
%   (std ~0.7-2 mV, a 60 Hz line spectrum and identical to each other).
%   Order as in the legacy basal scripts (code/legacy/basal_CW.m):
%   left PFC SSC AC VC, then right PFC SSC AC VC.
%
% Pre-processing (Methods, "Pre-processing", applied here from raw):
%   4th-order Butterworth HIGH-pass 0.5 Hz (zero phase), 2-s epochs with
%   50 % overlap, Hamming window, Welch PSD at 0.2 Hz (nfft 10000), averaged
%   over the clean epochs of each session and channel, stored as log10(uV^2/Hz).
%   Two versions as in Basal_PSD.mat: without notch (all statistics, 55-65 Hz
%   excluded) and with a 60 Hz notch (panel a display only).  The notch is
%   IIR with Q = 100 (-3 dB width 0.6 Hz): it leaves a shallow dip confined
%   to 58-62 Hz, like the filtered spectra of Fig. 5.  Q = 35 carved a
%   1.5-log-unit trough over 56-64 Hz; Q = 300 left a residual line peak.
%   No 100 Hz low-pass: applied zero-phase it attenuates 70-100 Hz (-0.6
%   log10 units at 100 Hz, 1/f slope -2.3 -> -3.1 on a test channel), whereas
%   the post-stimulation spectra in Basal_PSD.mat match the unfiltered raw
%   up to 100 Hz.  The analysis stops at 100 Hz, far below Nyquist (1 kHz).
%   DEVIATION from the post-stimulation data: the original ICA clean-up and
%   visual rejection were done by hand and were not logged, so they cannot
%   be repeated.  Here artefacts are removed by an automatic epoch rule
%   instead: an epoch is dropped if, on any channel, its peak absolute
%   amplitude exceeds median + 6 x MAD of that channel's epoch maxima.
%
% Statistics: identical to Fig. 5 except that every pre-stimulus session
%   comes from the 2021 cohort, so the cohort term is constant and dropped:
%       measure ~ genotype + (1 | animal)
%   BH-FDR inside each panel family, Hedges g on animal means.
%
% Validation: for every animal-day that also has a post-stimulation session
%   in Basal_PSD.mat, the 8 channel spectra of the two blocks are compared
%   to confirm that the channel order matches the one used in Fig. 5.
%
% Outputs: Results/Fig5pre_*.csv (statistics; every table carries t, its
%          degrees of freedom and the animals and sessions per genotype, as
%          the journal asks), Results/Fig5pre_sample_size.csv,
%          Results/derived/prestim_PSD.mat (spectra cache and session measures),
%          Results/derived/plotdata_Fig2abc.mat (what the plot script draws).
%
% STATISTICS AND PLOTTING ARE SEPARATE SCRIPTS (2026-12-19).  This script
% reads the raw data and computes every number; Fig5pre_prestim_basal_PSD_plot.m
% draws Fig. 2 a-c from the saved results in seconds.  (Fig. 2 d-f, the
% same-day pre vs post comparison, come from Fig5prepost_paired_PSD.m.)
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

dirPre   = fullfile(dirRaw, 'Pre-Stim_Basal');
cacheFile = fullfile(dirDerived, 'prestim_PSD.mat');
assert(oeLoaderAvailable, 'Open Ephys analysis-tools not found, see config_project.m');

oeChannels = [23 11 12 10 18 14 13 15];   % headstage input for chanNames{1:8}
fsRaw   = 2000;
epochLen = 2 * fsRaw;                     % 2-s epochs
epochHop = epochLen / 2;                  % 50 % overlap
nfft     = 10000;                         % 0.2 Hz resolution
edgeTrim = 5 * fsRaw;                     % drop 5 s at both ends (filter edges, plugging in)
madK     = 6;                             % artefact threshold, robust z units
notchQ   = 100;                           % 60 Hz display notch quality factor

% ---- 1. Session list -----------------------------------------------------
S = struct('genotype', {}, 'folder', {});
for g = 1:2
    dd = dir(fullfile(dirPre, genoNames{g}, '*_basal1'));
    dd = dd([dd.isdir]);
    for k = 1:numel(dd)
        S(end+1).genotype = genoNames{g}; %#ok<SAGROW>
        S(end).folder = fullfile(dd(k).folder, dd(k).name);
    end
end
nSess = numel(S);
sessName = strings(nSess, 1); animalID = strings(nSess, 1); sessDate = strings(nSess, 1);
for s = 1:nSess
    [~, nm] = fileparts(S(s).folder);
    tok = regexp(nm, '^(?:Het|WT)(\d+)_(\d+)_(\d{4}-\d{2}-\d{2})_', 'tokens', 'once');
    sessName(s) = nm;
    animalID(s) = string(S(s).genotype) + tok{1};      % genotype from the folder
    sessDate(s) = tok{3};
end
fprintf('%d pre-stimulus sessions: %d WT, %d Het\n', nSess, sum(strcmp({S.genotype}, 'WT')), sum(strcmp({S.genotype}, 'Het')));

% ---- 2. Read raw data and compute the PSD (cached) ------------------------
if exist(cacheFile, 'file')
    C = load(cacheFile);
    assert(isequal(C.sessName, sessName), 'session list changed - delete %s', cacheFile);
    logPSD = C.logPSD; logPSD_notch = C.logPSD_notch; logPSD_norej = C.logPSD_norej; faxis = C.faxis; qc = C.qc;
else
    [bz, bp, bk] = butter(4, 0.5 / (fsRaw/2), 'high');
    sosBP = zp2sos(bz, bp, bk);
    [bN, aN] = iirnotch(60 / (fsRaw/2), (60 / (fsRaw/2)) / notchQ);
    win = hamming(epochLen);
    U = sum(win.^2);
    faxisFull = (0:nfft/2) * fsRaw / nfft;
    keepF = faxisFull <= 100;
    faxis = faxisFull(keepF);
    logPSD       = nan(nSess, 8, numel(faxis));
    logPSD_notch = nan(nSess, 8, numel(faxis));
    logPSD_norej = nan(nSess, 8, numel(faxis));        % sensitivity: every epoch kept
    qc = table(sessName, strings(nSess,1), zeros(nSess,1), zeros(nSess,1), zeros(nSess,1), zeros(nSess,1), ...
        'VariableNames', {'session','genotype','duration_s','nEpochs','nRejected','fracRejected'});
    for s = 1:nSess
        X = [];
        for ch = 1:8
            x = load_open_ephys_data_faster(fullfile(S(s).folder, sprintf('100_CH%d.continuous', oeChannels(ch))));
            if isempty(X), X = zeros(8, numel(x)); end
            X(ch, :) = x(1:size(X, 2));
        end
        X = X(:, edgeTrim+1:end-edgeTrim)';                   % time x channel, uV
        X = X - mean(X, 1);
        Xbp = sosfilt_zero(sosBP, X);
        Xnt = filtfilt(bN, aN, Xbp);

        starts = 1:epochHop:(size(Xbp, 1) - epochLen + 1);
        nEp = numel(starts);
        peakAbs = zeros(nEp, 8);
        for e = 1:nEp, peakAbs(e, :) = max(abs(Xbp(starts(e):starts(e)+epochLen-1, :)), [], 1); end
        thr = median(peakAbs, 1) + madK * 1.4826 * mad(peakAbs, 1, 1);
        good = all(peakAbs <= thr, 2);

        P  = zeros(numel(faxisFull), 8); Pn = P; Pall = P;
        for e = 1:nEp
            seg = Xbp(starts(e):starts(e)+epochLen-1, :);  seg = (seg - mean(seg, 1)) .* win;
            F  = fft(seg, nfft);  F  = abs(F(1:nfft/2+1, :)).^2;
            Pall = Pall + F;
            if ~good(e), continue; end
            segN = Xnt(starts(e):starts(e)+epochLen-1, :); segN = (segN - mean(segN, 1)) .* win;
            FN = fft(segN, nfft); FN = abs(FN(1:nfft/2+1, :)).^2;
            P = P + F; Pn = Pn + FN;
        end
        oneSided = @(Q, nE) [Q(1, :); 2 * Q(2:end-1, :); Q(end, :)] / (fsRaw * U * nE);   % uV^2/Hz
        P = oneSided(P, sum(good)); Pn = oneSided(Pn, sum(good)); Pall = oneSided(Pall, nEp);
        logPSD(s, :, :)       = permute(log10(P(keepF, :)), [3 2 1]);
        logPSD_notch(s, :, :) = permute(log10(Pn(keepF, :)), [3 2 1]);
        logPSD_norej(s, :, :) = permute(log10(Pall(keepF, :)), [3 2 1]);

        qc.genotype(s) = S(s).genotype;
        qc.duration_s(s) = size(X, 1) / fsRaw;
        qc.nEpochs(s) = nEp; qc.nRejected(s) = sum(~good); qc.fracRejected(s) = mean(~good);
        fprintf('  %-40s %5.0f s  %3d/%3d epochs rejected\n', sessName(s), qc.duration_s(s), sum(~good), nEp);
    end
    save(cacheFile, 'sessName', 'animalID', 'sessDate', 'logPSD', 'logPSD_notch', 'logPSD_norej', 'faxis', 'qc', ...
        'oeChannels', 'madK', 'nfft');
end
writetable(qc, fullfile(dirResults, 'Fig5pre_QC_per_session.csv'));

% ---- 3. Channel-order check against the post-stimulation spectra ---------
% Band-power profile of every channel (6 bands) in the pre block vs the
% post block of the same animal-day.  If the channel order is the same,
% each pre channel is closest to the same post channel.
B = load(fullfile(dirRaw, 'basal_PSD', 'Basal_PSD.mat')); B = B.Basal_PSD;
postPSD   = cat(1, B.WT_PSD, B.Het_PSD);
postNames = string([{B.WT_sessions.name}, {B.Het_sessions.name}])';
postTok   = regexp(postNames, '^(?:HetWT|Het|WT)(\d+)_(?:D?\d+_)?(\d{4}-\d{2}-\d{2})_', 'tokens', 'once');
postKey   = cellfun(@(t) [t{1} '_' t{2}], postTok, 'UniformOutput', false);
preKey    = cellstr(regexprep(animalID, '^\D+', '') + "_" + sessDate);
[isPair, postIdx] = ismember(preKey, postKey);
nBands = size(bandEdges, 1);
bp = @(L, f) cell2mat(arrayfun(@(b) log10(mean(10.^L(:, f >= bandEdges(b,1) & f <= bandEdges(b,2)), 2)), 1:nBands, 'UniformOutput', false));
D = zeros(8, 8); levelDiff = nan(sum(isPair), 8);
pairList = find(isPair);
for k = 1:numel(pairList)
    s = pairList(k);
    Lpre  = bp(squeeze(logPSD(s, :, :)), faxis);                 % 8 x 6
    Lpost = bp(squeeze(postPSD(postIdx(s), :, :)), B.faxis);
    Lpre0 = Lpre - mean(Lpre, 1); Lpost0 = Lpost - mean(Lpost, 1); % between-channel pattern only
    D = D + pdist2(Lpre0, Lpost0);
    levelDiff(k, :) = mean(Lpre - Lpost, 2)';
end
D = D / numel(pairList);
[~, nearest] = min(D, [], 2);
fprintf('\nChannel-order check (%d animal-days with both blocks): nearest post channel for each pre channel\n', numel(pairList));
disp(table(chanNames', chanNames(nearest)', diag(D), min(D(~eye(8)))*ones(8,1), 'VariableNames', {'pre','nearest_post','dist_same','min_dist_other'}));
fprintf('Mean pre - post level (log10 units, all bands): %.3f (range over channels %.3f to %.3f)\n', ...
    mean(levelDiff(:)), min(mean(levelDiff, 1)), max(mean(levelDiff, 1)));
chk = table(chanNames', chanNames(nearest)', diag(D), mean(levelDiff, 1)', 'VariableNames', ...
    {'channel','nearest_post_channel','profile_distance_same','mean_level_pre_minus_post'});
writetable(chk, fullfile(dirResults, 'Fig5pre_channel_order_check.csv'));

% ---- 4. Band power and aperiodic (1/f) parameters --------------------------
genotype = categorical(cellstr(string({S.genotype}')), {'WT','Het'});
animal   = categorical(animalID);
bandPower = nan(nSess, 8, nBands);
for b = 1:nBands
    fIn = faxis >= bandEdges(b,1) & faxis <= bandEdges(b,2);
    bandPower(:, :, b) = log10(mean(10.^logPSD(:, :, fIn), 3));
end
fitRange = faxis >= 30 & faxis <= 100 & ~(faxis > 55 & faxis < 65);
xFit = log10(faxis(fitRange))';
apSlope = nan(nSess, 8); apOffset = nan(nSess, 8);
for s = 1:nSess
    for ch = 1:8
        p = polyfit(xFit, squeeze(logPSD(s, ch, fitRange)), 1);
        apSlope(s, ch) = p(1); apOffset(s, ch) = p(2);
    end
end
% Level of the fitted line at the centre of the fit range (~55 Hz, inside it),
% a measure of broadband aperiodic power that does not move with the slope;
% the offset (at 1 Hz) does: offset = level55 - log10(55) x slope.
fcLevel = sqrt(30 * 100);
apLevel55 = apOffset + apSlope * log10(fcLevel);

[animalList, ~, animalIdx] = unique(animalID, 'stable');
nAnimals = numel(animalList);
animalGeno = strings(nAnimals, 1);
for a = 1:nAnimals, animalGeno(a) = string(S(find(animalIdx == a, 1)).genotype); end
isWTanimal = animalGeno == "WT"; isHetanimal = animalGeno == "Het";
fprintf('\nAnimals: %d WT (%s), %d Het (%s)\n', sum(isWTanimal), strjoin(animalList(isWTanimal), ' '), ...
    sum(isHetanimal), strjoin(animalList(isHetanimal), ' '));

modelFormula = 'y ~ genotype + (1|animal)';

% Sample size, written into every statistics table below and summarised in
% Results/Fig5pre_sample_size.csv (number of sessions each animal contributed).
nAnimalsWT  = sum(isWTanimal);             nAnimalsHet  = sum(isHetanimal);
nSessionsWT = sum(genotype == 'WT');       nSessionsHet = sum(genotype == 'Het');
sessPerAnimal = accumarray(animalIdx, 1);
sampleSize = table(["WT"; "Het"], [nAnimalsWT; nAnimalsHet], [nSessionsWT; nSessionsHet], ...
    [min(sessPerAnimal(isWTanimal)); min(sessPerAnimal(isHetanimal))], ...
    [max(sessPerAnimal(isWTanimal)); max(sessPerAnimal(isHetanimal))], ...
    'VariableNames', {'genotype','nAnimals','nSessions','minSessionsPerAnimal','maxSessionsPerAnimal'});
writetable(sampleSize, fullfile(dirResults, 'Fig5pre_sample_size.csv'));
disp(sampleSize)

% ---- 5. LMEM: band power, all channels averaged (panel b) ----------------
bandPowerAvg = squeeze(mean(bandPower, 2));
resB = table('Size', [nBands 9], 'VariableTypes', {'string','double','double','double','double','double','double','double','double'}, ...
    'VariableNames', {'band','estimate_Het_minus_WT','CI_low','CI_high','tStat','df','p','q_FDR','hedges_g'});
for b = 1:nBands
    tbl = table(bandPowerAvg(:, b), genotype, animal, 'VariableNames', {'y','genotype','animal'});
    lme = fitlme(tbl, modelFormula);
    row = strcmp(lme.Coefficients.Name, 'genotype_Het');
    resB.band(b) = bandNames{b};
    resB.estimate_Het_minus_WT(b) = lme.Coefficients.Estimate(row);
    resB.CI_low(b) = lme.Coefficients.Lower(row); resB.CI_high(b) = lme.Coefficients.Upper(row);
    resB.tStat(b) = lme.Coefficients.tStat(row); resB.df(b) = lme.Coefficients.DF(row);
    resB.p(b) = lme.Coefficients.pValue(row);
    am = accumarray(animalIdx, bandPowerAvg(:, b), [nAnimals 1], @mean);
    x1 = am(isWTanimal); x2 = am(isHetanimal);
    sp = sqrt(((numel(x1)-1)*var(x1) + (numel(x2)-1)*var(x2)) / (numel(x1)+numel(x2)-2));
    J  = 1 - 3 / (4*(numel(x1)+numel(x2)) - 9);
    resB.hedges_g(b) = J * (mean(x2) - mean(x1)) / sp;
end
p = resB.p; [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; resB.q_FDR = q;
resB.nAnimals_WT  = repmat(nAnimalsWT,  height(resB), 1); resB.nAnimals_Het  = repmat(nAnimalsHet,  height(resB), 1);
resB.nSessions_WT = repmat(nSessionsWT, height(resB), 1); resB.nSessions_Het = repmat(nSessionsHet, height(resB), 1);
writetable(resB, fullfile(dirResults, 'Fig5pre_b_bandpower_allchannels_LMEM.csv'));
disp(resB)

% Small-sample check.  With 5 WT and 7 Het animals the default residual df
% (= sessions - 2) overstates the evidence.  Three animal-level views:
% Satterthwaite df, Welch t test on animal means, leave-one-animal-out.
resBs = table('Size', [nBands 7], 'VariableTypes', {'string','double','double','double','double','double','double'}, ...
    'VariableNames', {'band','df_satterthwaite','p_satterthwaite','q_satterthwaite','p_animal_welch','LOAO_est_min','LOAO_est_max'});
for b = 1:nBands
    tbl = table(bandPowerAvg(:, b), genotype, animal, 'VariableNames', {'y','genotype','animal'});
    lme = fitlme(tbl, modelFormula);
    H = double(strcmp(lme.Coefficients.Name, 'genotype_Het'))';
    [pS, ~, ~, dfS] = coefTest(lme, H, 0, 'DFMethod', 'satterthwaite');
    am = accumarray(animalIdx, bandPowerAvg(:, b), [nAnimals 1], @mean);
    [~, pW] = ttest2(am(isHetanimal), am(isWTanimal), 'Vartype', 'unequal');
    est = nan(nAnimals, 1);
    for k = 1:nAnimals
        lk = fitlme(tbl(animalIdx ~= k, :), modelFormula);
        est(k) = lk.Coefficients.Estimate(strcmp(lk.Coefficients.Name, 'genotype_Het'));
    end
    resBs.band(b) = bandNames{b}; resBs.df_satterthwaite(b) = dfS; resBs.p_satterthwaite(b) = pS;
    resBs.p_animal_welch(b) = pW; resBs.LOAO_est_min(b) = min(est); resBs.LOAO_est_max(b) = max(est);
end
% Same contrast without any epoch rejection (rejection removes more epochs
% in Het, so it must not be what creates the difference).
resBs.estimate_norej = nan(nBands, 1); resBs.p_satterthwaite_norej = nan(nBands, 1);
for b = 1:nBands
    fIn = faxis >= bandEdges(b,1) & faxis <= bandEdges(b,2);
    y = mean(log10(mean(10.^logPSD_norej(:, :, fIn), 3)), 2);
    lme = fitlme(table(y, genotype, animal, 'VariableNames', {'y','genotype','animal'}), modelFormula);
    H = double(strcmp(lme.Coefficients.Name, 'genotype_Het'))';
    resBs.estimate_norej(b) = H * lme.fixedEffects;
    resBs.p_satterthwaite_norej(b) = coefTest(lme, H, 0, 'DFMethod', 'satterthwaite');
    resBs.estimate_norej(b) = H * lme.fixedEffects;
    resBs.p_satterthwaite_norej(b) = coefTest(lme, H, 0, 'DFMethod', 'satterthwaite');
end
p = resBs.p_satterthwaite; [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; resBs.q_satterthwaite = q;
resBs.nAnimals_WT  = repmat(nAnimalsWT,  height(resBs), 1); resBs.nAnimals_Het  = repmat(nAnimalsHet,  height(resBs), 1);
resBs.nSessions_WT = repmat(nSessionsWT, height(resBs), 1); resBs.nSessions_Het = repmat(nSessionsHet, height(resBs), 1);
writetable(resBs, fullfile(dirResults, 'Fig5pre_b_smallsample_sensitivity.csv'));
disp(resBs)

% ---- 6. LMEM: band power per channel (panel c) ---------------------------
tMap = nan(nBands, 8); pMap = nan(nBands, 8); estMap = nan(nBands, 8);
tMap = nan(nBands, 8); pMap = nan(nBands, 8); estMap = nan(nBands, 8);
loMap = nan(nBands, 8); hiMap = nan(nBands, 8); dfMap = nan(nBands, 8);
for b = 1:nBands
    for ch = 1:8
        tbl = table(bandPower(:, ch, b), genotype, animal, 'VariableNames', {'y','genotype','animal'});
        lme = fitlme(tbl, modelFormula);
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        tMap(b, ch) = lme.Coefficients.tStat(row); pMap(b, ch) = lme.Coefficients.pValue(row);
        estMap(b, ch) = lme.Coefficients.Estimate(row);
        loMap(b, ch) = lme.Coefficients.Lower(row); hiMap(b, ch) = lme.Coefficients.Upper(row);
        dfMap(b, ch) = lme.Coefficients.DF(row);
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
writetable(resC, fullfile(dirResults, 'Fig5pre_c_bandpower_perchannel_LMEM.csv'));

% ---- Band power per AREA (panel c) -----------------------------------------
% The two hemispheres of an area are averaged (meeting item M9); the per-
% channel table above is kept for reference but no longer drawn.
tMapA = nan(nBands, 4); pMapA = nan(nBands, 4); estMapA = nan(nBands, 4);
loMapA = nan(nBands, 4); hiMapA = nan(nBands, 4); dfMapA = nan(nBands, 4);
for b = 1:nBands
    for a = 1:4
        y = mean(bandPower(:, areaChannels.(areaNames{a}), b), 2);
        tbl = table(y, genotype, animal, 'VariableNames', {'y','genotype','animal'});
        lme = fitlme(tbl, modelFormula);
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
writetable(resCA, fullfile(dirResults, 'Fig5pre_c_bandpower_perarea_LMEM.csv'));
fprintf('Band x area cells with q < 0.05: %d of %d\n', sum(qMapA(:) < 0.05), numel(qMapA));
disp(resCA(resCA.q_FDR < 0.05, :));

% ---- 7. LMEM: aperiodic slope and offset per area -------------------------
% (1/f analysis is no longer shown in the article (2026-12-19); the table is
% kept for reference.)
resD = table('Size', [12 9], 'VariableTypes', {'string','string','double','double','double','double','double','double','double'}, ...
    'VariableNames', {'measure','area','estimate_Het_minus_WT','CI_low','CI_high','tStat','p','q_FDR','df'});
apSlopeArea = nan(nSess, 4); apOffsetArea = nan(nSess, 4); apLevel55Area = nan(nSess, 4);
r = 0;
for a = 1:4
    chs = areaChannels.(areaNames{a});
    apSlopeArea(:, a) = mean(apSlope(:, chs), 2);
    apLevel55Area(:, a) = mean(apLevel55(:, chs), 2);
    apOffsetArea(:, a) = mean(apOffset(:, chs), 2);
    for m = 1:3
        if m == 1, y = apSlopeArea(:, a); nm = "slope"; elseif m == 2, y = apOffsetArea(:, a); nm = "offset";
        else, y = apLevel55Area(:, a); nm = "level55"; end
        tbl = table(y, genotype, animal, 'VariableNames', {'y','genotype','animal'});
        lme = fitlme(tbl, modelFormula);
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
writetable(resD, fullfile(dirResults, 'Fig5pre_d_aperiodic_LMEM.csv'));
disp(resD)

save(cacheFile, 'bandPower', 'bandPowerAvg', 'apSlope', 'apOffset', 'apSlopeArea', 'apOffsetArea', 'apLevel55Area', ...
    'animalList', 'animalGeno', '-append');

% ---- 8. Save what the figure script needs --------------------------------
save(fullfile(dirDerived, 'plotdata_Fig2abc.mat'), 'faxis', 'logPSD_notch', 'animalIdx', 'nAnimals', ...
    'animalGeno', 'isWTanimal', 'isHetanimal', 'resB', 'tMapA', 'qMapA');
fprintf('\nStatistics written to Results/; now run Fig5pre_prestim_basal_PSD_plot.m to draw Fig. 2 a-c.\n');

% ---- helper --------------------------------------------------------------
function Y = sosfilt_zero(sos, X)
% Zero-phase filtering of every column with a second-order-section filter.
Y = filtfilt(sos, 1, X);
end
