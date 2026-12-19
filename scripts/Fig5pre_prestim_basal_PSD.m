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
% Outputs: Figures/Fig2_prestim_basal_PSD.png/.svg/.pdf (manuscript v8 Fig. 2),
%          Figures/Fig2/Fig2a1-a4, b, c, d, e .svg/.png: every subplot on its
%          own for layout in Inkscape (2026-11-22 revision; the same-day
%          pre vs post panels d-f come from Fig5prepost_paired_PSD.m).
%          Earlier files of these panels are first moved to
%          Figures/Fig2/archive/<timestamp>/.
%          Results/Fig5pre_*.csv, Results/derived/prestim_PSD.mat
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
end
p = resBs.p_satterthwaite; [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; resBs.q_satterthwaite = q;
writetable(resBs, fullfile(dirResults, 'Fig5pre_b_smallsample_sensitivity.csv'));
disp(resBs)

% ---- 6. LMEM: band power per channel (panel c) ---------------------------
tMap = nan(nBands, 8); pMap = nan(nBands, 8); estMap = nan(nBands, 8);
for b = 1:nBands
    for ch = 1:8
        tbl = table(bandPower(:, ch, b), genotype, animal, 'VariableNames', {'y','genotype','animal'});
        lme = fitlme(tbl, modelFormula);
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        tMap(b, ch) = lme.Coefficients.tStat(row); pMap(b, ch) = lme.Coefficients.pValue(row);
        estMap(b, ch) = lme.Coefficients.Estimate(row);
    end
end
p = pMap(:); [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; qMap = reshape(q, size(pMap));
resC = table(repmat(bandNames', 8, 1), repelem(chanNames', nBands, 1), estMap(:), tMap(:), pMap(:), qMap(:), ...
    'VariableNames', {'band','channel','estimate_Het_minus_WT','tStat','p','q_FDR'});
writetable(resC, fullfile(dirResults, 'Fig5pre_c_bandpower_perchannel_LMEM.csv'));

% ---- Band power per AREA (panel c) -----------------------------------------
% The two hemispheres of an area are averaged (meeting item M9); the per-
% channel table above is kept for reference but no longer drawn.
tMapA = nan(nBands, 4); pMapA = nan(nBands, 4); estMapA = nan(nBands, 4);
for b = 1:nBands
    for a = 1:4
        y = mean(bandPower(:, areaChannels.(areaNames{a}), b), 2);
        tbl = table(y, genotype, animal, 'VariableNames', {'y','genotype','animal'});
        lme = fitlme(tbl, modelFormula);
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        tMapA(b, a) = lme.Coefficients.tStat(row); pMapA(b, a) = lme.Coefficients.pValue(row);
        estMapA(b, a) = lme.Coefficients.Estimate(row);
    end
end
p = pMapA(:); [pSorted, order] = sort(p); n = numel(p);
q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; qMapA = reshape(q, size(pMapA));
resCA = table(repmat(bandNames', 4, 1), repelem(string(areaNames'), nBands, 1), estMapA(:), tMapA(:), pMapA(:), qMapA(:), ...
    'VariableNames', {'band','area','estimate_Het_minus_WT','tStat','p','q_FDR'});
writetable(resCA, fullfile(dirResults, 'Fig5pre_c_bandpower_perarea_LMEM.csv'));
fprintf('Band x area cells with q < 0.05: %d of %d\n', sum(qMapA(:) < 0.05), numel(qMapA));
disp(resCA(resCA.q_FDR < 0.05, :));

% ---- 7. LMEM: aperiodic slope and offset per area (panels d, e) ----------
resD = table('Size', [12 8], 'VariableTypes', {'string','string','double','double','double','double','double','double'}, ...
    'VariableNames', {'measure','area','estimate_Het_minus_WT','CI_low','CI_high','tStat','p','q_FDR'});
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
    end
end
% FDR families: the slope and the 55 Hz level, which are drawn (panels d, e),
% form one family of 8; the offset, kept in the table for continuity, its own.
for fam = {["slope" "level55"], "offset"}
    sel = find(ismember(resD.measure, fam{1}));
    p = resD.p(sel); [pSorted, order] = sort(p); n = numel(p);
    q = pSorted .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(order) = q; resD.q_FDR(sel) = q;
end
writetable(resD, fullfile(dirResults, 'Fig5pre_d_aperiodic_LMEM.csv'));
disp(resD)

save(cacheFile, 'bandPower', 'bandPowerAvg', 'apSlope', 'apOffset', 'apSlopeArea', 'apOffsetArea', 'apLevel55Area', ...
    'animalList', 'animalGeno', '-append');

% ---- 8. Figure (same layout as Fig. 5) ------------------------------------
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 20], 'Color', 'w');
tl = tiledlayout(fig, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
fDraw = faxis >= 1 & faxis <= 100;
for a = 1:4
    ax = nexttile(tl, a); hold(ax, 'on');
    chs = areaChannels.(areaNames{a});
    sessArea = squeeze(mean(logPSD_notch(:, chs, :), 2));
    animArea = nan(nAnimals, numel(faxis));
    for k = 1:nAnimals, animArea(k, :) = mean(sessArea(animalIdx == k, :), 1); end
    hLine = gobjects(1, 2);
    for g = 1:2
        sel = animalGeno == genoNames{g};
        m = mean(animArea(sel, :), 1); se = std(animArea(sel, :), 0, 1) / sqrt(sum(sel));
        fill(ax, [faxis(fDraw) fliplr(faxis(fDraw))], [m(fDraw)+se(fDraw) fliplr(m(fDraw)-se(fDraw))], ...
            genoColors(g,:), 'FaceAlpha', 0.25, 'EdgeColor', 'none');
        hLine(g) = plot(ax, faxis(fDraw), m(fDraw), 'Color', genoColors(g,:), 'LineWidth', 1.2);
    end
    set(ax, 'XScale', 'linear', 'XLim', [1 100], 'XTick', 0:20:100, 'YLim', [-1 2.6]);
    title(ax, areaNames{a});
    if a >= 3, xlabel(ax, 'Frequency (Hz)'); end
    if mod(a, 2) == 1, ylabel(ax, 'log_{10} power (\muV^2/Hz)'); end
    if a == 4     % one genotype key, in the VC panel (2026-12-19 meeting: every WT/Het key sits on the VC panel)
        legend(ax, hLine, {sprintf('WT (n=%d)', sum(isWTanimal)), sprintf('Het (n=%d)', sum(isHetanimal))}, ...
            'Location', 'northeast', 'Box', 'off');
    end
    if a == 1, panelLetter(fig, ax, 'a'); end
    axA(a) = ax;                                        %#ok<SAGROW> % kept for the single-panel export
end

ax = nexttile(tl, 5); hold(ax, 'on');
% 2026-12-19 meeting: frequency bands on the x axis (delta left), the
% Het - WT estimate on the y axis.  Stars sit above the upper CI end with a
% clear gap (as the q values of panel e do), and the y range leaves room
% for them.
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

ax = nexttile(tl, 6);
imagesc(ax, tMapA'); axis(ax, 'ij');         % bands on x (delta left), areas on y (PFC top), 2026-12-19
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
title(ax, 'Genotype effect per area');   % star meaning (q_FDR < 0.05) goes in the caption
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
axDE = gobjects(1, 2);
for m = 1:2
    ax = nexttile(tl, 6 + m); hold(ax, 'on');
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
    axDE(m) = ax;
end
title(tl, 'Pre-stimulus resting state', 'FontWeight', 'bold', 'FontSize', 10);

% ---- 9. Export ------------------------------------------------------------
% Never overwrite earlier figures.  Figures/Fig2 is shared with
% Fig5prepost_paired_PSD.m (panels d-f), so only the files of THIS script's
% panels (a1-a4, b, c, d, e) and its whole-figure files are archived.
panelDir = fullfile(dirFigures, 'Fig2');
if ~exist(panelDir, 'dir'), mkdir(panelDir); end
% Layout grid of the assembled Fig. 2 (2026-12-12).  The figure is 18.3 cm
% wide (Nature Portfolio double column, 183 mm) and at most 17 cm tall.  Every
% panel is exported at exactly the size of its cell, and compose_figures.m
% places the cells side by side without any scaling, so 7 pt text stays 7 pt.
% Panels of one row share the cell height and the bottom/top margins, so their
% axes line up.  Panels d-f come from Fig5prepost_paired_PSD.m.
%   row 1: a1-a4   4 x 4.575 cm wide, 3.4 cm tall
%   row 2: b c d e 5.0 + 3.6 + 4.85 + 4.85 cm wide, 4.0 cm tall
%   (2026-12-19: b and c are now 8.0 x 4.6 cm each with the bands on the x
%   axis; d and e are gone; layout in Gemini_playground/compose_figure_NBD.py)
%   b and c share their band rows (same axes height, same y range), so c
%   shows no band names: they are read from b on the left.
% Columns: {axes, file name, cell [width height] cm,
%           axes margins [left bottom right top] cm, keep y label, keep legend}
cellA = [4.575 3.4]; marginA = [0.95 0.75 0.30 0.40];
% 2026-12-19: b and c have the bands on the x axis; the 1/f panels d and e
% are no longer exported (the 1/f analysis was removed from the article on
% 2026-12-19), but their earlier files are still archived below.
panelList = {axA(1), 'Fig2a1', cellA, marginA, true,  false; ...
             axA(2), 'Fig2a2', cellA, marginA, false, false; ...
             axA(3), 'Fig2a3', cellA, marginA, false, false; ...
             axA(4), 'Fig2a4', cellA, marginA, false, true; ...    % genotype key on the VC panel
             axB,     'Fig2b', [8.00 4.6], [1.30 1.05 0.15 0.45], true,  false; ...
             axC,     'Fig2c', [8.00 4.6], [0.85 1.05 1.05 0.45], false, false};
% (2026-12-19: Fig2d*, e and f now belong to Fig5prepost_paired_PSD.m, so
% this script no longer archives them)
oldFiles = dir(fullfile(dirFigures, 'Fig2_prestim_basal_PSD.*'));
for k = 1:size(panelList, 1)
    oldFiles = [oldFiles; dir(fullfile(panelDir, [panelList{k, 2} '.png'])); dir(fullfile(panelDir, [panelList{k, 2} '.svg']))]; %#ok<AGROW>
end
if ~isempty(oldFiles)
    archiveDir = fullfile(panelDir, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
    if ~exist(archiveDir, 'dir'), mkdir(archiveDir); end
    for k = 1:numel(oldFiles), movefile(fullfile(oldFiles(k).folder, oldFiles(k).name), archiveDir); end
    fprintf('%d earlier files moved to %s\n', numel(oldFiles), archiveDir);
end

figPos = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPos(3:4), 'PaperPosition', [0 0 figPos(3:4)]);
print(fig, fullfile(dirFigures, 'Fig2_prestim_basal_PSD.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'Fig2_prestim_basal_PSD.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'Fig2_prestim_basal_PSD.pdf'), '-dpdf');
fprintf('Figure saved to %s\n', dirFigures);

% Every subplot on its own, as SVG and PNG, at the size of its grid cell.
% Style rules for the journal (Nature Portfolio figure guide): Arial, all
% text 7 pt (allowed 5-7 pt), thin axes (0.5 pt) with outward ticks.  Panel
% letters (8 pt bold) are added by compose_figures.m.
for k = 1:size(panelList, 1)
    ax = panelList{k, 1}; cellCm = panelList{k, 3}; mg = panelList{k, 4};
    objs = ax;
    if ~isempty(ax.Colorbar), objs = [objs ax.Colorbar]; end %#ok<AGROW>
    if ~isempty(ax.Legend) && panelList{k, 6}, objs = [objs ax.Legend]; end %#ok<AGROW>
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 cellCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    % (1) one font and one size for every label, tick and title
    set(ax2, 'FontName', 'Arial', 'FontSize', 7, 'TitleFontSizeMultiplier', 1, 'LabelFontSizeMultiplier', 1);
    % (2) thin axis lines and outward ticks
    set(ax2, 'LineWidth', 0.5, 'TickDir', 'out', 'TickLength', [0.02 0.02]);
    % (3) data lines 25 % thinner, because the panel is printed smaller than
    %     before (spectra 1.2 -> 0.9 pt, box outlines 0.8 -> 0.6 pt, medians 1.6 -> 1.2 pt)
    hasWidth = findobj(ax2, '-property', 'LineWidth');
    hasWidth(hasWidth == ax2) = [];
    for h = 1:numel(hasWidth), hasWidth(h).LineWidth = 0.75 * hasWidth(h).LineWidth; end
    % (4) text drawn inside the axes (stars) no larger than 7 pt
    txt = findobj(ax2, 'Type', 'text');
    for t = 1:numel(txt)   % stars keep their larger size (2026-12-19 meeting: bigger stars)
        txt(t).FontName = 'Arial';
        if ~strcmp(txt(t).Tag, 'star'), txt(t).FontSize = min(txt(t).FontSize, 7); end
    end
    % (5) the spectra all get an x label; only the leftmost panel of a row keeps its y label
    if startsWith(panelList{k, 2}, 'Fig2a')
        xlabel(ax2, 'Frequency (Hz)'); ylabel(ax2, 'log_{10} power (\muV^2/Hz)');
    end
    if ~panelList{k, 5}, ylabel(ax2, ''); end
    % (6) shorter labels for the small panels; "95% CI" and the star code go in the caption
    %     b and c sit side by side, so their titles are short: b "All channels", c "Per area"
    if strcmp(panelList{k, 2}, 'Fig2b')
        title(ax2, 'All channels'); ylabel(ax2, ['Het ' char(8722) ' WT (log_{10} power)']);
        set(ax2, 'XTickLabelRotation', 0);
    end
    if strcmp(panelList{k, 2}, 'Fig2c')
        title(ax2, 'Per area'); set(ax2, 'XTickLabelRotation', 0);
        ax2.Colorbar.Label.String = 't value';
    end
    % (7) the axes box sits at fixed margins inside the cell
    set(ax2, 'Units', 'centimeters', 'Position', [mg(1) mg(2) cellCm(1)-mg(1)-mg(3) cellCm(2)-mg(2)-mg(4)]);
    lg = findobj(f2, 'Type', 'legend');
    set(lg, 'FontName', 'Arial', 'FontSize', 7, 'ItemTokenSize', [12 8]);
    cb2 = findobj(f2, 'Type', 'colorbar');
    if ~isempty(cb2)    % colorbar in the right margin, as tall as the axes
        set(cb2, 'FontName', 'Arial', 'FontSize', 7, 'LineWidth', 0.5, 'Units', 'centimeters', ...
            'Position', [cellCm(1)-mg(3)+0.12, mg(2), 0.18, cellCm(2)-mg(2)-mg(4)]);
    end
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', cellCm, 'PaperPosition', [0 0 cellCm]);
    print(f2, fullfile(panelDir, [panelList{k, 2} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelDir, [panelList{k, 2} '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDir);

% ---- helpers -------------------------------------------------------------
function Y = sosfilt_zero(sos, X)
% Zero-phase filtering of every column with a second-order-section filter.
Y = filtfilt(sos, 1, X);
end

function panelLetter(fig, ax, letter)
% Same helper as Fig5_basal_PSD.m: letter anchored to the axis position.
drawnow;
pos = get(ax, 'Position');
annotation(fig, 'textbox', ...
    [max(pos(1) - 0.055, 0.005), min(pos(2) + pos(4) + 0.012, 0.975), 0.04, 0.02], ...
    'String', letter, 'FontWeight', 'bold', 'FontSize', 11, ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
end

function s = qLabel(q)
% q value label for the dot plots; '0.000' carried no information.
if q < 0.001, s = 'q<0.001'; else, s = sprintf('q=%.2g', q); end
end
