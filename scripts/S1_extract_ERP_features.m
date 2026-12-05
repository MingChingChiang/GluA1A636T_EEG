% S1_extract_ERP_features.m
% -------------------------------------------------------------------------
% STEP 1 of the pipeline: read the big single-trial ERP files (one cell per
% session, each cell = 8 channels x trials x 8001 samples) and reduce them
% to the session-level measures that the figure scripts need.  This is the
% only script that touches the ~14 GB of raw ERP data; every later script
% loads the small derived files written here.
%
% For every session we compute
%   1. trial screening      (relative amplitude criterion, see below)
%   2. baseline-corrected trial average  -> ERP waveform, 8 x 8001
%   3. ERP components       (peak amplitude and latency inside fixed windows)
%   4. time-frequency       ERSP and ITC with EEGLAB's newtimef (Morlet wavelets)
%   5. cross-area connectivity  coherence, imaginary coherence and debiased
%                           wPLI between all 28 channel pairs, for the
%                           pre-stimulus ("ongoing") and post-stimulus windows
%
% Output: Results/derived/ERP_features_<genotype>_<AEP|VEP>.mat  (4 files)
%
% Dependency: EEGLAB (newtimef.m) for step 4 only.  See config_project.m.
% Runtime: roughly 10-30 min per dataset on a laptop (dominated by newtimef).
% The script skips datasets whose output file already exists, so it can be
% re-run after an interruption.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'session_table.mat'), 'T');    % from S0

if ~eeglabAvailable
    error(['EEGLAB (newtimef.m) was not found. Put an EEGLAB folder inside ' ...
           fullfile(projectRoot, 'toolboxes') ' or add it to the MATLAB path.']);
end

% ---- Analysis settings ---------------------------------------------------
baselineWin      = [-0.200 0];      % s, mean of this window is subtracted from every trial
screenWin        = [-0.5 1.0];      % s, window in which trial amplitude is checked
screenFactor     = 5;               % a trial is dropped when its peak-to-peak amplitude on any
                                    % channel exceeds screenFactor x the session median of that
                                    % channel.  A RELATIVE criterion is used on purpose: absolute
                                    % thresholds would remove many more WT than Het trials because
                                    % WT signals are larger overall, which would bias the comparison.
downFactor       = 4;               % 2000 Hz -> 500 Hz for time-frequency and connectivity
                                    % (signals were band-passed at 0.5-100 Hz, so simple decimation is safe)
fsDown           = fs / downFactor;
tfFreqRange      = [2 100];         % Hz
tfNFreqs         = 50;
tfCycles         = [3 0.5];         % Morlet wavelet, EEGLAB convention.  The second element is a
                                    % SCALING FACTOR, not a cycle count: with 0 < c(2) < 1 EEGLAB
                                    % rewrites the pair as [c(1), c(1)*fmax/fmin*(1-c(2))], which
                                    % here gives 3 cycles at 2 Hz rising linearly to 75 at 100 Hz
                                    % (EEGLAB prints "Using 3 cycles at lowest frequency to 75 at
                                    % highest").  The effective window is ~1.5 s at 2 Hz and still
                                    % ~0.75 s at 100 Hz, so the maps are strongly smoothed in time.
tfTimesOut       = 200;
tfBaseline       = [-1000 -200];    % ms, ERSP baseline (dB relative to this window)
connWinPre       = [-1.5 -0.1];     % s, ongoing activity before the stimulus
connWinPost      = [ 0.02 0.5];     % s, evoked/induced activity after the stimulus
connNfft         = 1024;            % zero-padded FFT length at 500 Hz -> 0.49 Hz resolution

% all 28 channel pairs
[pi1, pi2] = find(triu(ones(8), 1));
pairList = [pi1 pi2];                          % 28 x 2, channel indices
nPairs   = size(pairList, 1);
nBands   = size(bandEdges, 1);
connMetrics = {'coh','imcoh','wpli'};

% frequency axis of the FFT used for connectivity
fConn = (0:connNfft/2) * fsDown / connNfft;

% ---- Loop over the four datasets -----------------------------------------
datasets = {'WT','AEP'; 'Het','AEP'; 'WT','VEP'; 'Het','VEP'};

for d = 1:size(datasets, 1)
    genotype = datasets{d, 1};
    dataset  = datasets{d, 2};
    outFile  = fullfile(dirDerived, sprintf('ERP_features_%s_%s.mat', genotype, dataset));
    if exist(outFile, 'file')
        fprintf('%s exists, skipping.\n', outFile); continue
    end

    % sessions of this dataset, in cell order
    Tsub = T(strcmp(T.dataset, dataset) & strcmp(T.genotype, genotype), :);
    Tsub = sortrows(Tsub, 'cellIndex');
    nSess = height(Tsub);

    % component definitions for this stimulus type
    if strcmp(dataset, 'AEP'), comp = compAEP; else, comp = compVEP; end
    nComp = numel(comp);

    fprintf('\n==== %s %s : loading raw file (this takes a while) ====\n', genotype, dataset);
    tic
    rawVarName = sprintf('All_%s_%s', genotype, dataset);
    S = load(fullfile(dirRaw, 'ERP', [rawVarName '.mat']));
    C = S.(rawVarName); clear S
    fprintf('loaded in %.0f s\n', toc);
    assert(numel(C) == nSess, 'number of cells (%d) differs from session list (%d)', numel(C), nSess);

    % pre-allocate outputs (single precision to keep files small)
    erp        = zeros(nSess, 8, nSamples, 'single');
    nTrials    = zeros(nSess, 1);
    nRejected  = zeros(nSess, 1);
    nFlat      = zeros(nSess, 1);                       % trials dropped as flat / non-finite (subset of nRejected)
    trialP2P   = cell(nSess, 1);                       % per-trial peak-to-peak (8 x trials), for QC figure
    compAmp    = nan(nSess, 8, nComp);                 % microvolt
    compLat    = nan(nSess, 8, nComp);                 % ms
    ersp       = [];  itc = [];  tfTimes = [];  tfFreqs = [];   % sized after the first newtimef call
    conn       = nan(nSess, nPairs, nBands, 2, numel(connMetrics));   % windows: 1 = pre, 2 = post

    tBase   = tERP >= baselineWin(1) & tERP <= baselineWin(2);
    tScreen = tERP >= screenWin(1)   & tERP <= screenWin(2);
    tDown   = 1:downFactor:nSamples;                   % indices kept after decimation
    tERPdown = tERP(tDown);

    for s = 1:nSess
        tic
        X = double(C{s});                              % 8 x trials x 8001
        nTr = size(X, 2);

        % ---- 2a. trials with a non-finite value or a flat (constant) channel ----
        % Every VEP session contains one all-zero trial (trial 1).  It passes
        % the p2p screen below (p2p = 0) but carries no signal, so it is
        % dropped on all channels with one common mask, checked on the raw trial.
        nonFinite = squeeze(any(~isfinite(X), 3));                    % 8 x trials
        flatChan  = squeeze(max(X, [], 3) - min(X, [], 3)) == 0;      % 8 x trials
        badFlat   = any(nonFinite | flatChan, 1);

        % ---- 1. baseline correction (per trial, per channel) ----
        X = X - mean(X(:, :, tBase), 3);

        % ---- 2. trial screening ----
        p2p = squeeze(max(X(:, :, tScreen), [], 3) - min(X(:, :, tScreen), [], 3));   % 8 x trials
        thr = screenFactor * median(p2p, 2);           % 8 x 1
        badTrial = any(p2p > thr, 1) | badFlat;     % p2p screen OR flat/non-finite (2a)
        X = X(:, ~badTrial, :);
        assert(all(isfinite(X(:))) && ~any(squeeze(max(X, [], 3) - min(X, [], 3)) == 0, 'all'), ...
            'flat or non-finite trial left after screening (%s %s session %d)', genotype, dataset, s);
        nTrials(s)   = nTr;
        nRejected(s) = sum(badTrial);
        nFlat(s)     = sum(badFlat);
        trialP2P{s}  = single(p2p);

        % ---- 3. ERP average and components ----
        erpS = squeeze(mean(X, 2));                    % 8 x 8001
        erp(s, :, :) = single(erpS);
        for c = 1:nComp
            w = tERPms >= comp(c).win(1) & tERPms <= comp(c).win(2);
            seg = erpS(:, w) * comp(c).sign;           % flip sign so that the component is always a maximum
            [amp, idx] = max(seg, [], 2);
            tw = tERPms(w);
            compAmp(s, :, c) = amp * comp(c).sign;     % restore original sign
            compLat(s, :, c) = tw(idx);
        end

        % ---- 4. time-frequency (ERSP, ITC) with newtimef ----
        Xd = X(:, :, tDown);                           % 8 x trials x 2001 at 500 Hz
        nFrames = numel(tDown);
        for ch = 1:8
            dat = squeeze(Xd(ch, :, :))';              % frames x trials (what newtimef expects)
            [erspC, itcC, ~, timesC, freqsC] = newtimef(dat(:)', nFrames, [tERPdown(1) tERPdown(end)]*1000, fsDown, tfCycles, ...
                'freqs', tfFreqRange, 'nfreqs', tfNFreqs, 'timesout', tfTimesOut, ...
                'baseline', tfBaseline, 'padratio', 2, ...
                'plotersp', 'off', 'plotitc', 'off', 'plotphase', 'off', 'verbose', 'off');
            if isempty(ersp)
                tfTimes = timesC; tfFreqs = freqsC;
                ersp = zeros(nSess, 8, numel(freqsC), numel(timesC), 'single');
                itc  = zeros(nSess, 8, numel(freqsC), numel(timesC), 'single');
            end
            ersp(s, ch, :, :) = single(erspC);         % dB relative to baseline
            itc(s, ch, :, :)  = single(abs(itcC));     % inter-trial phase coherence, 0..1
        end

        % ---- 5. connectivity between all channel pairs ----
        for wIdx = 1:2
            if wIdx == 1, cw = connWinPre; else, cw = connWinPost; end
            keep = tERPdown >= cw(1) & tERPdown <= cw(2);
            seg  = Xd(:, :, keep);                     % 8 x trials x samples
            nKeep = sum(keep);
            win  = reshape(hamming(nKeep), 1, 1, []);
            seg  = seg - mean(seg, 3);                 % remove DC of each window
            F = fft(seg .* win, connNfft, 3);          % 8 x trials x nfft
            F = F(:, :, 1:connNfft/2 + 1);             % keep positive frequencies
            for p = 1:nPairs
                a = squeeze(F(pairList(p, 1), :, :));  % trials x freq
                b = squeeze(F(pairList(p, 2), :, :));
                Sab = a .* conj(b);                    % cross-spectrum per trial
                Saa = abs(a).^2;  Sbb = abs(b).^2;
                mSab = mean(Sab, 1); mSaa = mean(Saa, 1); mSbb = mean(Sbb, 1);
                coh   = abs(mSab).^2 ./ (mSaa .* mSbb);                 % magnitude-squared coherence
                imcoh = abs(imag(mSab ./ sqrt(mSaa .* mSbb)));          % |imaginary part of coherency|
                im    = imag(Sab);                                      % trials x freq
                % debiased weighted phase-lag index (Vinck et al. 2011)
                wpli  = (sum(im, 1).^2 - sum(im.^2, 1)) ./ (sum(abs(im), 1).^2 - sum(im.^2, 1));
                for b = 1:nBands
                    fb = fConn >= bandEdges(b, 1) & fConn < bandEdges(b, 2);
                    conn(s, p, b, wIdx, 1) = mean(coh(fb));
                    conn(s, p, b, wIdx, 2) = mean(imcoh(fb));
                    conn(s, p, b, wIdx, 3) = mean(wpli(fb));
                end
            end
        end

        fprintf('  session %2d/%d %-45s trials %3d, rejected %3d  (%.0f s)\n', ...
            s, nSess, Tsub.file{s}, nTr, nRejected(s), toc);
    end
    clear C X Xd

    sessionInfo = Tsub;
    compNames   = {comp.name};
    compWindows = vertcat(comp.win);
    save(outFile, 'sessionInfo', 'erp', 'tERP', 'nTrials', 'nRejected', 'nFlat', 'trialP2P', ...
        'compNames', 'compWindows', 'compAmp', 'compLat', ...
        'ersp', 'itc', 'tfTimes', 'tfFreqs', 'tfBaseline', ...
        'conn', 'pairList', 'connMetrics', 'connWinPre', 'connWinPost', 'bandNames', 'bandEdges', ...
        'baselineWin', 'screenWin', 'screenFactor', '-v7.3');
    fprintf('saved %s\n', outFile);
end
fprintf('\nS1 finished.\n');
