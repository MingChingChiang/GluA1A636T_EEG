% S2_extract_connectivity_spectra.m
% -------------------------------------------------------------------------
% STEP 2 of the pipeline: recompute cross-channel connectivity, this time
% keeping the FULL FREQUENCY RESOLUTION instead of band averages.
%
% Why this script exists.  S1 already computed connectivity, but it stored
% only the average inside six fixed bands and two fixed time windows.  The
% cluster-based permutation test used by Fig5 needs the value at every
% frequency, because a "cluster" is a run of neighbouring frequencies that
% all show an effect in the same direction.  This script therefore reads the
% single trials once more and stores wPLI as a function of frequency.
%
% What is computed, per session and per channel pair:
%   wPLI(f)  = debiased weighted phase-lag index, 1 to 100 Hz
%   in the analysis window 0 to 500 ms after stimulus onset, which covers
%   the whole visual stimulus (the LED is on for 500 ms) and the complete
%   auditory response.
%   An inter-stimulus window (-1500 to -100 ms) is stored as well, so that the
%   ongoing (stimulus-free) state can be analysed with the same machinery.
%
% Output: Results/derived/conn_spectra_<genotype>_<AEP|VEP>.mat
%         wpli  : sessions x 28 pairs x nFreq x 2 windows
%                 (1 = between stimuli, 2 = evoked)
%         fAxis : frequency axis (Hz)
%
% Runtime: about 25 min in total (dominated by reading the 14 GB of trials).
% Existing output files are skipped, so the script can be re-run safely.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'session_table.mat'), 'T');

% ---- Analysis settings ---------------------------------------------------
baselineWin  = [-0.200 0];     % s, baseline subtracted from every trial
screenWin    = [-0.5 1.0];     % s, window used for the trial screening
screenFactor = 5;              % same relative criterion as in S1
downFactor   = 4;              % 2000 Hz -> 500 Hz
fsDown       = fs / downFactor;
connNfft     = 1024;           % zero padding -> 0.49 Hz frequency resolution
winPre       = [-1.5 -0.1];    % s, ongoing activity BEFORE the stimulus
winPost      = [ 0.0  0.5];    % s, the evoked window (0-500 ms, covers the LED)
% A late post-stimulus window (0.8-2.0 s) was tested and discarded.  With a 3 s
% ISI the pre-stimulus window already sits 1.0-2.8 s after the previous stimulus
% ended, so measured as time since the preceding offset the two windows overlap
% by 42 % and sample the same state.  The analysis confirmed it: the late window
% returned 5 (auditory) and 3 (visual) significant area-pair x band cells against
% 3 for the between-stimuli window, versus 13 for the evoked window.
winAll       = {winPre, winPost};
winNames     = {'between', 'evoked'};
freqRange    = [1 100];        % Hz, range kept in the output

% all 28 channel pairs, in the same order as in S1
[pi1, pi2] = find(triu(ones(8), 1));
pairList = [pi1 pi2];
nPairs = size(pairList, 1);

% frequency axis of the zero-padded FFT
fAxisFull = (0:connNfft/2) * fsDown / connNfft;
fKeep = fAxisFull >= freqRange(1) & fAxisFull <= freqRange(2);
fAxis = fAxisFull(fKeep);
nFreq = numel(fAxis);

tDown  = 1:downFactor:nSamples;         % sample indices kept after decimation
tERPdown = tERP(tDown);
tBase   = tERP >= baselineWin(1) & tERP <= baselineWin(2);
tScreen = tERP >= screenWin(1)   & tERP <= screenWin(2);

datasets = {'WT','AEP'; 'Het','AEP'; 'WT','VEP'; 'Het','VEP'};

for d = 1:size(datasets, 1)
    genotype = datasets{d, 1};
    dataset  = datasets{d, 2};
    outFile  = fullfile(dirDerived, sprintf('conn_spectra_%s_%s.mat', genotype, dataset));
    if exist(outFile, 'file')
        fprintf('%s exists, skipping.\n', outFile); continue
    end

    Tsub = T(strcmp(T.dataset, dataset) & strcmp(T.genotype, genotype), :);
    Tsub = sortrows(Tsub, 'cellIndex');
    nSess = height(Tsub);

    fprintf('\n==== %s %s : loading raw file ====\n', genotype, dataset);
    tic
    rawVarName = sprintf('All_%s_%s', genotype, dataset);
    S = load(fullfile(dirRaw, 'ERP', [rawVarName '.mat']));
    C = S.(rawVarName); clear S
    fprintf('loaded in %.0f s\n', toc);
    assert(numel(C) == nSess, 'cell count %d differs from session list %d', numel(C), nSess);

    wpli = nan(nSess, nPairs, nFreq, numel(winAll), 'single');

    for s = 1:nSess
        tic
        X = double(C{s});                       % 8 x trials x 8001

        % ---- baseline correction and trial screening (identical to S1) ----
        % flat / non-finite trials (e.g. the all-zero trial 1 of every VEP
        % session) are dropped on all channels, as in S1 step 2a
        nonFinite = squeeze(any(~isfinite(X), 3));
        flatChan  = squeeze(max(X, [], 3) - min(X, [], 3)) == 0;
        badFlat   = any(nonFinite | flatChan, 1);
        X = X - mean(X(:, :, tBase), 3);
        p2p = squeeze(max(X(:, :, tScreen), [], 3) - min(X(:, :, tScreen), [], 3));
        badTrial = any(p2p > screenFactor * median(p2p, 2), 1) | badFlat;
        X = X(:, ~badTrial, :);

        Xd = X(:, :, tDown);                    % 8 x trials x 2001 at 500 Hz

        % ---- connectivity in the three windows ----
        for wIdx = 1:numel(winAll)
            cw = winAll{wIdx};
            keep = tERPdown >= cw(1) & tERPdown <= cw(2);
            seg  = Xd(:, :, keep);
            nKeep = sum(keep);
            win   = reshape(hamming(nKeep), 1, 1, []);
            seg   = seg - mean(seg, 3);         % remove the DC of each window
            F = fft(seg .* win, connNfft, 3);
            F = F(:, :, 1:connNfft/2 + 1);
            F = F(:, :, fKeep);                 % keep 1-100 Hz only

            for p = 1:nPairs
                a = squeeze(F(pairList(p, 1), :, :));   % trials x freq
                b = squeeze(F(pairList(p, 2), :, :));
                im = imag(a .* conj(b));                % imaginary cross-spectrum
                % debiased weighted phase-lag index (Vinck et al. 2011):
                % the debiasing subtracts the sum of squares so that the
                % estimate is not inflated by a small number of trials.
                num = sum(im, 1).^2 - sum(im.^2, 1);
                den = sum(abs(im), 1).^2 - sum(im.^2, 1);
                wpli(s, p, :, wIdx) = single(num ./ den);
            end
        end

        fprintf('  session %2d/%d %-45s (%.0f s)\n', s, nSess, Tsub.file{s}, toc);
    end
    clear C X Xd

    sessionInfo = Tsub;
    save(outFile, 'sessionInfo', 'wpli', 'fAxis', 'pairList', 'winPre', 'winPost', ...
        'winAll', 'winNames', 'screenFactor', 'baselineWin', '-v7.3');
    fprintf('saved %s\n', outFile);
end
fprintf('\nS2 finished.\n');
