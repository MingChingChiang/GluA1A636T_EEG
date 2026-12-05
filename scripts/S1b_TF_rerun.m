% S1b_TF_rerun.m
% -------------------------------------------------------------------------
% Time-frequency re-analysis with temporal resolution suited to the early
% analysis windows (auditory 0-80 ms, visual 0-140 ms).
%
% WHY: S1 used EEGLAB newtimef with cycles=[3 0.5], i.e. 3 cycles at 2 Hz
% rising to 75 cycles at 100 Hz.  In the gamma range that gives a temporal
% FWHM of ~0.28 s, so only ~25 % of the weight of a 0-80 ms window value
% comes from inside 0-80 ms (~37 % from before stimulus onset).
%
% RULE (fixed 2026-12-05, before any genotype contrast was computed with it):
% the temporal FWHM of every wavelet in the gamma range (31-100 Hz) must not
% exceed the shortest analysis window (80 ms).
%
% Morlet convention as EEGLAB dftfilt3: sigma_f = f/n, sigma_t = n/(2*pi*f),
% temporal FWHM = 2*sqrt(2*log(2))*sigma_t.  Cycles rise linearly with f.
%
% Trial screening: the p2p criterion of S1 (5 x session median per channel)
% PLUS rejection of any trial that contains a non-finite value or a flat
% channel (max == min), one common mask over all 8 channels.  Every VEP
% session contains one all-zero trial (trial 1); S1 does not remove it, so
% for VEP nKept here = S1 (nTrials - nRejected) - 1.  A zero trial makes the
% phase z./abs(z) = 0/0, i.e. NaN ITC everywhere (bug in the first v2 run).
%
% Variants (all computed from the same screened trials):
%   C15 (primary)     cycles 3 (2 Hz) -> 15 (100 Hz); temporal FWHM 79 ms at
%                     31 Hz, 56 ms at 100 Hz; spectral FWHM 11-16 Hz in gamma
%   C30 (sensitivity) cycles 3 -> 30, equivalent to EEGLAB [3 0.8];
%                     temporal FWHM 112-133 ms in gamma
%   The original [3 0.5] setting (3 -> 75) is kept in S1 output as the
%   second sensitivity setting.
% ERSP (dB) baseline: [-1000 -200] ms, as in S1.  ITC does not depend on it.
%
% Usage:  pilotN = 0 (all sessions) or e.g. 3 (first 3 sessions per dataset);
%         set  tfDatasets = {'WT','AEP'; ...}  before running to restrict.
% Output: Results/derived/TF_rerun_v2[_pilot]_<geno>_<AEP|VEP>.mat
% -------------------------------------------------------------------------
if ~exist('pilotN', 'var'), pilotN = 0; end
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'session_table.mat'), 'T');
if ~exist('tfDatasets', 'var')
    tfDatasets = {'WT','AEP'; 'Het','AEP'; 'WT','VEP'; 'Het','VEP'};
end

baselineWin  = [-0.200 0];
screenWin    = [-0.5 1.0];
screenFactor = 5;
downFactor   = 4;
fsD          = fs / downFactor;                  % 500 Hz
tD           = tERP(1:downFactor:nSamples);      % -2..2 s, 2001 pts
nT           = numel(tD);
freqs        = linspace(2, 100, 50);
variants     = struct('name', {'C15','C30'}, 'cycHi', {15, 30});   % C15 = primary
baselines    = {[-1.0 -0.2]};                    % s, same as S1
outKeep      = tD >= -0.5 & tD <= 0.8;           % saved window
outIdx       = find(outKeep); outIdx = outIdx(1:2:end);   % 250 Hz output
tOut         = tD(outIdx);
nfft         = 4096;  K = (nT-1)/2;              % K = 1000 samples
tk           = (-K:K) / fsD;

% kernels (frequency domain), per variant
Wf = cell(numel(variants), 1);
for v = 1:numel(variants)
    Wk = zeros(numel(freqs), nfft);
    for fi = 1:numel(freqs)
        f = freqs(fi);
        n = 3 + (variants(v).cycHi - 3) * (f - 2) / 98;
        sg = n / (2*pi*f);
        w = exp(2i*pi*f*tk) .* exp(-tk.^2 / (2*sg^2));
        w = w / sum(abs(w));                      % unit-amplitude normalisation
        Wk(fi, :) = fft(w, nfft);
    end
    Wf{v} = Wk;
end

tBase   = tERP >= baselineWin(1) & tERP <= baselineWin(2);
tScreen = tERP >= screenWin(1)   & tERP <= screenWin(2);
tDown   = 1:downFactor:nSamples;

for d = 1:size(tfDatasets, 1)
    genotype = tfDatasets{d, 1};  dataset = tfDatasets{d, 2};
    tag = ''; if pilotN > 0, tag = '_pilot'; end
    outFile = fullfile(dirDerived, sprintf('TF_rerun_v2%s_%s_%s.mat', tag, genotype, dataset));
    if exist(outFile, 'file'), fprintf('%s exists, skipping\n', outFile); continue; end
    Tsub = sortrows(T(strcmp(T.dataset, dataset) & strcmp(T.genotype, genotype), :), 'cellIndex');
    nSess = height(Tsub);
    nRun = nSess; if pilotN > 0, nRun = min(pilotN, nSess); end

    fprintf('\n==== %s %s: loading ====\n', genotype, dataset); tic
    rawVarName = sprintf('All_%s_%s', genotype, dataset);
    if pilotN > 0
        mf = matfile(fullfile(dirRaw, 'ERP', [rawVarName '.mat']));
        C = mf.(rawVarName)(1, 1:nRun);            % partial load not supported for cells -> falls back below
    else
        S = load(fullfile(dirRaw, 'ERP', [rawVarName '.mat'])); C = S.(rawVarName); clear S
    end
    fprintf('loaded %.0f s\n', toc);
    assert(numel(C) >= nRun);

    nOut = numel(outIdx); nF = numel(freqs);
    itc  = zeros(nRun, 8, nF, nOut, numel(variants), 'single');
    ersp = zeros(nRun, 8, nF, nOut, numel(variants), numel(baselines), 'single');
    nKept = zeros(nRun, 1); nFlat = zeros(nRun, 1);

    for s = 1:nRun
        tic
        X = double(C{s});
        % non-finite values or a flat (constant) channel -> drop the trial
        % on all channels (common mask), checked on the raw trial
        nonFinite = squeeze(any(~isfinite(X), 3));                    % 8 x trials
        flatChan  = squeeze(max(X, [], 3) - min(X, [], 3)) == 0;      % 8 x trials
        badFlat   = any(nonFinite | flatChan, 1);
        X = X - mean(X(:, :, tBase), 3);
        % p2p screen exactly as S1 (median over all trials of the session)
        p2p = squeeze(max(X(:, :, tScreen), [], 3) - min(X(:, :, tScreen), [], 3));
        badP2P = any(p2p > screenFactor * median(p2p, 2), 1);
        bad = badFlat | badP2P;
        X = X(:, ~bad, tDown);                     % 8 x trials x 2001
        nTr = size(X, 2); nKept(s) = nTr; nFlat(s) = sum(badFlat);
        assert(all(isfinite(X(:))), 'non-finite sample left after screening (session %d)', s);
        assert(~any(squeeze(max(X, [], 3) - min(X, [], 3)) == 0, 'all'), ...
            'flat channel left after screening (session %d)', s);
        for ch = 1:8
            dat = squeeze(X(ch, :, :));            % trials x 2001
            Fx = fft(dat, nfft, 2);
            for v = 1:numel(variants)
                for fi = 1:nF
                    z = ifft(Fx .* Wf{v}(fi, :), nfft, 2);
                    z = z(:, K+1 : K+nT);          % trials x 2001, centred
                    pw = mean(abs(z).^2, 1);       % mean power over trials
                    ph = mean(z ./ abs(z), 1);     % mean unit phasor
                    itc(s, ch, fi, :, v) = single(abs(ph(outIdx)));
                    for b = 1:numel(baselines)
                        bi = tD >= baselines{b}(1) & tD <= baselines{b}(2);
                        ersp(s, ch, fi, :, v, b) = single(10*log10(pw(outIdx) / mean(pw(bi))));
                    end
                end
            end
        end
        fprintf('  %s %s %2d/%d  trials %d (flat/non-finite removed %d)  %.0f s\n', genotype, dataset, s, nRun, nTr, nFlat(s), toc);
    end
    assert(~any(isnan(itc(:))) && ~any(isnan(ersp(:))), 'NaN in ITC or ERSP (%s %s)', genotype, dataset);
    sessionInfo = Tsub(1:nRun, :);
    vNames = {variants.name};
    save(outFile, 'sessionInfo', 'itc', 'ersp', 'freqs', 'tOut', 'nKept', 'nFlat', 'vNames', 'baselines', '-v7.3');
    fprintf('saved %s\n', outFile);
    clear C X
end
fprintf('S1b finished.\n');
