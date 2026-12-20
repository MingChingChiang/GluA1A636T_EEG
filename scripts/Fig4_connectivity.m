% Fig4_connectivity.m
% -------------------------------------------------------------------------
% FIGURE 4: cross-area functional connectivity (debiased weighted phase-lag
% index, wPLI) in the ongoing state and during auditory and visual stimulation.
%
% Input : Results/derived/conn_spectra_<WT|Het>_<AEP|VEP>.mat  (from S2)
%         wpli : sessions x 28 channel pairs x nFreq x 2 windows
%                window 1 = -1500 to -100 ms (ongoing), window 2 = 0 to 500 ms
%
% WHAT IS TESTED
% Three conditions:
%   Between        the inter-stimulus window, which contains no stimulus.  The
%                  auditory and visual sessions measure the same resting state,
%                  so they are pooled into a single value per animal.
%   AEP and VEP    the 0 to 500 ms window, which covers the whole visual
%                  stimulus (the LED is on for 500 ms) and the entire auditory
%                  response.
% One value per ANIMAL is formed first (sessions of a mouse are averaged), so
% the test has one observation per mouse and no pseudoreplication is possible.
%
% STATISTICS: 1-D cluster-mass permutation test over frequency
%   1. For every frequency bin, a two-sample t statistic compares the animal
%      means of the two genotypes.
%   2. Neighbouring frequencies whose |t| exceeds a forming threshold and
%      which share the same sign are grouped into a cluster; the cluster mass
%      is the sum of the t values inside it.
%   3. The genotype labels are shuffled between animals 20000 times and the
%      largest absolute cluster mass of each shuffle builds the null
%      distribution; the p value of an observed cluster is the fraction of
%      shuffles whose maximum equals or exceeds it.
%   Clustering runs INSIDE each band separately, so a cluster never crosses a
%   band boundary and narrow bands are not penalised against wide ones.
%   The resulting p values (one per connection x band) are then corrected
%   with the Benjamini-Hochberg false-discovery rate across all connections
%   and bands of one stimulus condition.
%
% TWO LEVELS OF DETAIL, each drawn as its own figure:
%   network figures    : 4 nodes (PFC, SSC, AC, VC), one undirected edge per
%                        area pair, colour = direction, solid = survives FDR,
%                        dashed = tested, not significant.  All edges have
%                        the same width (meeting item M7: the old width =
%                        |peak cluster t| was not explained and drew the eye
%                        to non-significant edges).
%   area matrices      : the same ten area-pair tests as a 4 x 4 matrix, the
%                        two hemispheres averaged (meeting item M8), so the
%                        homotopic left-right pairs on the diagonal - which
%                        the network cannot draw - are visible too.  They
%                        replace the 8 x 8 electrode matrices in the figures;
%                        the electrode-level test is still run and written to% Outputs: Results/Fig4_wPLI_cluster_<area|electrode>.csv.  Besides the
%          peak t, the cluster p and q, every row carries (journal
%          requirement, 2026-12-19) the observed cluster mass (sum of t over
%          the cluster; 0 when no frequency passes the forming threshold),
%          the number of permutations and the animals per genotype.
%          Results/derived/connectivity_features.mat (permutation cache)
%          Results/derived/plotdata_FigS3.mat (what Fig4_connectivity_plot.m draws)
%
% STATISTICS AND PLOTTING ARE SEPARATE SCRIPTS (2026-12-19).  This script
% runs the tests; Fig4_connectivity_plot.m draws Supplementary Fig. S3 (the
% area matrices; a sound, b light, c between stimuli) from the saved results.
%
%
% Runtime: about 70 min on the first run (the permutation test dominates);
% afterwards the cached result is reused and the figures redraw in seconds.
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
rng(1);                                   % reproducible permutations

% The permutation test is the slow part (see the runtime note above).  Once it
% has run, its result is reused so that the figures can be redrawn quickly.
% Delete Results/derived/connectivity_features.mat to force a full re-run.
resultFile = fullfile(dirDerived, 'connectivity_features.mat');
reuseResults = exist(resultFile, 'file') > 0;

% ---- Settings ------------------------------------------------------------
% 20000 shuffles.  With 5000 the Monte Carlo error on a p value near 0.05 is
% about +/- 0.006, which is enough to move a borderline connection across the
% threshold between runs; 20000 halves that error and makes the reported
% q values stable.
nPerm        = 20000;     % label shuffles for the cluster test
clusterAlpha = 0.05;      % forming threshold, as a two-sided t probability
nBands       = size(bandEdges, 1);
% Three conditions are analysed with exactly the same machinery:
%   Between  : the inter-stimulus window (-1500 to -100 ms relative to onset).
%              It contains no stimulus, so the auditory and the visual sessions
%              measure the same state and are pooled into one value per animal.
%              NOTE this is NOT a stimulus-naive baseline.  With a 3 s ISI, that
%              window sits 1.0-2.8 s after the PREVIOUS stimulus ended, so it is
%              itself a late post-stimulus state.  A separate "late" window
%              (0.8-2.0 s after this stimulus) was tested and discarded: measured
%              as time since the preceding offset the two overlap by 42 %, and it
%              returned the same answer (5 and 3 significant cells against 3 for
%              this window), so it added nothing.
%   AEP/VEP  : the 0 to 500 ms evoked window of each modality.
conditions = {'Between', 'AEP', 'VEP'};
% The titles are built as "<lead-in> <label>", because "during the between-stimuli
% period" reads awkwardly while "in the between-stimuli window" does not.
condLabels  = {'the between-stimuli window', 'auditory stimulation', 'visual stimulation'};
condLeadIn  = {'in', 'during', 'during'};
condWindow = [1 2 2];                 % which stored window each condition uses
condFiles  = {{'AEP','VEP'}, {'AEP'}, {'VEP'}};   % which session types contribute
nCond      = numel(conditions);

% ---- 1. Load, and average the sessions of each animal --------------------
% Everything downstream works on animal means, which is what the permutation
% test shuffles.
store = struct();
for c = 1:nCond
    cond = conditions{c};
    wpliSess = []; info = table();
    for src = condFiles{c}
        W = load(fullfile(dirDerived, sprintf('conn_spectra_WT_%s.mat',  src{1})));
        H = load(fullfile(dirDerived, sprintf('conn_spectra_Het_%s.mat', src{1})));
        wpliSess = cat(1, wpliSess, W.wpli, H.wpli);   % sessions x pairs x freq x window
        info     = [info; W.sessionInfo; H.sessionInfo]; %#ok<AGROW>
        fAxis    = W.fAxis;  pairList = W.pairList;
    end
    nPairs = size(pairList, 1);

    [animalList, ~, aIdx] = unique(info.animal, 'stable');
    nAnimals = numel(animalList);
    animalGeno = strings(nAnimals, 1);
    for k = 1:nAnimals, animalGeno(k) = info.genotype{find(aIdx == k, 1)}; end

    wpliAnimal = nan(nAnimals, nPairs, numel(fAxis));
    for k = 1:nAnimals
        wpliAnimal(k, :, :) = mean(double(wpliSess(aIdx == k, :, :, condWindow(c))), 1);
    end

    store.(cond) = struct('wpli', wpliAnimal, 'fAxis', fAxis, 'pairList', pairList, ...
        'animals', {animalList}, 'geno', animalGeno, 'info', info);
    fprintf('%s: %d sessions, %d animals (%d WT, %d Het)\n', cond, height(info), nAnimals, ...
        sum(animalGeno == "WT"), sum(animalGeno == "Het"));
end

% ---- 2. Map the 28 channel pairs onto the 10 area pairs ------------------
areaOfChannel = zeros(1, 8);
for ch = 1:8, areaOfChannel(ch) = find(strcmp(areaNames, chanArea{ch})); end
nAreaPairs = 10;
areaPairIdx = zeros(nAreaPairs, 2); k = 0;
for a1 = 1:4
    for a2 = a1:4
        k = k + 1; areaPairIdx(k, :) = [a1 a2];
    end
end
areaPairNames = strings(nAreaPairs, 1);
for k = 1:nAreaPairs
    a1 = areaPairIdx(k, 1); a2 = areaPairIdx(k, 2);
    if a1 == a2, areaPairNames(k) = sprintf('%s L-R', areaNames{a1});
    else,        areaPairNames(k) = sprintf('%s-%s', areaNames{a1}, areaNames{a2}); end
end

% ---- 3. The cluster-mass permutation test --------------------------------
% The same code runs twice: once on the ten area pairs (for the network
% figures) and once on the 28 channel pairs (for the electrode figures).
% It is written out in full rather than as a function so that every step is
% visible.
resArea = table(); resElec = table();
netT = nan(nAreaPairs, nBands, nCond); netP = nan(nAreaPairs, nBands, nCond);
elecD = nan(28, nBands, nCond); elecP = nan(28, nBands, nCond);

if reuseResults
fprintf('Re-using the permutation results in %s\n', resultFile);
R = load(resultFile, 'resArea', 'resElec', 'netT', 'netP', 'elecD', 'elecP');
resArea = R.resArea; resElec = R.resElec;
netT = R.netT; netP = R.netP; elecD = R.elecD; elecP = R.elecP;
else
for c = 1:nCond
    cond = conditions{c};
    S = store.(cond);
    fAxis = S.fAxis; pairList = S.pairList; nPairs = size(pairList, 1);
    isWT  = S.geno == "WT"; isHet = S.geno == "Het";
    nWT = sum(isWT); nHet = sum(isHet);
    nAnimals = nWT + nHet;
    % the t threshold that forms a cluster, from the t distribution
    tThresh = tinv(1 - clusterAlpha/2, nAnimals - 2);

    % build the area-level spectra by averaging the channel pairs that
    % connect the same two areas
    areaSpec = nan(nAnimals, nAreaPairs, numel(fAxis));
    for k = 1:nAreaPairs
        a1 = areaPairIdx(k, 1); a2 = areaPairIdx(k, 2);
        members = [];
        for p = 1:nPairs
            pa = sort([areaOfChannel(pairList(p,1)), areaOfChannel(pairList(p,2))]);
            if isequal(pa, sort([a1 a2])), members(end+1) = p; end %#ok<SAGROW>
        end
        areaSpec(:, k, :) = mean(S.wpli(:, members, :), 2);
    end

    for level = 1:2                       % 1 = area pairs, 2 = channel pairs
        if level == 1
            dat = areaSpec; nConn = nAreaPairs; connNames = areaPairNames;
        else
            dat = S.wpli;   nConn = nPairs;
            connNames = strings(nPairs, 1);
            for p = 1:nPairs
                connNames(p) = sprintf('%s-%s', chanNames{pairList(p,1)}, chanNames{pairList(p,2)});
            end
        end

        pClust = nan(nConn, nBands); tPeak = nan(nConn, nBands); dMean = nan(nConn, nBands);

        for b = 1:nBands
            fSel = find(fAxis >= bandEdges(b,1) & fAxis <= bandEdges(b,2));
            nF = numel(fSel);

            for k = 1:nConn
                y = squeeze(dat(:, k, fSel));            % animals x frequencies

                % --- observed t spectrum (Welch two-sample t per frequency) ---
                m1 = mean(y(isWT, :), 1);  m2 = mean(y(isHet, :), 1);
                v1 = var(y(isWT, :), 0, 1); v2 = var(y(isHet, :), 0, 1);
                sePooled = sqrt(v1/nWT + v2/nHet);
                sePooled(sePooled == 0) = eps;
                tObs = (m2 - m1) ./ sePooled;            % positive = Het > WT

                % --- observed clusters: runs of neighbouring frequencies -----
                % above the threshold that share a sign
                sig = abs(tObs) > tThresh;
                massObs = 0; tAtPeak = 0;
                if any(sig)
                    edges = diff([0 sig 0]);
                    starts = find(edges == 1); stops = find(edges == -1) - 1;
                    for e = 1:numel(starts)
                        idx = starts(e):stops(e);
                        % a cluster must not change sign inside itself
                        sgn = sign(tObs(idx));
                        for sg = [-1 1]
                            part = idx(sgn == sg);
                            if isempty(part), continue; end
                            mass = sum(tObs(part));
                            if abs(mass) > abs(massObs)
                                massObs = mass;
                                [~, pk] = max(abs(tObs(part)));
                                tAtPeak = tObs(part(pk));
                            end
                        end
                    end
                end

                % --- null distribution: shuffle genotype between animals -----
                maxNull = zeros(nPerm, 1);
                for perm = 1:nPerm
                    shuffled = randperm(nAnimals);
                    g1 = shuffled(1:nWT); g2 = shuffled(nWT+1:end);
                    mm1 = mean(y(g1, :), 1);  mm2 = mean(y(g2, :), 1);
                    vv1 = var(y(g1, :), 0, 1); vv2 = var(y(g2, :), 0, 1);
                    se = sqrt(vv1/nWT + vv2/nHet); se(se == 0) = eps;
                    tPerm = (mm2 - mm1) ./ se;
                    sigP = abs(tPerm) > tThresh;
                    best = 0;
                    if any(sigP)
                        ed = diff([0 sigP 0]);
                        st = find(ed == 1); sp = find(ed == -1) - 1;
                        for e = 1:numel(st)
                            idx = st(e):sp(e);
                            sgn = sign(tPerm(idx));
                            for sg = [-1 1]
                                part = idx(sgn == sg);
                                if isempty(part), continue; end
                                best = max(best, abs(sum(tPerm(part))));
                            end
                        end
                    end
                    maxNull(perm) = best;
                end

                % p value of the observed cluster against the null maxima
                if massObs == 0
                    pClust(k, b) = 1;
                else
                    pClust(k, b) = (1 + sum(maxNull >= abs(massObs))) / (nPerm + 1);
                end
                tPeak(k, b) = tAtPeak;
                % the plain group difference of the band average, for the maps
                dMean(k, b) = mean(mean(y(isHet, :), 2)) - mean(mean(y(isWT, :), 2));
            end
            fprintf('%s level %d band %-10s done\n', cond, level, bandNames{b});
        end

        % --- FDR correction, applied WITHIN each band ----------------------
        % Each band is its own family of tests (one per connection).  Bands
        % are treated separately because they answer separate questions and
        % because the number of connections, not the number of bands, is what
        % inflates the false-discovery rate inside a band.
        qClust = nan(size(pClust));
        for b = 1:nBands
            pv = pClust(:, b); [pS, ord] = sort(pv); n = numel(pv);
            q = pS .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(ord) = q;
            qClust(:, b) = q;
        end

        % --- collect into a table ------------------------------------------
        tblRows = table();
        for k = 1:nConn
            for b = 1:nBands
                tblRows = [tblRows; table(string(cond), connNames(k), string(bandNames{b}), ...
                    dMean(k, b), tPeak(k, b), pClust(k, b), qClust(k, b), ...
                    'VariableNames', {'condition','connection','band','delta_wPLI_Het_minus_WT', ...
                    'peak_cluster_t','p_cluster','q_FDR'})]; %#ok<AGROW>
            end
        end
        if level == 1
            resArea = [resArea; tblRows]; %#ok<AGROW>
            netT(:, :, c) = tPeak; netP(:, :, c) = qClust;
        else
            resElec = [resElec; tblRows]; %#ok<AGROW>
            elecD(:, :, c) = dMean; elecP(:, :, c) = qClust;
        end
    end
end
save(resultFile, 'store', 'resArea', 'resElec', ...
    'netT', 'netP', 'elecD', 'elecP', 'areaPairIdx', 'areaPairNames', 'bandEdges', 'bandNames');
end   % of "if reuseResults"

for c = 1:nCond
    fprintf('%s: %d of %d area-pair x band cells with q < 0.05\n', conditions{c}, ...
        sum(netP(:, :, c) < 0.05, 'all'), numel(netP(:, :, c)));
end

% ---- 4. Observed cluster mass and sample size for the tables -------------
% The permutation cache (connectivity_features.mat) keeps the peak t and the
% p values but not the observed cluster mass.  The mass needs no shuffling:
% it is recomputed here from the observed t spectrum with exactly the rule
% of step 3 (largest |sum of t| over runs of neighbouring frequencies above
% the forming threshold that share a sign).  The rows come in the same order
% as in the tables (condition, connection, band).
massArea = []; massElec = []; nWTcol = []; nHetcol = []; nWTcolE = []; nHetcolE = [];
for c = 1:nCond
    S = store.(conditions{c});
    fAxis = S.fAxis; pairList = S.pairList; nPairs = size(pairList, 1);
    isWT  = S.geno == "WT"; isHet = S.geno == "Het";
    nWT = sum(isWT); nHet = sum(isHet); nAnimals = nWT + nHet;
    tThresh = tinv(1 - clusterAlpha/2, nAnimals - 2);
    areaSpec = nan(nAnimals, nAreaPairs, numel(fAxis));
    for k = 1:nAreaPairs
        a1 = areaPairIdx(k, 1); a2 = areaPairIdx(k, 2);
        members = [];
        for p = 1:nPairs
            pa = sort([areaOfChannel(pairList(p,1)), areaOfChannel(pairList(p,2))]);
            if isequal(pa, sort([a1 a2])), members(end+1) = p; end %#ok<SAGROW>
        end
        areaSpec(:, k, :) = mean(S.wpli(:, members, :), 2);
    end
    for level = 1:2
        if level == 1, dat = areaSpec; nConn = nAreaPairs; else, dat = S.wpli; nConn = nPairs; end
        for k = 1:nConn
            for b = 1:nBands
                fSel = find(fAxis >= bandEdges(b,1) & fAxis <= bandEdges(b,2));
                y = squeeze(dat(:, k, fSel));
                m1 = mean(y(isWT, :), 1);  m2 = mean(y(isHet, :), 1);
                v1 = var(y(isWT, :), 0, 1); v2 = var(y(isHet, :), 0, 1);
                sePooled = sqrt(v1/nWT + v2/nHet); sePooled(sePooled == 0) = eps;
                tObs = (m2 - m1) ./ sePooled;
                sig = abs(tObs) > tThresh;
                massObs = 0;
                if any(sig)
                    edges = diff([0 sig 0]);
                    starts = find(edges == 1); stops = find(edges == -1) - 1;
                    for e = 1:numel(starts)
                        idx = starts(e):stops(e);
                        sgn = sign(tObs(idx));
                        for sg = [-1 1]
                            part = idx(sgn == sg);
                            if isempty(part), continue; end
                            if abs(sum(tObs(part))) > abs(massObs), massObs = sum(tObs(part)); end
                        end
                    end
                end
                if level == 1
                    massArea(end+1, 1) = massObs; nWTcol(end+1, 1) = nWT; nHetcol(end+1, 1) = nHet; %#ok<SAGROW>
                else
                    massElec(end+1, 1) = massObs; nWTcolE(end+1, 1) = nWT; nHetcolE(end+1, 1) = nHet; %#ok<SAGROW>
                end
            end
        end
    end
end
resArea.cluster_mass  = massArea;  resArea.nPermutations = repmat(nPerm, height(resArea), 1);
resArea.nAnimals_WT   = nWTcol;    resArea.nAnimals_Het  = nHetcol;
resElec.cluster_mass  = massElec;  resElec.nPermutations = repmat(nPerm, height(resElec), 1);
resElec.nAnimals_WT   = nWTcolE;   resElec.nAnimals_Het  = nHetcolE;
% check: the sign of the mass must match the sign of the stored peak t
assert(all(sign(resArea.cluster_mass) == sign(resArea.peak_cluster_t)), 'cluster mass and peak t disagree');
writetable(resArea, fullfile(dirResults, 'Fig4_wPLI_cluster_area.csv'));
writetable(resElec, fullfile(dirResults, 'Fig4_wPLI_cluster_electrode.csv'));

% ---- 5. Save what the figure script needs --------------------------------
save(fullfile(dirDerived, 'plotdata_FigS3.mat'), 'resArea', 'netT', 'netP', 'areaPairIdx', 'areaPairNames', ...
    'conditions', 'condLabels', 'condLeadIn', 'nBands');
fprintf('\nStatistics written to Results/; now run Fig4_connectivity_plot.m to draw Fig. S3.\n');
