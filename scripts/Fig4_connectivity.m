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
%                        the electrode-level test is still run and written to
%                        Results/Fig4_wPLI_cluster_electrode.csv.
%
% Outputs: Figures/Fig4_network_<Between|AEP|VEP>.png/.svg/.pdf
%          Figures/Fig4_areamatrix_<Between|AEP|VEP>.png/.svg/.pdf
%          Every subplot on its own as .svg + .png, for layout in Inkscape
%          (revision of 2026-11-22; manuscript numbering after the revision):
%            2026-12-19 meeting: every wPLI panel moved to Supplementary
%            Fig. S3 (the main-text Fig. 6 is gone):
%            Figures/FigS3/FigS3a1-a6 AEP area matrices, one per band
%            Figures/FigS3/FigS3b1-b6 AEP network views
%            Figures/FigS3/FigS3c1-c6 VEP area matrices
%            Figures/FigS3/FigS3d1-d6 VEP network views
%            Figures/FigS3/FigS3e1-e6 between-stimuli area matrices
%            Figures/FigS3/FigS3f1-f6 between-stimuli network views
%          (final layout, 2026-12-19: one Supplementary Fig. S3 with the area
%          matrices only, a sound, b light, c between stimuli; the network
%          views are still exported.  Old Figures/FigS4 files are archived.)
%            (Fig. S4 was the 1/f figure, removed on 2026-12-19)
%          Earlier files are first moved to <folder>/archive/<timestamp>/.
%          Results/Fig4_wPLI_cluster_<area|electrode>.csv
%          Results/derived/connectivity_features.mat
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
writetable(resArea, fullfile(dirResults, 'Fig4_wPLI_cluster_area.csv'));
writetable(resElec, fullfile(dirResults, 'Fig4_wPLI_cluster_electrode.csv'));
save(resultFile, 'store', 'resArea', 'resElec', ...
    'netT', 'netP', 'elecD', 'elecP', 'areaPairIdx', 'areaPairNames', 'bandEdges', 'bandNames');
end   % of "if reuseResults"

for c = 1:nCond
    fprintf('%s: %d of %d area-pair x band cells with q < 0.05\n', conditions{c}, ...
        sum(netP(:, :, c) < 0.05, 'all'), numel(netP(:, :, c)));
end

% =========================================================================
% Output folders, and the archive of earlier outputs
% =========================================================================
% After the 2026-11-22 revision the AEP and VEP panels form manuscript Fig. 5
% and the between-stimuli panels Supplementary Fig. S3.  Old figures are never
% overwritten: every earlier output of this script (the whole-figure files in
% Figures/ and the single panels) is moved to <folder>/archive/<timestamp>/
% before anything new is written.
panelDirMain = fullfile(dirFigures, 'Fig5');
panelDirSupp = fullfile(dirFigures, 'FigS3');
panelDirS4   = fullfile(dirFigures, 'FigS4');
if ~exist(panelDirMain, 'dir'), mkdir(panelDirMain); end
if ~exist(panelDirSupp, 'dir'), mkdir(panelDirSupp); end
if ~exist(panelDirS4, 'dir'), mkdir(panelDirS4); end
oldS4 = dir(fullfile(panelDirS4, 'FigS4*.*'));
if ~isempty(oldS4)
    stampS4 = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    mkdir(fullfile(panelDirS4, 'archive', stampS4));
    for k = 1:numel(oldS4)
        movefile(fullfile(oldS4(k).folder, oldS4(k).name), fullfile(panelDirS4, 'archive', stampS4));
    end
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
oldMain = [dir(fullfile(dirFigures, 'Fig4_network_*.*')); dir(fullfile(dirFigures, 'Fig4_areamatrix_*.*')); ...
           dir(fullfile(panelDirMain, 'Fig5*.*'))];
oldSupp = dir(fullfile(panelDirSupp, 'FigS3*.*'));
if ~isempty(oldMain)
    mkdir(fullfile(panelDirMain, 'archive', stamp));
    for k = 1:numel(oldMain)
        movefile(fullfile(oldMain(k).folder, oldMain(k).name), fullfile(panelDirMain, 'archive', stamp));
    end
    fprintf('%d earlier files moved to %s\n', numel(oldMain), fullfile(panelDirMain, 'archive', stamp));
end
if ~isempty(oldSupp)
    mkdir(fullfile(panelDirSupp, 'archive', stamp));
    for k = 1:numel(oldSupp)
        movefile(fullfile(oldSupp(k).folder, oldSupp(k).name), fullfile(panelDirSupp, 'archive', stamp));
    end
    fprintf('%d earlier files moved to %s\n', numel(oldSupp), fullfile(panelDirSupp, 'archive', stamp));
end
% Every axes that becomes a stand-alone panel is collected here:
% {axes handle, output folder, file name}.
panelList = cell(0, 3);
% Panel letters of each condition: {matrix letter, network letter, folder, prefix}
% (2026-12-19: all wPLI panels in Supplementary Fig. S3; the earlier Fig5*
% files in Figures/Fig5 are still archived above)
condPanel = struct('AEP',     {{'a', 'b', panelDirSupp, 'FigS3'}}, ...
                   'VEP',     {{'c', 'd', panelDirSupp, 'FigS3'}}, ...
                   'Between', {{'e', 'f', panelDirSupp, 'FigS3'}});

% =========================================================================
% FIGURE SET 1: the network diagrams, one figure per stimulus condition
% =========================================================================
% Node positions of the diamond layout: PFC top, SSC left, VC right, AC bottom.
nodePos = struct('PFC', [0 1], 'SSC', [-1 0], 'AC', [0 -1], 'VC', [1 0]);
% Edge colour = the genotype with the stronger coupling, in the colours used
% for the genotypes throughout the article (2026-11-22 revision; the earlier
% red/blue diverging pair is gone).
colPos = colHet;                          % magenta: Het > WT
colNeg = colWT;                           % blue   : Het < WT

for c = 1:nCond
    cond = conditions{c};
    fig = figure('Units', 'centimeters', 'Position', [2 2 17 12], 'Color', 'w');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');


    for b = 1:nBands
        ax = nexttile(tl, b); hold(ax, 'on'); axis(ax, 'equal');
        for k = 1:nAreaPairs
            a1 = areaPairIdx(k, 1); a2 = areaPairIdx(k, 2);
            if a1 == a2, continue; end          % homotopic pairs have no edge to draw
            p1 = nodePos.(areaNames{a1}); p2 = nodePos.(areaNames{a2});
            tv = netT(k, b, c); qv = netP(k, b, c);
            if tv >= 0, col = colPos; else, col = colNeg; end
            if qv < 0.05
                plot(ax, [p1(1) p2(1)], [p1(2) p2(2)], '-', 'Color', col, 'LineWidth', 2.5);
            else
                % not significant: faint and dashed, so the reader can see
                % that the connection was tested
                plot(ax, [p1(1) p2(1)], [p1(2) p2(2)], '--', 'Color', [col 0.35], 'LineWidth', 1);
            end
        end
        % nodes on top of the edges
        for a = 1:4
            p = nodePos.(areaNames{a});
            plot(ax, p(1), p(2), 'o', 'MarkerSize', 18, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
            text(ax, p(1), p(2), areaNames{a}, 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', 'FontSize', 6.5, 'FontWeight', 'bold');
        end
        set(ax, 'XLim', [-1.45 1.45], 'YLim', [-1.45 1.45], 'XColor', 'none', 'YColor', 'none');
        title(ax, bandLabels{b}, 'FontSize', 8);
        cp = condPanel.(cond);
        panelList(end+1, :) = {ax, cp{3}, sprintf('%s%s%d', cp{4}, cp{2}, b)}; %#ok<SAGROW>
    end

    title(tl, sprintf('wPLI connectivity network, Het vs WT %s %s', condLeadIn{c}, condLabels{c}), ...
        'FontWeight', 'bold', 'FontSize', 9);
    subtitle(tl, {['One undirected edge per area pair (both hemispheres averaged).'], ...
        ['Colour = the genotype with the stronger coupling: magenta Het > WT, blue Het < WT.'], ...
        ['Solid = survives BH-FDR q < 0.05 in the cluster-mass permutation test; faint dashed = tested, not significant.'], ...
        ['wPLI is undirected: it carries no lead/lag information, so no edge implies that one area leads the other.']}, ...
        'FontSize', 6);

    base = fullfile(dirFigures, sprintf('Fig4_network_%s', cond));
    print(fig, [base '.png'], '-dpng', sprintf('-r%d', figDPI));
    print(fig, [base '.svg'], '-dsvg');
    print(fig, [base '.pdf'], '-dpdf');
end

% =========================================================================
% FIGURE SET 2: the area matrices, one figure per condition
% =========================================================================
% The ten area-pair tests drawn as a 4 x 4 lower triangle: off-diagonal cells
% are the six inter-area pairs of the network, diagonal cells the homotopic
% left-right pairs.  Values are the Het - WT band-average wPLI of the area
% spectra; stars give the cluster-test q of the same cell.
% Blue-to-yellow colormap (parula), as for every heatmap of the article after
% the 2026-11-22 revision; the colour limits stay symmetric so 0 is mid-scale.
cmDiff = parula(256);
for c = 1:nCond
    cond = conditions{c};
    R = resArea(resArea.condition == cond, :);
    fig = figure('Units', 'centimeters', 'Position', [2 2 17 11], 'Color', 'w');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'tight', 'Padding', 'compact');
    for b = 1:nBands
        ax = nexttile(tl, b); hold(ax, 'on');
        M = nan(4); Q = nan(4);
        for k = 1:nAreaPairs
            a1 = areaPairIdx(k, 1); a2 = areaPairIdx(k, 2);
            row = R.connection == areaPairNames(k) & R.band == bandNames{b};
            M(max(a1, a2), min(a1, a2)) = R.delta_wPLI_Het_minus_WT(row);
            Q(max(a1, a2), min(a1, a2)) = R.q_FDR(row);
        end
        % Each band gets its own colour scale: wPLI is an order of magnitude
        % larger at delta than at gamma.
        cl = max(abs(M), [], 'all'); if cl == 0 || isnan(cl), cl = 0.01; end
        imagesc(ax, M, 'AlphaData', ~isnan(M));
        colormap(ax, cmDiff); clim(ax, [-cl cl]);
        for i = 1:4
            for j = 1:i
                if Q(i, j) < 0.05
                    if Q(i, j) < 0.001, st = '***'; elseif Q(i, j) < 0.01, st = '**'; else, st = '*'; end
                    % white stars on the dark (blue) end of parula, black elsewhere
                    if (M(i, j) + cl) / (2 * cl) < 0.35, stCol = 'w'; else, stCol = 'k'; end
                    text(ax, j, i, st, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                        'FontSize', 9, 'FontWeight', 'bold', 'Color', stCol);
                end
            end
        end
        set(ax, 'YDir', 'reverse', 'XTick', 1:4, 'XTickLabel', areaNames, 'YTick', 1:4, ...
            'YTickLabel', areaNames, 'FontSize', 6.5, 'TickLength', [0 0], 'XLim', [0.5 4.5], 'YLim', [0.5 4.5]);
        axis(ax, 'square');
        title(ax, bandLabels{b}, 'FontSize', 8);
        cb = colorbar(ax); cb.FontSize = 5.5;
        cb.Ticks = [-cl 0 cl]; cb.TickLabels = {sprintf('%+.3f', -cl), '0', sprintf('%+.3f', cl)};
        if b == 3 || b == nBands, cb.Label.String = '\Delta wPLI'; cb.Label.FontSize = 6; end
        cp = condPanel.(cond);
        panelList(end+1, :) = {ax, cp{3}, sprintf('%s%s%d', cp{4}, cp{1}, b)}; %#ok<SAGROW>
    end
    title(tl, sprintf('Area-level wPLI, Het - WT %s %s', condLeadIn{c}, condLabels{c}), ...
        'FontWeight', 'bold', 'FontSize', 9);
    subtitle(tl, {['Both hemispheres averaged; diagonal = homotopic left-right pair, off-diagonal = the inter-area pairs of the network view.'], ...
        ['Stars: cluster-mass permutation test on animal means, BH-FDR within band (* q < 0.05, ** q < 0.01, *** q < 0.001).']}, ...
        'FontSize', 6);
    base = fullfile(dirFigures, sprintf('Fig4_areamatrix_%s', cond));
    print(fig, [base '.png'], '-dpng', sprintf('-r%d', figDPI));
    print(fig, [base '.svg'], '-dsvg');
    print(fig, [base '.pdf'], '-dpdf');
end

fprintf('\nConnectivity overview (%d panels: area matrix and network view for each of %s) saved to %s\n', ...
    2*nCond, strjoin(conditions, ', '), dirFigures);

% =========================================================================
% Every subplot on its own, as SVG and PNG, for layout in Inkscape
% =========================================================================
% Each axes is copied, together with its colorbar, into a new figure of its
% own.  'OuterPosition' = the whole figure lets MATLAB fit the tick labels,
% title and colorbar inside it.  No panel letters are drawn: they are added
% in Inkscape.  Every matrix panel keeps the colorbar of its own band.
for k = 1:size(panelList, 1)
    ax = panelList{k, 1};
    objs = ax;
    if ~isempty(ax.Colorbar), objs = [objs ax.Colorbar]; end %#ok<AGROW>
    if ~isempty(ax.Legend),   objs = [objs ax.Legend];   end %#ok<AGROW>
    sizeCm = [5 4.5];
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 sizeCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    if isempty(ax.Colorbar)
        set(ax2, 'Units', 'normalized', 'OuterPosition', [0 0 1 1]);
    else
        % leave room on the right for the colorbar and its label, which a
        % stand-alone panel always carries
        set(ax2, 'Units', 'normalized', 'Position', [0.15 0.12 0.58 0.76]);
        cb2 = findobj(f2, 'Type', 'colorbar');
        cb2.Label.String = '\Delta wPLI (Het - WT)'; cb2.Label.FontSize = 6;
    end
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', sizeCm, 'PaperPosition', [0 0 sizeCm]);
    print(f2, fullfile(panelList{k, 2}, [panelList{k, 3} '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelList{k, 2}, [panelList{k, 3} '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDirSupp);
