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
% Outputs: Figures/Fig5prepost_paired_PSD.png/.svg/.pdf,
%          Figures/Fig2/Fig2d1-d4, e, f .svg/.png (final letters, 2026-12-19;
%          earlier f1-f4, g, h): analysis A as single
%          panels of manuscript Fig. 2 (2026-11-22 revision: the same-day
%          pre vs post comparison moved from Additional file 1 into Fig. 2;
%          panels a-e come from Fig5pre_prestim_basal_PSD.m).  Earlier
%          files of these panels are first moved to Figures/Fig2/archive/<timestamp>/.
%          Results/Fig5prepost_*.csv, Results/derived/poststim_raw_PSD.mat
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
writetable(resB, fullfile(dirResults, 'Fig5prepost_B_allpre_vs_Fig5post_contrasts.csv'));

% ---- 5. Fig. 5 itself, re-expressed with the level at 55 Hz ---------------
% Same data and model as Fig5_basal_PSD.m (all 25 animals, cohort term),
% to show how much of the published offset effect is the slope effect.
F5 = load(fullfile(dirDerived, 'basal_features.mat'));
g5 = categorical(F5.Tb.genotype, {'WT','Het'}); c5 = categorical(F5.Tb.cohort); a5 = categorical(F5.Tb.animal);
res5 = table('Size', [12 6], 'VariableTypes', {'string','string','double','double','double','double'}, ...
    'VariableNames', {'measure','area','estimate_Het_minus_WT','CI_low','CI_high','p'});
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
    end
end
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

% ---- 7. Figure (analysis A) ----------------------------------------------
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 21], 'Color', 'w');
tl = tiledlayout(fig, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
[animA, ~, aiA] = unique(TA.animal, 'stable');                     % animal index per row
nAnA = numel(animA);
animGeno = strings(nAnA, 1);
for k = 1:nAnA, animGeno(k) = string(TA.genotype(find(aiA == k, 1))); end
blk = {'pre', 'post'}; lineStyle = {'-', '--'};
fDraw = faxis >= 1 & faxis <= 100;
for a = 1:4
    ax = nexttile(tl, a); hold(ax, 'on');
    chs = areaChannels.(areaNames{a});
    sessArea = squeeze(mean(LA_display(:, chs, :), 2));
    h = gobjects(1, 4); n = 0;
    for g = 1:2
        for bI = 1:2
            sel = find(animGeno == genoNames{g});
            M = nan(numel(sel), numel(faxis));
            for k = 1:numel(sel)
                M(k, :) = mean(sessArea(aiA == sel(k) & TA.block == blk{bI}, :), 1);
            end
            n = n + 1;
            % 2026-12-19 meeting: stronger contrast between the two blocks.
            % pre = solid line in the genotype colour; post = dashed line in a
            % light tint of the same colour, so the blocks differ in both
            % line style and lightness.
            if bI == 1, lc = genoColors(g, :); else, lc = 0.45 * genoColors(g, :) + 0.55; end
            h(n) = plot(ax, faxis(fDraw), mean(M(:, fDraw), 1), lineStyle{bI}, 'Color', lc, 'LineWidth', 1.1);
        end
    end
    set(ax, 'XLim', [1 100], 'XTick', 0:20:100, 'YLim', [-1 2.6]);
    title(ax, areaNames{a});
    if a >= 3, xlabel(ax, 'Frequency (Hz)'); end
    if mod(a, 2) == 1, ylabel(ax, 'log_{10} power (\muV^2/Hz)'); end
    if a == 4     % key on the VC panel (2026-12-19 meeting: every WT/Het key sits on the VC panel)
        legend(ax, h, {sprintf('WT pre (n=%d)', sum(animGeno == "WT")), 'WT post', ...
            sprintf('Het pre (n=%d)', sum(animGeno == "Het")), 'Het post'}, 'Location', 'northeast', 'Box', 'off');
    end
    if a == 1, panelLetter(fig, ax, 'a'); end
    axA(a) = ax;                                        %#ok<SAGROW> % kept for the single-panel export
end

% (b) Het - WT band power before and after stimulation
ax = nexttile(tl, 5); hold(ax, 'on');
% 2026-12-19 meeting: frequency bands on the x axis (delta left).  Colours
% made consistent with panels b and d: the Het - WT difference is magenta
% (as in Fig. 2b); pre = filled magenta circle, post = open circle in the
% light magenta tint used for the post spectra of panel d.
xPos = 1:nBands; off = [-0.15 0.15];
cPrePost = [colHet; 0.45 * colHet + 0.55]; mFace = {colHet, 'w'};
hb = gobjects(1, 2);
for c = 1:2
    S = resA(resA.contrast == showC{c} & resA.area == "all", :);
    hb(c) = errorbar(ax, xPos + off(c), S.estimate, S.estimate - S.CI_low, S.CI_high - S.estimate, 'o', ...
        'Color', cPrePost(c, :), 'MarkerFaceColor', mFace{c}, 'MarkerEdgeColor', colHet, 'MarkerSize', 4, 'LineWidth', 1, 'CapSize', 2);
end
SI = resA(resA.contrast == "GxB" & resA.area == "all", :);
set(ax, 'YLim', [-0.85 0.40]);
for b = 1:nBands
    text(ax, xPos(b), 0.30, sprintf('q_{GxB}=%.2f', SI.q_FDR(b)), 'FontSize', 6, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
yline(ax, 0, 'k:');
set(ax, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'XLim', [0.5 nBands+0.5]);
ylabel(ax, 'Het - WT, log_{10} power (95% CI)'); title(ax, 'Genotype effect, all channels');
legend(ax, hb, {'pre', 'post'}, 'Location', 'southeast', 'Box', 'off');
panelLetter(fig, ax, 'b');
axB = ax;

% (c) post - pre change in band power within each genotype
ax = nexttile(tl, 6); hold(ax, 'on');
cs = {'B_WT', 'B_Het'}; hc = gobjects(1, 2);
for c = 1:2
    S = resA(resA.contrast == cs{c} & resA.area == "all", :);
    hc(c) = errorbar(ax, xPos + off(c), S.estimate, S.estimate - S.CI_low, S.CI_high - S.estimate, 'o', ...
        'Color', genoColors(c, :), 'MarkerFaceColor', genoColors(c, :), 'MarkerSize', 4, 'LineWidth', 1, 'CapSize', 2);
end
yline(ax, 0, 'k:');
set(ax, 'XTick', 1:nBands, 'XTickLabel', bandTicks, 'XLim', [0.5 nBands+0.5]);
ylabel(ax, 'post - pre, log_{10} power (95% CI)'); title(ax, 'Change after stimulation, all channels');
legend(ax, hc, genoNames, 'Location', 'southeast', 'Box', 'off');
panelLetter(fig, ax, 'c');
axC = ax;

% (d, e) slope and level at 55 Hz per area: animal means, pre -> post.
% 2026-12-10: a Tukey box plot (as Fig. 2d, e) for each genotype x block,
% with each animal's pre and post values joined by a thin line.
apShow = [1 3];
boxW = 0.14;                                        % box width (x units)
for m = 1:2
    ax = nexttile(tl, 6 + m); hold(ax, 'on');
    vals = apA.(apNames{apShow(m)});                                % rows x 4 areas
    allPP = [];                                                     % animal means, for the y range
    for a = 1:4
        for g = 1:2
            sel = find(animGeno == genoNames{g});
            col = genoColors(g, :);
            xc = a + (g - 1.5) * 0.4 + [-0.09 0.09];                % pre, post
            pp = nan(numel(sel), 2);
            for k = 1:numel(sel)
                for bI = 1:2, pp(k, bI) = mean(vals(aiA == sel(k) & TA.block == blk{bI}, a)); end
            end
            allPP = [allPP; pp(:)]; %#ok<AGROW>
            for bI = 1:2
                v = pp(:, bI);
                % Tukey box plot: quartiles, median, and whiskers to the most extreme
                % animal within 1.5 x IQR of the box
                qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
                pc = [min(v(v >= qs(1) - 1.5 * iq)), qs, max(v(v <= qs(3) + 1.5 * iq))];
                plot(ax, xc(bI) * [1 1], pc([1 2]), '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc(bI) * [1 1], pc([4 5]), '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc(bI) + boxW/4*[-1 1], [pc(1) pc(1)], '-', 'Color', col, 'LineWidth', 0.8);
                plot(ax, xc(bI) + boxW/4*[-1 1], [pc(5) pc(5)], '-', 'Color', col, 'LineWidth', 0.8);
                patch(ax, xc(bI) + boxW/2*[-1 1 1 -1], [pc(2) pc(2) pc(4) pc(4)], col, ...
                    'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
                plot(ax, xc(bI) + boxW/2*[-1 1], [pc(3) pc(3)], '-', 'Color', col, 'LineWidth', 1.6);
            end
            % each animal: pre (filled) joined to post (open)
            for k = 1:numel(sel)
                plot(ax, xc, pp(k, :), '-', 'Color', [col 0.35], 'LineWidth', 0.5);
            end
            scatter(ax, xc(1) * ones(numel(sel), 1), pp(:, 1), 9, col, 'filled', 'MarkerFaceAlpha', 0.6);
            scatter(ax, xc(2) * ones(numel(sel), 1), pp(:, 2), 9, col, 'MarkerEdgeAlpha', 0.8);
        end
    end
    yR = range(allPP);
    for a = 1:4
        S = resA(resA.contrast == "GxB" & resA.measure == apNames{apShow(m)} & resA.area == areaNames{a}, :);
        text(ax, a, max(allPP) + 0.10 * yR, sprintf('q_{GxB}=%.2f', S.q_FDR), 'HorizontalAlignment', 'center', 'FontSize', 6);
    end
    set(ax, 'XTick', 1:4, 'XTickLabel', areaNames, 'XLim', [0.4 4.6], 'TickDir', 'out', ...
        'YLim', [min(allPP) - 0.06 * yR, max(allPP) + 0.20 * yR]);
    title(ax, apLabels{apShow(m)});
    xlabel(ax, 'filled = pre, open = post; box = 25-75%, line = median, whiskers = 1.5 x IQR');
    ylabel(ax, apLabels{apShow(m)});
    panelLetter(fig, ax, char('c' + m));
    axDE(m) = ax;                                       %#ok<SAGROW>
end
title(tl, 'Same animal, same day: resting state before vs after stimulation', 'FontWeight', 'bold', 'FontSize', 10);

% ---- 8. Export ------------------------------------------------------------
% Never overwrite earlier figures.  Figures/Fig2 is shared with
% Fig5pre_prestim_basal_PSD.m (panels a-c), so only the files of THIS
% script's panels (d1-d4, e, f) and its whole-figure files are archived.
panelDir = fullfile(dirFigures, 'Fig2');
if ~exist(panelDir, 'dir'), mkdir(panelDir); end
% Layout grid of the assembled Fig. 2 (2026-12-12), continuing the grid of
% Fig5pre_prestim_basal_PSD.m (rows 1-2, panels a-e).  Every panel is exported
% at exactly the size of its cell; compose_figures.m places the cells without
% scaling.  Panels of one row share the cell height and bottom/top margins.
%   row 3: f1-f4    4 x 4.575 cm wide, 3.4 cm tall
%   row 4: g h i j  5.0 + 3.6 + 4.85 + 4.85 cm wide, 4.2 cm tall
%   g and h share their band rows, so h shows no band names (they sit in g),
%   and h needs no WT/Het key (the colours are keyed in a1 and f1).
% Columns: {axes, file name, cell [width height] cm,
%           axes margins [left bottom right top] cm, keep y label, keep legend}
cellF = [4.575 3.4]; marginF = [0.95 0.75 0.30 0.40];
% 2026-12-19: g and h have the bands on the x axis; the pre/post key sits in
% g, the WT/Het key on the VC spectra (f4).  The 1/f panels i and j are no
% longer exported (1/f removed from the article on 2026-12-19); their
% earlier files are still archived below.
% 2026-12-19 final letters: spectra d1-d4, genotype effect e, post - pre f
panelList = {axA(1), 'Fig2d1', cellF, marginF, true,  false; ...
             axA(2), 'Fig2d2', cellF, marginF, false, false; ...
             axA(3), 'Fig2d3', cellF, marginF, false, false; ...
             axA(4), 'Fig2d4', cellF, marginF, false, true; ...
             axB,     'Fig2e', [8.00 4.6], [1.30 1.05 0.15 0.45], true,  true; ...
             axC,     'Fig2f', [8.00 4.6], [1.30 1.05 0.15 0.45], true,  false};
oldFiles = [dir(fullfile(dirFigures, 'Fig5prepost_paired_PSD.*')); ...
            dir(fullfile(panelDir, 'Fig2i.*')); dir(fullfile(panelDir, 'Fig2j.*')); ...
            dir(fullfile(panelDir, 'Fig2h_legend_tr.*')); ...
            dir(fullfile(panelDir, 'Fig2f1.*')); dir(fullfile(panelDir, 'Fig2f2.*')); dir(fullfile(panelDir, 'Fig2f3.*')); dir(fullfile(panelDir, 'Fig2f4.*')); ...
            dir(fullfile(panelDir, 'Fig2g.*')); dir(fullfile(panelDir, 'Fig2h.*'))];   % earlier letters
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
print(fig, fullfile(dirFigures, 'Fig5prepost_paired_PSD.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'Fig5prepost_paired_PSD.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'Fig5prepost_paired_PSD.pdf'), '-dpdf');
fprintf('Figure saved to %s\n', dirFigures);

% Every subplot on its own, as SVG and PNG, at the size of its grid cell.
% Same style rules as Fig5pre_prestim_basal_PSD.m (Nature Portfolio figure
% guide): Arial, all text 7 pt or smaller, 0.5 pt axes with outward ticks.
% Panel letters (8 pt bold) are added by compose_figures.m.
for k = 1:size(panelList, 1)
    ax = panelList{k, 1}; cellCm = panelList{k, 3}; mg = panelList{k, 4}; name = panelList{k, 2};
    objs = ax;
    if ~isempty(ax.Legend) && panelList{k, 6}, objs = [objs ax.Legend]; end %#ok<AGROW>
    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 cellCm]);
    if ~isMATLABReleaseOlderThan('R2025a'), theme(f2, 'light'); end   % newer releases may draw dark figures
    copyobj(objs, f2);
    ax2 = findobj(f2, 'Type', 'axes');
    % (1) one font and one size for every label, tick and title
    set(ax2, 'FontName', 'Arial', 'FontSize', 7, 'TitleFontSizeMultiplier', 1, 'LabelFontSizeMultiplier', 1);
    % (2) thin axis lines and outward ticks
    set(ax2, 'LineWidth', 0.5, 'TickDir', 'out', 'TickLength', [0.02 0.02]);
    % (3) data lines 25 % thinner, because the panel is printed smaller than before
    hasWidth = findobj(ax2, '-property', 'LineWidth');
    hasWidth(hasWidth == ax2) = [];
    for h = 1:numel(hasWidth), hasWidth(h).LineWidth = 0.75 * hasWidth(h).LineWidth; end
    % (4) text drawn inside the axes (q labels): 6.5-7 pt.  The q labels are
    %     the genotype x block interaction; "GxB" moves to the caption, which
    %     keeps the four labels of panels i, j from running into each other.
    txt = findobj(ax2, 'Type', 'text');
    for t = 1:numel(txt)
        txt(t).FontName = 'Arial'; txt(t).FontSize = min(max(txt(t).FontSize, 6.5), 7);
        txt(t).String = strrep(txt(t).String, 'q_{GxB}=', 'q=');
    end
    % (5) axis labels: spectra all get an x label; only the leftmost panel of a
    %     row keeps its y label; the box-plot key moves to the caption
    if startsWith(name, 'Fig2d')     % headroom above the spectra for the 2 x 2 key
        xlabel(ax2, 'Frequency (Hz)'); ylabel(ax2, 'log_{10} power (\muV^2/Hz)'); ylim(ax2, [-1 3.2]);
    end
    if ~panelList{k, 5}, ylabel(ax2, ''); end
    if any(strcmp(name, {'Fig2i', 'Fig2j'})), xlabel(ax2, ''); end
    % shorter titles and labels for the small panels; "95% CI" goes in the caption
    if strcmp(name, 'Fig2e')
        title(ax2, 'Genotype effect'); ylabel(ax2, ['Het ' char(8722) ' WT (log_{10} power)']);
        set(ax2, 'XTickLabelRotation', 0, 'YTick', -0.8:0.2:0.4);
    end
    if strcmp(name, 'Fig2f')
        title(ax2, ['Post ' char(8722) ' pre change']); ylabel(ax2, ['post ' char(8722) ' pre (log_{10} power)']);
        set(ax2, 'XTickLabelRotation', 0, 'YLim', [-0.15 0.15], 'YTick', -0.15:0.05:0.15);
    end
    % (6) the axes box sits at fixed margins inside the cell
    set(ax2, 'Units', 'centimeters', 'Position', [mg(1) mg(2) cellCm(1)-mg(1)-mg(3) cellCm(2)-mg(2)-mg(4)]);
    lg = findobj(f2, 'Type', 'legend');
    set(lg, 'FontName', 'Arial', 'FontSize', 7, 'ItemTokenSize', [12 8]);
    if strcmp(name, 'Fig2d4')    % 2 x 2 key, clear of the spectra; n per genotype is in the a4 key (same mice)
        set(lg, 'String', {'WT pre', 'WT post', 'Het pre', 'Het post'}, 'NumColumns', 1, ...
            'ItemTokenSize', [9 6], 'Location', 'northeast');
    end
    if strcmp(name, 'Fig2e'),  set(lg, 'ItemTokenSize', [9 6], 'Location', 'southeast'); end   % the empty corner of e
    set(f2, 'PaperUnits', 'centimeters', 'PaperSize', cellCm, 'PaperPosition', [0 0 cellCm]);
    print(f2, fullfile(panelDir, [name '.png']), '-dpng', sprintf('-r%d', figDPI));
    print(f2, fullfile(panelDir, [name '.svg']), '-dsvg');
    close(f2);
end
fprintf('%d single panels saved to %s\n', size(panelList, 1), panelDir);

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
    rows{c} = table(measure, area, string(cNames{c}), est, est - tc*se, est + tc*se, df, p, ...
        'VariableNames', {'measure','area','contrast','estimate','CI_low','CI_high','df','p'});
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

function panelLetter(fig, ax, letter)
drawnow;
pos = get(ax, 'Position');
annotation(fig, 'textbox', ...
    [max(pos(1) - 0.055, 0.005), min(pos(2) + pos(4) + 0.012, 0.975), 0.04, 0.02], ...
    'String', letter, 'FontWeight', 'bold', 'FontSize', 11, ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
end
