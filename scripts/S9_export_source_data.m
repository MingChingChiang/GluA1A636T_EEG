% S9_export_source_data.m
% -------------------------------------------------------------------------
% SOURCE DATA for every statistical panel of the manuscript, as Excel and
% as Prism-ready CSV files.
%
% WHY THIS SCRIPT EXISTS
% ----------------------
% The figure scripts compute their per-session values in memory, fit the
% models and write only the model results.  Journals (Nature Portfolio
% "Source Data") and collaborators who work in GraphPad Prism need the
% numbers behind each plotted point.  This script rebuilds those numbers
% from the intermediate files in Results/derived/, with the same steps the
% figure scripts use, and writes them next to the statistics they produced.
%
% Traces and large matrices (PSD curves, ERP waveforms, time-frequency
% maps, per-frequency wPLI spectra) are NOT exported: they stay in
% Results/derived/ and are available on request.
%
% THE CHECK THAT MAKES THE EXPORT TRUSTWORTHY
% -------------------------------------------
% Every exported table is fed back into the model of its panel, and the
% genotype estimate and p value must reproduce the statistics table that the
% figure script wrote (Results/*.csv) to within 1e-6.  For the connectivity
% panels, which use a permutation test, the Het - WT difference of the
% exported animal values must reproduce the tabulated difference.  The
% result of every comparison is written to SourceData/validation_log.csv,
% and the script stops with an error if any comparison fails.  A failure
% means the export does not match the figure; never send such files out.
%
% RUN ORDER
% ---------
% Run this script LAST, after every figure script (it reads their outputs).
% Re-run it whenever an upstream analysis changes.
%
% FIGURE NUMBERS follow manuscript v11 (2026-12-18): Fig2 resting spectra,
% Fig3 evoked potentials, Fig4 ERSP, Fig5 ITC (c, d early-window gamma ITC),
% Fig6 connectivity, Table 2 early-window gamma ITC, FigS1 post-stimulation
% spectra, FigS2 peaks, FigS3 connectivity between stimuli, FigS4 aperiodic
% slope and level (a, b pre-stimulus; c, d same-day pre vs post).
%
% INPUT   Results/derived/prestim_PSD.mat, poststim_raw_PSD.mat,
%           basal_features.mat, erp_component_features.mat, tf_features.mat,
%           connectivity_features.mat, session_table.mat,
%           ERP_features_{WT,Het}_{AEP,VEP}.mat,
%           TF_rerun_v2_{WT,Het}_{AEP,VEP}.mat
%         Results/Fig3b_early_gamma_ITC_LMEM.csv (Table 2)
%         Data/raw/Pre-Stim_Basal/PreStim_Basal_crosscheck.csv (same-day pairs)
%         Results/*.csv (the statistics tables of the figure scripts)
%
% OUTPUT  Results/SourceData/SourceData_<figure>.xlsx  one sheet per panel:
%           per-session (or per-animal) values in long format, and the
%           statistics of the panel
%         Results/SourceData/Prism/<figure>_<panel>.csv  animal means,
%           one row per group (band, area, ...), one column per animal,
%           named <genotype>_<animal>; paste into a Prism Grouped table
%           (WT columns as one data set, Het columns as the other)
%         Results/SourceData/SourceData_Metadata.xlsx  sessions and animals
%         Results/SourceData/validation_log.csv
%         Results/SourceData/README_SourceData.md
%         Earlier files are first moved to Results/SourceData/archive/<timestamp>/.
%
% Plain top-to-bottom MATLAB: no functions, no callbacks.
% -------------------------------------------------------------------------

clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

fprintf('\n=== S9: source data export ===\n\n');

tolerance = 1e-6;        % largest allowed difference to the published statistics
nBands    = size(bandEdges, 1);

% ---- 0. Output folder; earlier files are archived, never overwritten -----
outDir   = fullfile(dirResults, 'SourceData');
prismDir = fullfile(outDir, 'Prism');
if exist(outDir, 'dir')
    old = dir(outDir);
    old = old(~ismember({old.name}, {'.', '..', 'archive'}));
    if ~isempty(old)
        archiveDir = fullfile(outDir, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
        mkdir(archiveDir);
        for k = 1:numel(old)
            movefile(fullfile(outDir, old(k).name), archiveDir);
        end
        fprintf('%d earlier items moved to %s\n', numel(old), archiveDir);
    end
end
if ~exist(prismDir, 'dir'), mkdir(prismDir); end

% Every exported table is registered as one "job".  The loops at the end
% validate each job against its statistics table, write it to the Excel
% file of its figure, and write its animal means for Prism.
%   fig        figure name, e.g. 'Fig2' (one Excel file per figure)
%   sheet      Excel sheet name (max 31 characters); '' = do not write
%   data       long table, one row per observation
%   keys       columns that identify one statistical test
%   yVar       column the model was fitted on
%   formula    model formula, written with yVar
%   contrast   '' (genotype_Het coefficient), 'G_pre' or 'GxB'
%   satter     true = Satterthwaite p value (paired pre/post analysis)
%   check      'lme' (refit the model), 'meandiff' (Het mean - WT mean), 'none'
%   stats      statistics table the figure script wrote
%   estCol     estimate column in stats; pCol = p column ('' = not checked)
%   statsSheet Excel sheet name for the statistics; '' = do not write
%   prismName  file name stem for the Prism CSV; '' = none
%   prismKeys  row-defining columns of the Prism table; prismVar = value column
job0 = struct('fig', '', 'sheet', '', 'data', table(), 'keys', {{}}, 'yVar', 'value', ...
    'formula', '', 'contrast', '', 'satter', false, 'check', 'lme', 'stats', table(), ...
    'estCol', '', 'pCol', 'p', 'statsSheet', '', 'prismName', '', 'prismKeys', {{}}, 'prismVar', 'value');
jobs = job0([]);

% Animal -> cohort, taken from the session table (pre-stimulus files have no cohort).
ST = load(fullfile(dirDerived, 'session_table.mat'), 'T');
ST = ST.T;
[cohortAnimals, firstRow] = unique(string(ST.animal), 'stable');
cohortOfAnimal = string(ST.cohort(firstRow));

% =========================================================================
% FIGURE 2 a-c and SUPPLEMENTARY FIGURE S4 a, b: pre-stimulus resting state
% (Fig5pre_prestim_basal_PSD.m)
% =========================================================================
PRE = load(fullfile(dirDerived, 'prestim_PSD.mat'));
nPre = numel(PRE.sessName);

% Session identifiers, read from the session name WT138_1_2021-12-15_..._basal1
preDay  = zeros(nPre, 1);
preDate = strings(nPre, 1);
for s = 1:nPre
    tok = regexp(PRE.sessName(s), '^(?:Het|WT)\d+_(\d+)_(\d{4}-\d{2}-\d{2})_', 'tokens', 'once');
    preDay(s)  = str2double(tok{1});
    preDate(s) = tok{2};
end
preAnimal = PRE.animalID(:);
preGeno   = regexprep(preAnimal, '\d', '');
[found, loc] = ismember(preAnimal, cohortAnimals);
preCohort = strings(nPre, 1);
preCohort(found) = cohortOfAnimal(loc(found));
fprintf('Fig. 2 pre-stimulus: %d sessions, %d animals (cohort found for %d of %d sessions)\n', ...
    nPre, numel(unique(preAnimal)), sum(found), nPre);
preIds = table(PRE.sessName(:), preAnimal, preGeno, preCohort, preDay, preDate, ...
    'VariableNames', {'session', 'animal', 'genotype', 'cohort', 'recordingDay', 'date'});

% (b) band power, all eight channels averaged
D = table();
for b = 1:nBands
    T = preIds;
    T.band  = repmat(string(bandNames{b}), nPre, 1);
    T.value = PRE.bandPowerAvg(:, b);
    D = [D; T]; %#ok<AGROW>
end
D.unit = repmat("log10 uV^2/Hz", height(D), 1);
j = job0; j.fig = 'Fig2'; j.sheet = 'bandpower_allch_sessions'; j.data = D; j.keys = {'band'};
j.formula = 'value ~ genotype + (1|animal)';
j.stats = readtable(fullfile(dirResults, 'Fig5pre_b_bandpower_allchannels_LMEM.csv'), 'TextType', 'string');
j.estCol = 'estimate_Het_minus_WT'; j.statsSheet = 'bandpower_allch_stats';
j.prismName = 'bandpower_allch'; j.prismKeys = {'band'};
jobs(end+1) = j;

% (c) band power per area (the two hemispheres of an area averaged)
D = table();
for a = 1:4
    for b = 1:nBands
        T = preIds;
        T.area  = repmat(string(areaNames{a}), nPre, 1);
        T.band  = repmat(string(bandNames{b}), nPre, 1);
        T.value = mean(PRE.bandPower(:, areaChannels.(areaNames{a}), b), 2);
        D = [D; T]; %#ok<AGROW>
    end
end
D.unit = repmat("log10 uV^2/Hz", height(D), 1);
j = job0; j.fig = 'Fig2'; j.sheet = 'bandpower_area_sessions'; j.data = D; j.keys = {'band', 'area'};
j.formula = 'value ~ genotype + (1|animal)';
j.stats = readtable(fullfile(dirResults, 'Fig5pre_c_bandpower_perarea_LMEM.csv'), 'TextType', 'string');
j.estCol = 'estimate_Het_minus_WT'; j.statsSheet = 'bandpower_area_stats';
j.prismName = 'bandpower_area'; j.prismKeys = {'area', 'band'};
jobs(end+1) = j;

% (d, e) aperiodic slope and level at 55 Hz per area (offset kept for reference)
apVals  = {PRE.apSlopeArea, PRE.apLevel55Area, PRE.apOffsetArea};
apNames = {'slope', 'level55', 'offset'};
apUnits = {'log10 power per log10 Hz', 'log10 uV^2/Hz at 55 Hz', 'log10 uV^2/Hz at 1 Hz'};
D = table();
for m = 1:3
    for a = 1:4
        T = preIds;
        T.measure = repmat(string(apNames{m}), nPre, 1);
        T.area    = repmat(string(areaNames{a}), nPre, 1);
        T.value   = apVals{m}(:, a);
        T.unit    = repmat(string(apUnits{m}), nPre, 1);
        D = [D; T]; %#ok<AGROW>
    end
end
j = job0; j.fig = 'FigS4'; j.sheet = 'aperiodic_sessions'; j.data = D; j.keys = {'measure', 'area'};
j.formula = 'value ~ genotype + (1|animal)';
j.stats = readtable(fullfile(dirResults, 'Fig5pre_d_aperiodic_LMEM.csv'), 'TextType', 'string');
j.estCol = 'estimate_Het_minus_WT'; j.statsSheet = 'aperiodic_stats';
j.prismName = 'aperiodic'; j.prismKeys = {'measure', 'area'};
jobs(end+1) = j;

% =========================================================================
% FIGURE 2 d-f (band power) and SUPPLEMENTARY FIGURE S4 c, d (slope, level):
% same-day pre- vs post-stimulation pairs (Fig5prepost_paired_PSD.m)
% The pairs are rebuilt exactly as in that script.
% =========================================================================
dirPre = fullfile(dirRaw, 'Pre-Stim_Basal');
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
pairPreName = extractAfter(X.moved_to(preRows), "/");
pairPostDir = fullfile(dirPre, X.folder(postRows));
pairGeno    = X.genotype(preRows);
pairAnimal  = pairGeno + X.animal(preRows);
pairDay     = dayKey(preRows);
[~, preIdx] = ismember(pairPreName, PRE.sessName);
assert(all(preIdx > 0), 'a paired pre session is missing from prestim_PSD.mat');
Q = load(fullfile(dirDerived, 'poststim_raw_PSD.mat'));
assert(isequal(Q.postDir, pairPostDir), 'the same-day pair list differs from poststim_raw_PSD.mat');
fprintf('Fig. 2 same-day pairs: %d pairs, %d animals\n', nPairs, numel(unique(pairAnimal)));

% Spectral measures of the 2 x nPairs recordings (pre rows first, then post)
LA = cat(1, PRE.logPSD(preIdx, :, :), Q.logPSD);
faxis = PRE.faxis;
nRec = size(LA, 1);
bpPair = nan(nRec, nBands);
for b = 1:nBands
    fIn = faxis >= bandEdges(b, 1) & faxis <= bandEdges(b, 2);
    bpPair(:, b) = mean(log10(mean(10.^LA(:, :, fIn), 3)), 2);
end
fitRange = faxis >= 30 & faxis <= 100 & ~(faxis > 55 & faxis < 65);
xFit = log10(faxis(fitRange))';
slopeCh = nan(nRec, 8); offsetCh = nan(nRec, 8);
for s = 1:nRec
    for ch = 1:8
        p = polyfit(xFit, squeeze(LA(s, ch, fitRange)), 1);
        slopeCh(s, ch) = p(1); offsetCh(s, ch) = p(2);
    end
end
pairIds = table([pairGeno; pairGeno], [pairAnimal; pairAnimal], [pairDay; pairDay], ...
    [repmat("pre", nPairs, 1); repmat("post", nPairs, 1)], ...
    [PRE.sessName(preIdx); X.folder(postRows)], ...
    'VariableNames', {'genotype', 'animal', 'day', 'block', 'recording'});
D = table();
for b = 1:nBands
    T = pairIds;
    T.measure = repmat("bandpower_" + bandNames{b}, nRec, 1);
    T.area    = repmat("all", nRec, 1);
    T.value   = bpPair(:, b);
    T.unit    = repmat("log10 uV^2/Hz", nRec, 1);
    D = [D; T]; %#ok<AGROW>
end
fc = sqrt(30 * 100);
for m = 1:3
    for a = 1:4
        chs = areaChannels.(areaNames{a});
        sl = mean(slopeCh(:, chs), 2); of = mean(offsetCh(:, chs), 2);
        if m == 1
            v = sl; nm = "slope"; un = "log10 power per log10 Hz";
        elseif m == 2
            v = of; nm = "offset"; un = "log10 uV^2/Hz at 1 Hz";
        else
            v = of + sl * log10(fc); nm = "level55"; un = "log10 uV^2/Hz at 55 Hz";
        end
        T = pairIds;
        T.measure = repmat(nm, nRec, 1);
        T.area    = repmat(string(areaNames{a}), nRec, 1);
        T.value   = v;
        T.unit    = repmat(un, nRec, 1);
        D = [D; T]; %#ok<AGROW>
    end
end
statsPair = readtable(fullfile(dirResults, 'Fig5prepost_A_paired_rawraw_contrasts.csv'), 'TextType', 'string');
% band power -> Fig. 2 d-f; slope, offset and level -> Fig. S4 c, d
pairFig = {'Fig2', 'FigS4'};
for f = 1:2
    isBp  = startsWith(D.measure, "bandpower");
    isBpS = startsWith(statsPair.measure, "bandpower");
    if f == 2, isBp = ~isBp; isBpS = ~isBpS; end
    Df = D(isBp, :); Sf = statsPair(isBpS, :);
    j = job0; j.fig = pairFig{f}; j.sheet = 'prepost_pairs_sessions'; j.data = Df; j.keys = {'measure', 'area'};
    j.formula = 'value ~ genotype*block + (1|animal) + (1|day)'; j.contrast = 'G_pre'; j.satter = true;
    j.stats = Sf(Sf.contrast == "G_pre", :); j.estCol = 'estimate';
    j.prismName = 'prepost_pairs'; j.prismKeys = {'measure', 'area', 'block'};
    jobs(end+1) = j; %#ok<SAGROW>
    % the same table, checked a second time on the genotype x block interaction
    j.sheet = ''; j.contrast = 'GxB'; j.stats = Sf(Sf.contrast == "GxB", :); j.prismName = '';
    jobs(end+1) = j; %#ok<SAGROW>
    % all five contrasts in one statistics sheet
    j = job0; j.fig = pairFig{f}; j.check = 'none'; j.stats = Sf; j.statsSheet = 'prepost_pairs_stats';
    jobs(end+1) = j; %#ok<SAGROW>
end

% =========================================================================
% FIGURE 3 (window means) and SUPPLEMENTARY FIGURE S2 (peaks)
% Fig2_AEP_VEP.m and FigS4_peak_censoring.m
% =========================================================================
winDef = struct( ...
    'AEP', {{'EarlyMean',  20,  80; 'LateMean',  100, 250}}, ...
    'VEP', {{'EarlyMean',  40, 140; 'LateMean',  150, 300; 'OffsetMean', 540, 640}});
datasets = {'AEP', 'VEP'};
Dwin = table(); Dp2 = table();
for d = 1:2
    ds = datasets{d};
    for g = 1:2
        S = load(fullfile(dirDerived, sprintf('ERP_features_%s_%s.mat', genoNames{g}, ds)), 'erp', 'tERP', 'sessionInfo');
        tms = S.tERP * 1000;
        info = S.sessionInfo;
        nS = height(info);
        ids = table(repmat(string(ds), nS, 1), string(info.genotype), string(info.animal), string(info.cohort), ...
            info.dayIndex, string(info.date), string(info.dayKey), string(info.file), ...
            'VariableNames', {'dataset', 'genotype', 'animal', 'cohort', 'recordingDay', 'date', 'dayKey', 'file'});
        wd = winDef.(ds);
        for a = 1:4
            wave = double(squeeze(mean(S.erp(:, areaChannels.(areaNames{a}), :), 2)));   % sessions x samples, as double like the figure script
            for w = 1:size(wd, 1)
                inWin = tms >= wd{w, 2} & tms <= wd{w, 3};
                T = ids;
                T.window   = repmat(string(wd{w, 1}), nS, 1);
                T.tStart_ms = repmat(wd{w, 2}, nS, 1);
                T.tEnd_ms   = repmat(wd{w, 3}, nS, 1);
                T.area     = repmat(string(areaNames{a}), nS, 1);
                T.value    = mean(wave(:, inWin), 2);
                T.unit     = repmat("uV", nS, 1);
                Dwin = [Dwin; T]; %#ok<AGROW>
            end
            % Fig. S2d, e: the visual P2 measured as the maximum inside 100-300 ms
            if strcmp(ds, 'VEP')
                inSearch = tms >= 100 & tms <= 300;
                tSearch = tms(inSearch);
                [~, ix] = max(wave(:, inSearch), [], 2);
                T = ids;
                T.area  = repmat(string(areaNames{a}), nS, 1);
                T.value = tSearch(ix(:))';
                T.value = T.value(:);
                T.atLowerEdge = T.value <= 100 + 10;
                T.unit  = repmat("ms", nS, 1);
                Dp2 = [Dp2; T]; %#ok<AGROW>
            end
        end
        clear S
    end
end
statsWin = readtable(fullfile(dirResults, 'Fig2_ERP_windowmean_LMEM.csv'), 'TextType', 'string');
j = job0; j.fig = 'Fig3'; j.sheet = 'windowmean_sessions'; j.data = Dwin; j.keys = {'dataset', 'window', 'area'};
j.formula = 'value ~ genotype + cohort + (1|animal)';
j.stats = statsWin; j.estCol = 'estimate'; j.statsSheet = 'windowmean_stats';
j.prismName = 'windowmean'; j.prismKeys = {'dataset', 'window', 'area'};
jobs(end+1) = j;
for d = 1:2
    j = job0; j.fig = 'Fig3'; j.check = 'none';
    j.stats = readtable(fullfile(dirResults, sprintf('Fig2_%s_timeresolved_LMEM.csv', datasets{d})), 'TextType', 'string');
    j.statsSheet = sprintf('%s_timeresolved_stats', datasets{d});
    jobs(end+1) = j; %#ok<SAGROW>
end

% Fig. S2c: peak amplitude and latency of each component (erp_component_features.mat)
E = load(fullfile(dirDerived, 'erp_component_features.mat'));
Dpk = table(); statsPk = table();
for d = 1:2
    ds = datasets{d}; F = E.(ds);
    info = F.info; nS = height(info);
    ids = table(repmat(string(ds), nS, 1), string(info.genotype), string(info.animal), string(info.cohort), ...
        info.dayIndex, string(info.date), string(info.dayKey), ...
        'VariableNames', {'dataset', 'genotype', 'animal', 'cohort', 'recordingDay', 'date', 'dayKey'});
    for m = 1:2
        if m == 1, vals = F.ampArea; nm = "amplitude"; un = "uV"; else, vals = F.latArea; nm = "latency"; un = "ms"; end
        for c = 1:numel(F.compNames)
            for a = 1:4
                T = ids;
                T.measure   = repmat(nm, nS, 1);
                T.component = repmat(string(F.compNames{c}), nS, 1);
                T.searchStart_ms = repmat(F.compWindows(c, 1), nS, 1);
                T.searchEnd_ms   = repmat(F.compWindows(c, 2), nS, 1);
                T.area  = repmat(string(areaNames{a}), nS, 1);
                T.value = vals(:, a, c);
                T.unit  = repmat(un, nS, 1);
                Dpk = [Dpk; T]; %#ok<AGROW>
            end
        end
    end
    R = readtable(fullfile(dirResults, sprintf('Fig2_%s_components_area_LMEM.csv', ds)), 'TextType', 'string');
    R = addvars(R, repmat(string(ds), height(R), 1), 'Before', 1, 'NewVariableNames', 'dataset');
    statsPk = [statsPk; R]; %#ok<AGROW>
end
j = job0; j.fig = 'FigS2'; j.sheet = 'peaks_sessions'; j.data = Dpk; j.keys = {'dataset', 'measure', 'component', 'area'};
j.formula = 'value ~ genotype + cohort + (1|animal)';
j.stats = statsPk; j.estCol = 'estimate_Het_minus_WT'; j.statsSheet = 'peaks_stats';
j.prismName = 'peaks'; j.prismKeys = {'dataset', 'measure', 'component', 'area'};
jobs(end+1) = j;

% Fig. S2d, e: P2 latency per session; checked against the summary table below
statsP2 = readtable(fullfile(dirResults, 'FigS4_peak_censoring.csv'), 'TextType', 'string');
j = job0; j.fig = 'FigS2'; j.sheet = 'P2_latency_sessions'; j.data = Dp2; j.check = 'none';
j.stats = statsP2; j.statsSheet = 'P2_censoring_summary';
j.prismName = 'P2_latency'; j.prismKeys = {'area'};
jobs(end+1) = j;

% =========================================================================
% FIGURE 4 (ERSP) and FIGURE 5 (ITC): time-frequency, primary wavelet
% setting C15 (Fig3_ERSP_ITC.m)
% =========================================================================
TFF = load(fullfile(dirDerived, 'tf_features.mat'));   % C15 = no file-name suffix
Dtf = table(); statsTf = table();
for d = 1:2
    ds = datasets{d}; F = TFF.(ds);
    info = F.info; nS = height(info);
    ids = table(repmat(string(ds), nS, 1), string(info.genotype), string(info.animal), string(info.cohort), ...
        info.dayIndex, string(info.date), string(info.dayKey), ...
        'VariableNames', {'dataset', 'genotype', 'animal', 'cohort', 'recordingDay', 'date', 'dayKey'});
    for m = 1:2
        if m == 1, vals = F.erspBand; nm = "ERSP"; un = "dB vs -1000 to -200 ms";
        else,      vals = F.itcBand;  nm = "ITC";  un = "ITC (0-1)"; end
        for a = 1:4
            for b = 1:nBands
                T = ids;
                T.measure = repmat(nm, nS, 1);
                T.area    = repmat(string(areaNames{a}), nS, 1);
                T.band    = repmat(string(bandNames{b}), nS, 1);
                T.window  = repmat(sprintf("%d-%d ms", F.evokedWin(1), F.evokedWin(2)), nS, 1);
                T.value   = vals(:, a, b);
                T.unit    = repmat(un, nS, 1);
                Dtf = [Dtf; T]; %#ok<AGROW>
            end
        end
    end
    R = readtable(fullfile(dirResults, sprintf('Fig3_%s_ERSP_ITC_band_area_LMEM.csv', ds)), 'TextType', 'string');
    R = addvars(R, repmat(string(ds), height(R), 1), 'Before', 1, 'NewVariableNames', 'dataset');
    statsTf = [statsTf; R]; %#ok<AGROW>
end
tfFig = {'Fig4', 'Fig5'}; tfMeasure = ["ERSP", "ITC"];
statsClusters = readtable(fullfile(dirResults, 'Fig3_map_clusters.csv'), 'TextType', 'string');
for f = 1:2
    j = job0; j.fig = tfFig{f}; j.sheet = 'band_area_sessions';
    j.data = Dtf(Dtf.measure == tfMeasure(f), :); j.keys = {'dataset', 'measure', 'area', 'band'};
    j.formula = 'value ~ genotype + cohort + (1|animal)';
    j.stats = statsTf(statsTf.measure == tfMeasure(f), :); j.estCol = 'estimate_Het_minus_WT'; j.statsSheet = 'band_area_stats';
    j.prismName = 'band_area'; j.prismKeys = {'dataset', 'measure', 'area', 'band'};
    jobs(end+1) = j; %#ok<SAGROW>
    j = job0; j.fig = tfFig{f}; j.check = 'none';
    j.stats = statsClusters(statsClusters.measure == tfMeasure(f), :);
    j.statsSheet = 'map_clusters_stats';
    jobs(end+1) = j; %#ok<SAGROW>
end

% Fig. 5c, d and Table 2: early-window gamma ITC, C15, rebuilt from the TF_rerun_v2 files
earlyWin = struct('AEP', [0 80], 'VEP', [0 140]);
gammaIdx = find(contains(bandNames, 'amma'));
Dei = table();
for d = 1:2
    ds = datasets{d};
    for g = 1:2
        S = load(fullfile(dirDerived, sprintf('TF_rerun_v2_%s_%s.mat', genoNames{g}, ds)), 'itc', 'tOut', 'freqs', 'sessionInfo', 'vNames');
        v = find(strcmp(S.vNames, 'C15'));
        itcV = S.itc(:, :, :, :, v);      % single, averaged in single as in Fig3_ERSP_ITC.m
        tSel = S.tOut * 1000 >= earlyWin.(ds)(1) & S.tOut * 1000 <= earlyWin.(ds)(2);
        info = S.sessionInfo; nS = height(info);
        ids = table(repmat(string(ds), nS, 1), string(info.genotype), string(info.animal), string(info.cohort), ...
            info.dayIndex, string(info.date), string(info.dayKey), ...
            'VariableNames', {'dataset', 'genotype', 'animal', 'cohort', 'recordingDay', 'date', 'dayKey'});
        for a = 1:4
            for bb = 1:numel(gammaIdx)
                b = gammaIdx(bb);
                fSel = S.freqs >= bandEdges(b, 1) & S.freqs <= bandEdges(b, 2);
                T = ids;
                T.area   = repmat(string(areaNames{a}), nS, 1);
                T.band   = repmat(string(bandNames{b}), nS, 1);
                T.window = repmat(sprintf("%d-%d ms", earlyWin.(ds)(1), earlyWin.(ds)(2)), nS, 1);
                T.value  = double(mean(itcV(:, areaChannels.(areaNames{a}), fSel, tSel), [2 3 4]));
                T.itc_atanh = atanh(T.value);
                Dei = [Dei; T]; %#ok<AGROW>
            end
        end
        clear S itcV
    end
end
j = job0; j.fig = 'Fig5'; j.sheet = 'early_gamma_ITC_sessions'; j.data = Dei; j.keys = {'dataset', 'area', 'band'};
j.yVar = 'itc_atanh'; j.formula = 'itc_atanh ~ genotype + cohort + (1|animal)';
j.stats = readtable(fullfile(dirResults, 'Fig3f_early_gamma_ITC.csv'), 'TextType', 'string');
j.estCol = 'estimate_atanh'; j.statsSheet = 'early_gamma_ITC_stats';
j.prismName = 'early_gamma_ITC'; j.prismKeys = {'dataset', 'area', 'band'};
jobs(end+1) = j;
% Table 2 (Fig3b_early_gamma_ITC.m): the same contrasts with the raw-ITC
% estimate and the 95% CI on the atanh scale.  Checked against the Fig. 5c, d
% statistics in the VALIDATION section below.
statsT2 = readtable(fullfile(dirResults, 'Fig3b_early_gamma_ITC_LMEM.csv'), 'TextType', 'string');
j = job0; j.fig = 'Table2'; j.check = 'none'; j.stats = statsT2; j.statsSheet = 'early_gamma_ITC_stats';
jobs(end+1) = j;

% =========================================================================
% FIGURE 6 (AEP, VEP) and SUPPLEMENTARY FIGURE S3 (between stimuli)
% Fig4_connectivity.m: band-mean wPLI of each area pair, one value per animal
% =========================================================================
CF = load(fullfile(dirDerived, 'connectivity_features.mat'), 'store', 'areaPairIdx', 'areaPairNames');
statsConn = readtable(fullfile(dirResults, 'Fig4_wPLI_cluster_area.csv'), 'TextType', 'string');
areaOfChannel = zeros(1, 8);
for ch = 1:8, areaOfChannel(ch) = find(strcmp(areaNames, chanArea{ch})); end
conds = {'AEP', 'VEP', 'Between'};
condFig = {'Fig6', 'Fig6', 'FigS3'};
condWin = {'0 to 500 ms after stimulus onset', '0 to 500 ms after stimulus onset', '-1500 to -100 ms before onset (AEP and VEP sessions pooled)'};
for c = 1:3
    S = CF.store.(conds{c});
    nAn = numel(S.animals);
    nSessAnimal = zeros(nAn, 1);
    for k = 1:nAn, nSessAnimal(k) = sum(string(S.info.animal) == S.animals(k)); end
    Dc = table();
    for k = 1:size(CF.areaPairIdx, 1)
        a1 = CF.areaPairIdx(k, 1); a2 = CF.areaPairIdx(k, 2);
        members = [];
        for p = 1:size(S.pairList, 1)
            pa = sort([areaOfChannel(S.pairList(p, 1)), areaOfChannel(S.pairList(p, 2))]);
            if isequal(pa, sort([a1 a2])), members(end+1) = p; end %#ok<SAGROW>
        end
        spec = squeeze(mean(S.wpli(:, members, :), 2));       % animals x frequencies
        for b = 1:nBands
            fSel = S.fAxis >= bandEdges(b, 1) & S.fAxis <= bandEdges(b, 2);
            T = table(repmat(string(conds{c}), nAn, 1), repmat(CF.areaPairNames(k), nAn, 1), ...
                repmat(string(bandNames{b}), nAn, 1), S.geno(:), S.animals(:), nSessAnimal, ...
                mean(spec(:, fSel), 2), repmat("wPLI (0-1)", nAn, 1), repmat(string(condWin{c}), nAn, 1), ...
                'VariableNames', {'condition', 'connection', 'band', 'genotype', 'animal', 'nSessions', 'value', 'unit', 'window'});
            Dc = [Dc; T]; %#ok<AGROW>
        end
    end
    j = job0; j.fig = condFig{c}; j.sheet = sprintf('wPLI_%s_animals', conds{c}); j.data = Dc;
    j.keys = {'condition', 'connection', 'band'}; j.check = 'meandiff';
    j.stats = statsConn(statsConn.condition == conds{c}, :);
    j.estCol = 'delta_wPLI_Het_minus_WT'; j.pCol = '';
    j.statsSheet = sprintf('wPLI_%s_stats', conds{c});
    j.prismName = sprintf('wPLI_%s', conds{c}); j.prismKeys = {'connection', 'band'};
    jobs(end+1) = j; %#ok<SAGROW>
end

% =========================================================================
% SUPPLEMENTARY FIGURE S1: post-stimulation resting state (Fig5_basal_PSD.m)
% =========================================================================
BF = load(fullfile(dirDerived, 'basal_features.mat'));
Tb = BF.Tb; nB = height(Tb);
bIds = table(string(Tb.file), string(Tb.animal), string(Tb.genotype), string(Tb.cohort), Tb.dayIndex, string(Tb.date), string(Tb.dayKey), ...
    'VariableNames', {'file', 'animal', 'genotype', 'cohort', 'recordingDay', 'date', 'dayKey'});
fprintf('Fig. S1 post-stimulation: %d sessions, %d animals\n', nB, numel(unique(bIds.animal)));
D = table();
for b = 1:nBands
    T = bIds; T.band = repmat(string(bandNames{b}), nB, 1); T.value = BF.bandPowerAvg(:, b);
    D = [D; T]; %#ok<AGROW>
end
D.unit = repmat("log10 uV^2/Hz", height(D), 1);
j = job0; j.fig = 'FigS1'; j.sheet = 'bandpower_allch_sessions'; j.data = D; j.keys = {'band'};
j.formula = 'value ~ genotype + cohort + (1|animal)';
j.stats = readtable(fullfile(dirResults, 'Fig5b_bandpower_allchannels_LMEM.csv'), 'TextType', 'string');
j.estCol = 'estimate_Het_minus_WT'; j.statsSheet = 'bandpower_allch_stats';
j.prismName = 'bandpower_allch'; j.prismKeys = {'band'};
jobs(end+1) = j;
D = table();
for a = 1:4
    for b = 1:nBands
        T = bIds;
        T.area  = repmat(string(areaNames{a}), nB, 1);
        T.band  = repmat(string(bandNames{b}), nB, 1);
        T.value = mean(BF.bandPower(:, areaChannels.(areaNames{a}), b), 2);
        D = [D; T]; %#ok<AGROW>
    end
end
D.unit = repmat("log10 uV^2/Hz", height(D), 1);
j = job0; j.fig = 'FigS1'; j.sheet = 'bandpower_area_sessions'; j.data = D; j.keys = {'band', 'area'};
j.formula = 'value ~ genotype + cohort + (1|animal)';
j.stats = readtable(fullfile(dirResults, 'Fig5c_bandpower_perarea_LMEM.csv'), 'TextType', 'string');
j.estCol = 'estimate_Het_minus_WT'; j.statsSheet = 'bandpower_area_stats';
j.prismName = 'bandpower_area'; j.prismKeys = {'area', 'band'};
jobs(end+1) = j;
apVals = {BF.apSlopeArea, BF.apLevel55Area, BF.apOffsetArea};
D = table();
for m = 1:3
    for a = 1:4
        T = bIds;
        T.measure = repmat(string(apNames{m}), nB, 1);
        T.area    = repmat(string(areaNames{a}), nB, 1);
        T.value   = apVals{m}(:, a);
        T.unit    = repmat(string(apUnits{m}), nB, 1);
        D = [D; T]; %#ok<AGROW>
    end
end
statsS1ap = readtable(fullfile(dirResults, 'Fig5d_aperiodic_LMEM.csv'), 'TextType', 'string');
j = job0; j.fig = 'FigS1'; j.sheet = 'aperiodic_sessions'; j.data = D; j.keys = {'measure', 'area'};
j.formula = 'value ~ genotype + cohort + (1|animal)';
j.stats = statsS1ap; j.estCol = 'estimate_Het_minus_WT'; j.statsSheet = 'aperiodic_stats';
j.prismName = 'aperiodic'; j.prismKeys = {'measure', 'area'};
jobs(end+1) = j;

% =========================================================================
% VALIDATION: every exported table must reproduce its statistics table
% =========================================================================
fprintf('\nValidating %d tables against the published statistics...\n', numel(jobs));
valLog = table();
for jj = 1:numel(jobs)
    j = jobs(jj);
    if strcmp(j.check, 'none'), continue; end
    D = j.data;
    % model copy with categorical predictors (WT, pre = reference levels)
    M = D;
    M.(j.yVar) = double(M.(j.yVar));
    M.genotype = categorical(M.genotype, {'WT', 'Het'});
    M.animal   = categorical(M.animal);
    if ismember('cohort', M.Properties.VariableNames), M.cohort = categorical(M.cohort); end
    if ismember('day',    M.Properties.VariableNames), M.day    = categorical(M.day);    end
    if ismember('block',  M.Properties.VariableNames), M.block  = categorical(M.block, {'pre', 'post'}); end

    [G, K] = findgroups(D(:, j.keys));
    nTests = max(G); dEst = nan(nTests, 1); dP = nan(nTests, 1); nMatch = zeros(nTests, 1);
    for gi = 1:nTests
        if strcmp(j.check, 'lme')
            lme = fitlme(M(G == gi, :), j.formula);
            nm  = lme.Coefficients.Name;
            if strcmp(j.contrast, 'GxB'), h = double(strcmp(nm, 'genotype_Het:block_post'))';
            else,                         h = double(strcmp(nm, 'genotype_Het'))'; end
            est = h * lme.fixedEffects;
            if j.satter
                pv = coefTest(lme, h, 0, 'DFMethod', 'satterthwaite');
            else
                pv = lme.Coefficients.pValue(h == 1);
            end
        else    % 'meandiff'
            sub = D(G == gi, :);
            est = mean(sub.value(sub.genotype == "Het")) - mean(sub.value(sub.genotype == "WT"));
            pv  = NaN;
        end
        row = true(height(j.stats), 1);
        for k = 1:numel(j.keys)
            row = row & string(j.stats.(j.keys{k})) == string(K.(j.keys{k})(gi));
        end
        nMatch(gi) = sum(row);
        if nMatch(gi) == 1
            dEst(gi) = abs(est - j.stats.(j.estCol)(row));
            if ~isempty(j.pCol), dP(gi) = abs(pv - j.stats.(j.pCol)(row)); end
        end
    end
    pass = all(nMatch == 1) && max(dEst) < tolerance && (isempty(j.pCol) || max(dP) < tolerance);
    label = string(j.fig) + " / " + string(j.sheet);
    if isempty(j.sheet), label = label + "(" + string(j.contrast) + ")"; end
    valLog = [valLog; table(label, string(j.check), string(j.contrast), nTests, sum(nMatch ~= 1), ...
        max(dEst), max(dP), pass, 'VariableNames', ...
        {'table', 'check', 'contrast', 'nTests', 'nUnmatched', 'maxAbsDiffEstimate', 'maxAbsDiffP', 'pass'})]; %#ok<AGROW>
    fprintf('  %-45s %3d tests  max|d est| %.1e  max|d p| %.1e  %s\n', label, nTests, max(dEst), max(dP), ...
        string(pass));
end

% Fig. S2d, e: medians and edge counts must match the summary table
for a = 1:4
    for g = 1:2
        sel = Dp2.area == areaNames{a} & Dp2.genotype == genoNames{g};
        row = statsP2.area == areaNames{a} & statsP2.genotype == genoNames{g};
        dMed  = abs(median(Dp2.value(sel)) - statsP2.medianLatency_ms(row));
        dEdge = abs(sum(Dp2.atLowerEdge(sel)) - statsP2.nAtLowerEdge(row));
        pass = sum(row) == 1 && dMed < tolerance && dEdge == 0 && sum(sel) == statsP2.nSessions(row);
        valLog = [valLog; table("FigS2 / P2_latency_sessions " + areaNames{a} + " " + genoNames{g}, ...
            "median", "", 1, double(sum(row) ~= 1), dMed, NaN, pass, 'VariableNames', ...
            {'table', 'check', 'contrast', 'nTests', 'nUnmatched', 'maxAbsDiffEstimate', 'maxAbsDiffP', 'pass'})]; %#ok<AGROW>
    end
end
% Table 2 must agree with the Fig. 5c, d statistics (same data and model,
% computed by two scripts; single-precision averaging in a different order
% leaves differences of the order of 1e-6, hence the looser tolerance)
statsF5 = readtable(fullfile(dirResults, 'Fig3f_early_gamma_ITC.csv'), 'TextType', 'string');
dT2 = nan(height(statsT2), 2);
for r = 1:height(statsT2)
    row = statsF5.dataset == statsT2.dataset(r) & statsF5.area == statsT2.area(r) & statsF5.band == statsT2.band(r);
    if sum(row) == 1
        dT2(r, :) = [abs(statsT2.estimate_atanh(r) - statsF5.estimate_atanh(row)), abs(statsT2.pValue(r) - statsF5.p(row))];
    end
end
valLog = [valLog; table("Table2 / early_gamma_ITC_stats vs Fig5c,d", "crosscheck", "", height(statsT2), ...
    sum(isnan(dT2(:, 1))), max(dT2(:, 1)), max(dT2(:, 2)), all(~isnan(dT2(:))) && max(dT2(:)) < 1e-4, ...
    'VariableNames', {'table', 'check', 'contrast', 'nTests', 'nUnmatched', 'maxAbsDiffEstimate', 'maxAbsDiffP', 'pass'})];
writetable(valLog, fullfile(outDir, 'validation_log.csv'));
assert(all(valLog.pass), ['Source data do NOT reproduce the published statistics; see ' ...
    fullfile(outDir, 'validation_log.csv') '. Nothing should be sent out.']);
fprintf('All %d checks passed.\n\n', height(valLog));

% =========================================================================
% WRITE: one Excel file per figure, and the Prism tables
% =========================================================================
for jj = 1:numel(jobs)
    j = jobs(jj);
    xlsxFile = fullfile(outDir, ['SourceData_' j.fig '.xlsx']);
    if ~isempty(j.sheet)
        assert(strlength(j.sheet) <= 31, 'sheet name too long: %s', j.sheet);
        writetable(j.data, xlsxFile, 'Sheet', j.sheet);
    end
    if ~isempty(j.statsSheet)
        assert(strlength(j.statsSheet) <= 31, 'sheet name too long: %s', j.statsSheet);
        writetable(j.stats, xlsxFile, 'Sheet', j.statsSheet);
    end
    if ~isempty(j.prismName)
        % animal means, then one row per group and one column per animal
        D = j.data;
        [Ga, Ka] = findgroups(D(:, [j.prismKeys, {'genotype', 'animal'}]));
        Ka.value = splitapply(@mean, D.(j.prismVar), Ga);
        animals = unique(Ka(:, {'genotype', 'animal'}));
        animals.order = double(animals.genotype == "Het");         % WT columns first
        animals = sortrows(animals, {'order', 'animal'});
        % rows in the order of the sheet (delta to high gamma, PFC to VC), not alphabetical
        rowKeys = unique(D(:, j.prismKeys), 'stable');
        [~, rowIdx] = ismember(Ka(:, j.prismKeys), rowKeys);
        W = nan(height(rowKeys), height(animals));
        for r = 1:height(Ka)
            col = find(animals.genotype == Ka.genotype(r) & animals.animal == Ka.animal(r));
            W(rowIdx(r), col) = Ka.value(r);
        end
        colNames = cellstr(animals.genotype + "_" + animals.animal)';
        P = [rowKeys, array2table(W, 'VariableNames', colNames)];
        writetable(P, fullfile(prismDir, sprintf('%s_%s.csv', j.fig, j.prismName)));
    end
end

% Metadata: every session and every animal
writetable(ST(:, {'dataset', 'genotype', 'animal', 'cohort', 'dayIndex', 'date', 'dayKey', 'file'}), ...
    fullfile(outDir, 'SourceData_Metadata.xlsx'), 'Sheet', 'sessions_stimulus_poststim');
writetable(preIds, fullfile(outDir, 'SourceData_Metadata.xlsx'), 'Sheet', 'sessions_prestimulus');
Ga = findgroups(ST.animal, ST.dataset);
Ka = table();
[Ka.animal, Ka.dataset] = splitapply(@(x, y) deal(x(1), y(1)), string(ST.animal), string(ST.dataset), Ga);
Ka.nSessions = splitapply(@numel, ST.dayIndex, Ga);
nTab = unstack(Ka, 'nSessions', 'dataset');
[~, loc] = ismember(nTab.animal, cohortAnimals);
nTab = addvars(nTab, regexprep(nTab.animal, '\d', ''), cohortOfAnimal(loc), 'After', 'animal', ...
    'NewVariableNames', {'genotype', 'cohort'});
writetable(nTab, fullfile(outDir, 'SourceData_Metadata.xlsx'), 'Sheet', 'animals_nSessions');

% =========================================================================
% README
% =========================================================================
L = {};
L{end+1} = '# Source data: Gria1 A636T mouse EEG';
L{end+1} = '';
L{end+1} = sprintf('Generated by `scripts/S9_export_source_data.m` on %s. Do not edit by hand: re-run the script.', ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
L{end+1} = '';
L{end+1} = 'Figure and table numbers follow manuscript v11 (2026-12-18). Every evoked-response value excludes the all-zero first trial of each visual (VEP) session, which `S1_extract_ERP_features.m`, `S1b_TF_rerun.m` and `S2_extract_connectivity_spectra.m` drop as a flat trial.';
L{end+1} = '';
L{end+1} = '## Files';
L{end+1} = '- `SourceData_<figure>.xlsx` (and `SourceData_Table2.xlsx`): one sheet per plotted measure. `*_sessions` / `*_animals` sheets hold the values behind the plot in long format (one row per session, or per animal for connectivity); `*_stats` sheets hold the statistics drawn on the panel.';
L{end+1} = '- `Prism/<figure>_<measure>.csv`: animal means (sessions of one animal averaged), one row per group, one column per animal (`WT_<id>`, `Het_<id>`). In Prism, create a Grouped table with replicate subcolumns and paste the WT columns into data set A and the Het columns into data set B.';
L{end+1} = '- `SourceData_Metadata.xlsx`: every recording session and the number of sessions per animal.';
L{end+1} = '- `validation_log.csv`: proof that the exported values reproduce the published statistics (refit of each model; tolerance 1e-6).';
L{end+1} = '';
L{end+1} = '## Statistics (read before re-analysing in Prism)';
L{end+1} = 'Every p and q value in the manuscript comes from a linear mixed-effects model fitted to the SESSION-level values, with a random intercept per animal (sessions are repeated measures of one mouse). A t test or ANOVA in Prism on the animal means is a different test and will give different p values. Use the Prism tables for plotting; quote the statistics from the `*_stats` sheets.';
L{end+1} = '';
L{end+1} = '| Sheet(s) | Model (genotype contrast Het - WT) | Multiple comparisons |';
L{end+1} = '|---|---|---|';
L{end+1} = '| Fig2 `bandpower_*`, FigS4 `aperiodic_*` | `value ~ genotype + (1\|animal)` (all pre-stimulus animals belong to the 2021 cohort, so no cohort term) | BH-FDR within each panel family |';
L{end+1} = '| Fig2, FigS4 `prepost_pairs_*` | `value ~ genotype*block + (1\|animal) + (1\|day)`, Satterthwaite df | BH-FDR within each contrast |';
L{end+1} = '| Fig3 `windowmean_*`, FigS2 `peaks_*`, Fig4 and Fig5 `band_area_*`, FigS1 | `value ~ genotype + cohort + (1\|animal)` | Fig3 window means: Holm for the stimulus-receiving area, BH for the rest; others BH-FDR |';
L{end+1} = '| Fig5 `early_gamma_ITC_*`, Table2 | `atanh(ITC) ~ genotype + cohort + (1\|animal)` (column `itc_atanh`; `value` is raw ITC) | Holm (AC for sound, VC for light) / BH (other areas) |';
L{end+1} = '| Fig6, FigS3 `wPLI_*` | cluster-mass permutation test over frequency on animal means (20 000 shuffles); the sheets give the band mean per animal, the test used the full spectra | BH-FDR within each band |';
L{end+1} = '';
L{end+1} = '## Panels';
L{end+1} = '- **Fig2** (resting state): `bandpower_allch` (b) = genotype effect on band power, all channels; `bandpower_area` (c) = band x area t map; `prepost_pairs` (d-f) = same-day pre vs post band power, all channels.';
L{end+1} = '- **Fig3**: `windowmean` = fixed-window mean potentials (b, d forest plots; e, f per-mouse box plots); `*_timeresolved_stats` = the shaded significant time points on the traces (a, c).';
L{end+1} = '- **Fig4** (ERSP) and **Fig5** (ITC), wavelet 3 to 15 cycles (the primary setting): `band_area` = band x area summaries in the evoked window (Fig4 a, b; Fig5 a, b); `map_clusters_stats` = the cluster outlines on the time-frequency maps. Fig5 `early_gamma_ITC` (c, d) = early-window gamma ITC.';
L{end+1} = '- **Table2**: `early_gamma_ITC_stats` = the statistics printed in Table 2 (effect = `estimate_rawITC`; 95% CI = `CIlow_atanh` to `CIhigh_atanh`, atanh scale; adjusted p = `adjP`; `hedgesG`). The per-session values are in SourceData_Fig5.xlsx, sheet `early_gamma_ITC_sessions`.';
L{end+1} = '- **Fig6**: `wPLI_AEP` (a, b), `wPLI_VEP` (c, d) = area-pair wPLI during stimulation. **FigS3**: `wPLI_Between` = between stimuli.';
L{end+1} = '- **FigS1** (post-stimulation resting state): as Fig2 `bandpower_*` and FigS4 `aperiodic_*`.';
L{end+1} = '- **FigS4**: `aperiodic` (a, b) = pre-stimulus 1/f slope and level at 55 Hz per area (offset for reference); `prepost_pairs` (c, d) = same-day pre vs post slope and level per area.';
L{end+1} = '- **FigS2**: `peaks` = peak amplitude and latency of each component; `P2_latency` = visual P2 latency per session and the window-edge summary.';
L{end+1} = '';
L{end+1} = '## Units';
L{end+1} = 'Band power: log10 uV^2/Hz (log of the mean linear power in the band). ERP: uV. Latency: ms. ERSP: dB relative to -1000 to -200 ms. ITC and wPLI: 0 to 1. Each row also carries its unit.';
L{end+1} = '';
L{end+1} = '## Group sizes';
for k = 1:numel(jobs)
    j = jobs(k);
    if isempty(j.sheet), continue; end
    D = j.data;
    nAnW = numel(unique(D.animal(D.genotype == "WT"))); nAnH = numel(unique(D.animal(D.genotype == "Het")));
    if ismember('nSessions', D.Properties.VariableNames)
        L{end+1} = sprintf('- %s `%s`: %d WT and %d Het animals (one value per animal, the mean of its sessions)', j.fig, j.sheet, nAnW, nAnH); %#ok<SAGROW>
        continue
    end
    idCols = intersect({'dataset', 'animal', 'recordingDay', 'date', 'file', 'recording', 'block', 'session'}, D.Properties.VariableNames);
    U = unique(D(:, idCols));
    if ismember('dataset', idCols)
        txt = strjoin(arrayfun(@(x) sprintf('%s %d', x, sum(U.dataset == x)), unique(U.dataset)', 'UniformOutput', false), ', ');
    else
        txt = sprintf('%d', height(U));
    end
    L{end+1} = sprintf('- %s `%s`: %d WT and %d Het animals; recordings: %s', j.fig, j.sheet, nAnW, nAnH, txt); %#ok<SAGROW>
end
L{end+1} = '';
L{end+1} = '## Not included';
L{end+1} = 'Power spectra, ERP waveforms, time-frequency maps and per-frequency wPLI spectra (large matrices; available from the corresponding author). The wavelet sensitivity settings are in `Results/Fig4_TF_robustness.xlsx`.';
fid = fopen(fullfile(outDir, 'README_SourceData.md'), 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);

fprintf('Source data written to %s\n', outDir);
