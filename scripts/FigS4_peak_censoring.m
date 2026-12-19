% FigS4_peak_censoring.m
% -------------------------------------------------------------------------
% SUPPLEMENTARY FIGURE (manuscript v8.2 Additional file 1: Fig. S1): the
% conventional peak measures, and why the visual P2 peak latency is not
% reported.  After the 2026-09-28 meeting this figure also holds the peak
% latencies that used to sit beside Fig. 3b/d, and marks every component on
% the grand averages so readers can relate the window means to the
% traditional P1/N1/P2 analysis.
%
%   a, b  AEP and VEP grand averages per area with the median peak latency of
%         each component marked (triangle WT, circle Het).
%   c     genotype effect on the peak latencies, 95 % CI (descriptive; values
%         from Fig2_AEP_VEP.m, Results/Fig2_<AEP|VEP>_components_area_LMEM.csv).
%   d, e  the visual P2 censoring analysis described below.
%
% THE PROBLEM THIS FIGURE DOCUMENTS
% ---------------------------------
% A peak measure finds the extremum inside a fixed search window.  That is
% fine while the waveform keeps its shape.  When the shape changes, the
% extremum can relocate to a different deflection; and if the new extremum
% lies outside the search window, the algorithm returns the value at the
% window EDGE instead.  The measure is then censored, not shifted: it tells
% you where the window ends, not when the cortex responded.
%
% An earlier version of this analysis measured the visual P2 as the maximum
% within 100-300 ms and reported that it arrived up to 56 ms earlier in
% mutant mice.  This figure shows that the number is an artefact:
%
%   d  distribution of the measured P2 latency, per area and genotype.  In
%      mutants the values pile up against the 100 ms lower edge.
%   e  fraction of sessions whose "peak" lands within 10 ms of that edge.
%   b  (above) shows on the grand averages that the extremum has moved to a
%      different deflection rather than sliding continuously earlier.
%
% The manuscript therefore reports the fixed-window MEAN potential
% (Fig2b_ERP_window_means.m) as the primary evoked measure, and does not
% interpret peak latency as conduction or transmission speed.
%
% INPUT   Results/derived/ERP_features_{WT,Het}_{AEP,VEP}.mat
%         Results/Fig2_{AEP,VEP}_components_area_LMEM.csv
% OUTPUT  Results/FigS4_peak_censoring.csv
%         Results/derived/plotdata_FigS2.mat (everything FigS4_peak_censoring_plot.m needs)
%
% STATISTICS AND PLOTTING ARE SEPARATE SCRIPTS (2026-12-19).  This script
% computes the numbers and writes the tables; FigS4_peak_censoring_plot.m
% draws Supplementary Fig. S2 from the saved results in a few seconds.  Run
% this one again only when the data or the analysis change.
% -------------------------------------------------------------------------

clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

fprintf('\n=== Fig S4: visual P2 peak censoring ===\n\n');

searchWin = [100 300];     % ms, the P2 search window used by the peak analysis
edgeTol   = 10;            % ms, "at the edge" means within this of the boundary

% ---- 1. Measure the P2 peak exactly as the peak analysis does -----------
lat = struct(); wave = struct(); tms = []; nAnimalsGeno = struct();
for iG = 1:2
    gName = {'WT','Het'}; gName = gName{iG};
    S = load(fullfile(dirDerived, sprintf('ERP_features_%s_VEP.mat', gName)), 'erp', 'tERP', 'sessionInfo');
    S.info = S.sessionInfo;
    tms = S.tERP * 1000;
    inWin = tms >= searchWin(1) & tms <= searchWin(2);
    tWin  = tms(inWin);

    nAnimalsGeno.(gName) = numel(unique(S.info.animal));   % mice behind these sessions
    L = nan(size(S.erp, 1), 4);
    W = nan(4, numel(tms));
    for iA = 1:4
        chs = areaChannels.(areaNames{iA});
        for s = 1:size(S.erp, 1)
            w = squeeze(mean(S.erp(s, chs, :), 2));      % average the two hemispheres
            seg = w(inWin);
            [~, ix] = max(seg);                          % P2 = maximum in the window
            L(s, iA) = tWin(ix);
        end
        W(iA, :) = mean(squeeze(mean(S.erp(:, chs, :), 2)), 1);   % grand average
    end
    lat.(gName)  = L;
    wave.(gName) = W;
end

% ---- 2. Summary table --------------------------------------------------
rows = table();
for iA = 1:4
    for iG = 1:2
        gName = {'WT','Het'}; gName = gName{iG};
        L = lat.(gName)(:, iA);
        atEdge = sum(L <= searchWin(1) + edgeTol);
        % nAnimals (2026-12-19, journal requirement): the mice behind the sessions
        rows = [rows; table(string(areaNames{iA}), string(gName), numel(L), median(L), mean(L), std(L), ...
            atEdge, atEdge/numel(L)*100, nAnimalsGeno.(gName), ...
            'VariableNames', {'area','genotype','nSessions','medianLatency_ms','meanLatency_ms', ...
                              'sdLatency_ms','nAtLowerEdge','pctAtLowerEdge','nAnimals'})]; %#ok<AGROW>
    end
end
writetable(rows, fullfile(dirResults, 'FigS4_peak_censoring.csv'));
disp(rows);

% ---- 3. Save what the figure script needs --------------------------------
save(fullfile(dirDerived, 'plotdata_FigS2.mat'), 'lat', 'searchWin', 'edgeTol');
fprintf('\nWrote Results/FigS4_peak_censoring.csv and Results/derived/plotdata_FigS2.mat\n');
fprintf('Now run FigS4_peak_censoring_plot.m to draw the figure.\n');
fprintf('=== done ===\n');
