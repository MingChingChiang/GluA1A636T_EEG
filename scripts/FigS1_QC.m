% FigS1_QC.m
% -------------------------------------------------------------------------
% SUPPLEMENTARY FIGURE S1: data quality and trial screening.
%
% Input : Results/derived/ERP_features_*.mat (from S1)
%
% Panels
%   a  single-trial peak-to-peak amplitude (median over trials of the
%      largest channel), one dot per session, WT vs Het, AEP and VEP.
%      This documents that WT signals are larger overall, which is why a
%      RELATIVE (per-session) screening criterion was used instead of a
%      fixed microvolt threshold.
%   b  number of trials removed per session by the relative criterion
%      (peak-to-peak > 5 x session median on any channel).
%   c  signal-to-noise ratio of the trial average: peak amplitude in the
%      0-100 ms window divided by the standard deviation of the pre-stimulus
%      baseline (-500..0 ms), auditory cortex for AEP and visual cortex for VEP.
%
% Output: Figures/FigS1_QC.png/.svg, Results/FigS1_QC_per_session.csv
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

files = {'WT','AEP'; 'Het','AEP'; 'WT','VEP'; 'Het','VEP'};
Q = table();
for k = 1:4
    D = load(fullfile(dirDerived, sprintf('ERP_features_%s_%s.mat', files{k,1}, files{k,2})), ...
        'trialP2P', 'nTrials', 'nRejected', 'erp', 'sessionInfo', 'screenFactor');
    nS = height(D.sessionInfo);
    medP2P = nan(nS, 1); snr = nan(nS, 1);
    if strcmp(files{k,2}, 'AEP'), chs = areaChannels.AC; else, chs = areaChannels.VC; end
    for s = 1:nS
        p2p = double(D.trialP2P{s});                       % 8 x trials
        medP2P(s) = median(max(p2p, [], 1));               % median over trials of the largest channel
        w = squeeze(mean(D.erp(s, chs, :), 2));
        peak = max(abs(w(tERPms >= 0 & tERPms <= 100)));
        noise = std(w(tERPms >= -500 & tERPms < 0));
        snr(s) = peak / noise;
    end
    Q = [Q; table(D.sessionInfo.file, D.sessionInfo.animal, string(files{k,1}) + strings(nS,1), string(files{k,2}) + strings(nS,1), ...
        D.sessionInfo.cohort, D.nTrials, D.nRejected, medP2P, snr, ...
        'VariableNames', {'file','animal','genotype','dataset','cohort','nTrials','nRejected','median_p2p_uV','SNR'})]; %#ok<AGROW>
end
writetable(Q, fullfile(dirResults, 'FigS1_QC_per_session.csv'));

% LMEM on the median peak-to-peak amplitude (documenting the genotype difference)
for dsn = {'AEP', 'VEP'}
    sel = Q.dataset == dsn{1};
    tbl = table(log10(Q.median_p2p_uV(sel)), categorical(Q.genotype(sel), {'WT','Het'}), categorical(Q.cohort(sel)), categorical(Q.animal(sel)), ...
        'VariableNames', {'y','genotype','cohort','animal'});
    lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
    row = strcmp(lme.Coefficients.Name, 'genotype_Het');
    fprintf('%s: log10 median p2p, Het - WT = %.3f (p = %.4f)\n', dsn{1}, lme.Coefficients.Estimate(row), lme.Coefficients.pValue(row));
end

% ---- Panel d input: residual 60 Hz line noise in the basal spectra ------
% The recordings were notch-filtered at 60 Hz by the investigators before we
% received them, but a line component is still visible in some spectra.  We
% quantify it per session as the ratio of the peak near 60 Hz to the median
% power in the neighbouring 55-57 and 63-65 Hz bands.  A ratio of 1 means no
% residual line; larger values mean a surviving peak.  This is a DIAGNOSTIC
% only: no session was ever excluded on the basis of it, because doing so
% could bias the genotype comparison.
B = load(fullfile(dirRaw, 'basal_PSD', 'Basal_PSD.mat'));
B = B.Basal_PSD;                                        % the data sit inside a struct
logPSDq  = cat(1, B.WT_PSD, B.Het_PSD);                 % sessions x 8 chan x 501 freqs, log10
psdLin   = 10 .^ logPSDq;                               % back to linear power
freqQ    = B.faxis(:)';                                 % the stored frequency axis
nWTq     = size(B.WT_PSD, 1);
genoQ    = [repmat("WT", nWTq, 1); repmat("Het", size(B.Het_PSD, 1), 1)];

fPeak = freqQ >= 59 & freqQ <= 61;                      % the line itself
fSide = (freqQ >= 55 & freqQ <= 57) | (freqQ >= 63 & freqQ <= 65);   % neighbours
lineRatio = squeeze(max(psdLin(:, :, fPeak), [], 3)) ./ ...
            squeeze(median(psdLin(:, :, fSide), 3));    % sessions x 8 channels
lineRatioSess = mean(lineRatio, 2);                     % one value per session

fprintf('\nResidual 60 Hz ratio (basal): WT median %.2f, Het median %.2f\n', ...
    median(lineRatioSess(genoQ == "WT")), median(lineRatioSess(genoQ == "Het")));

fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 22 6.5], 'Color', 'w');
tl  = tiledlayout(fig, 1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
measures = {'median_p2p_uV', 'nRejected', 'SNR'};
ylabels  = {'Median single-trial p2p (\muV)', 'Trials removed per session', 'SNR of the trial average'};
letters  = {'a', 'b', 'c'};
for m = 1:3
    ax = nexttile(tl, m); hold(ax, 'on');
    for d = 1:2
        for g = 1:2
            dsNames = {'AEP', 'VEP'};
            sel = Q.dataset == dsNames{d} & Q.genotype == genoNames{g};
            x = d + (g - 1.5) * 0.35;
            v = Q.(measures{m})(sel);
            col = genoColors(g, :);
            % Tukey box plot: quartiles, median, and whiskers to the most extreme
            % value within 1.5 x IQR of the box (Krzywinski & Altman 2014)
            qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
            pc = [min(v(v >= qs(1) - 1.5*iq)), qs, max(v(v <= qs(3) + 1.5*iq))];
            plot(ax, x*[1 1], pc([1 2]), '-', 'Color', col, 'LineWidth', 0.8);
            plot(ax, x*[1 1], pc([4 5]), '-', 'Color', col, 'LineWidth', 0.8);
            plot(ax, x + 0.26/4*[-1 1], pc([1 1]), '-', 'Color', col, 'LineWidth', 0.8);
            plot(ax, x + 0.26/4*[-1 1], pc([5 5]), '-', 'Color', col, 'LineWidth', 0.8);
            patch(ax, x + 0.26/2*[-1 1 1 -1], pc([2 2 4 4]), col, 'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
            plot(ax, x + 0.26/2*[-1 1], pc([3 3]), '-', 'Color', col, 'LineWidth', 1.6);
            scatter(ax, x + (rand(sum(sel),1)-0.5)*0.26*0.8, v, 10, col, 'filled', 'MarkerFaceAlpha', 0.6);
        end
    end
    set(ax, 'XTick', 1:2, 'XTickLabel', {'AEP', 'VEP'}, 'XLim', [0.4 2.6]);
    ylabel(ax, ylabels{m});
    if m == 1, set(ax, 'YScale', 'log'); end
    text(ax, -0.25, 1.05, letters{m}, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);
    if m == 1, title(ax, 'blue = WT, magenta = Het', 'FontSize', 7); end
end

% ---- Panel d: residual 60 Hz line ratio, one dot per basal session ------
ax = nexttile(tl, 4); hold(ax, 'on');
for g = 1:2
    sel = genoQ == genoNames{g};
    v = lineRatioSess(sel);
    col = genoColors(g, :);
    % Tukey box plot: quartiles, median, and whiskers to the most extreme
    % value within 1.5 x IQR of the box (Krzywinski & Altman 2014)
    qs = prctile(v, [25 50 75]); iq = qs(3) - qs(1);
    pc = [min(v(v >= qs(1) - 1.5*iq)), qs, max(v(v <= qs(3) + 1.5*iq))];
    plot(ax, g*[1 1], pc([1 2]), '-', 'Color', col, 'LineWidth', 0.8);
    plot(ax, g*[1 1], pc([4 5]), '-', 'Color', col, 'LineWidth', 0.8);
    plot(ax, g + 0.4/4*[-1 1], pc([1 1]), '-', 'Color', col, 'LineWidth', 0.8);
    plot(ax, g + 0.4/4*[-1 1], pc([5 5]), '-', 'Color', col, 'LineWidth', 0.8);
    patch(ax, g + 0.4/2*[-1 1 1 -1], pc([2 2 4 4]), col, 'FaceAlpha', 0.15, 'EdgeColor', col, 'LineWidth', 0.8);
    plot(ax, g + 0.4/2*[-1 1], pc([3 3]), '-', 'Color', col, 'LineWidth', 1.6);
    scatter(ax, g + (rand(sum(sel),1)-0.5)*0.4*0.8, v, 10, col, 'filled', 'MarkerFaceAlpha', 0.6);
end
yline(ax, 1, ':', 'Color', [0.55 0.55 0.55]);           % 1 = no residual line
set(ax, 'XTick', 1:2, 'XTickLabel', genoNames, 'XLim', [0.4 2.6], 'YScale', 'log');
ylabel(ax, '60 Hz peak / neighbouring power');
text(ax, -0.25, 1.05, 'd', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);
title(ax, 'Residual line noise (basal)', 'FontSize', 7);
% Make the paper exactly as large as the figure so the vector outputs are
% not cut off at the edge of a default page.
figPosS1 = get(fig, 'Position');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figPosS1(3:4), ...
         'PaperPosition', [0 0 figPosS1(3:4)]);

print(fig, fullfile(dirFigures, 'FigS1_QC.png'), '-dpng', sprintf('-r%d', figDPI));
print(fig, fullfile(dirFigures, 'FigS1_QC.svg'), '-dsvg');
print(fig, fullfile(dirFigures, 'FigS1_QC.pdf'), '-dpdf');   % vector PDF for the LaTeX manuscript
fprintf('Figure S1 saved.\n');
