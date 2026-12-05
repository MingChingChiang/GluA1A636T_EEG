% S1c_TF_rerun_stats.m
% -------------------------------------------------------------------------
% Genotype contrasts on the re-computed time-frequency data (S1b, v2).
% Model per cell: value ~ genotype + cohort + (1|animal); ITC atanh-transformed.
% Windows: whole evoked (AEP 0-300 ms, VEP 0-500 ms) and early (AEP 0-80, VEP 0-140).
%
% Correction families (per wavelet variant), as in the manuscript:
%   confirmatory  early-window ITC, both gamma bands, in the area that
%                 receives the stimulus (AC for sound, VC for light):
%                 4 contrasts, Holm-corrected together
%   exploratory   every other cell: Benjamini-Hochberg within
%                 dataset x variant x measure x window, confirmatory cells excluded
%
% Input : Results/derived/TF_rerun_v2_<geno>_<AEP|VEP>.mat  (from S1b)
% Output: Results/S1c_TF_rerun_v2_LMEM.csv
% -------------------------------------------------------------------------
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
rows = {};
mods  = {'AEP', [0 .300], [0 .080], 'AC'; 'VEP', [0 .500], [0 .140], 'VC'};
winNm = {'whole', 'early'};
for m = 1:2
    ds = mods{m,1};
    S = cell(1,2);
    for g = 1:2
        S{g} = load(fullfile(dirDerived, sprintf('TF_rerun_v2_%s_%s.mat', genoNames{g}, ds)));
    end
    freqs = S{1}.freqs; tOut = S{1}.tOut;
    info = [S{1}.sessionInfo; S{2}.sessionInfo];
    for v = 1:numel(S{1}.vNames)
      for meas = {'ITC','ERSP'}
        mn = meas{1};
        for w = 1:2
            tw = tOut >= mods{m,1+w}(1) & tOut <= mods{m,1+w}(2);
            for a = 1:4
                ch = areaChannels.(areaNames{a});
                for b = 1:6
                    fb = freqs >= bandEdges(b,1) & freqs <= bandEdges(b,2);
                    val = [];
                    for g = 1:2
                        if strcmp(mn,'ITC'), A = S{g}.itc(:, ch, fb, tw, v);
                        else,                A = S{g}.ersp(:, ch, fb, tw, v, 1); end
                        val = [val; double(squeeze(mean(A, [2 3 4])))]; %#ok<AGROW>
                    end
                    if any(isnan(val))   % check BEFORE the clamp: min(NaN,0.999) returns 0.999
                        error('NaN %s value: dataset %s, variant %s, window %s, area %s, band %s', ...
                            mn, ds, S{1}.vNames{v}, winNm{w}, areaNames{a}, bandNames{b});
                    end
                    y = val; if strcmp(mn,'ITC'), y = atanh(min(val, 0.999)); end
                    tb = table(categorical(info.genotype, {'WT','Het'}), categorical(string(info.cohort)), ...
                               categorical(string(info.animal)), y, 'VariableNames', {'genotype','cohort','animal','y'});
                    lme = fitlme(tb, 'y ~ genotype + cohort + (1|animal)');
                    i = strcmp(lme.Coefficients.Name, 'genotype_Het');
                    ci = coefCI(lme); ci = ci(i, :);
                    % Hedges g on animal means
                    gA = findgroups(tb.animal); am = splitapply(@mean, tb.y, gA);
                    ah = splitapply(@(x) any(x=='Het'), tb.genotype, gA);
                    x1 = am(~ah); x2 = am(ah); n1 = numel(x1); n2 = numel(x2);
                    sp = sqrt(((n1-1)*var(x1)+(n2-1)*var(x2))/(n1+n2-2));
                    gE = (mean(x2)-mean(x1))/sp * (1 - 3/(4*(n1+n2)-9));
                    % back-transformed raw-unit difference of group means (ITC only)
                    rawDiff = NaN;
                    if strcmp(mn,'ITC'), rawDiff = mean(tanh(x2)) - mean(tanh(x1)); end
                    isConf = strcmp(mn,'ITC') && w == 2 && strcmp(areaNames{a}, mods{m,4}) && b >= 5;
                    rows(end+1,:) = {ds, S{1}.vNames{v}, mn, winNm{w}, areaNames{a}, bandNames{b}, ...
                        lme.Coefficients.Estimate(i), ci(1), ci(2), rawDiff, lme.Coefficients.tStat(i), ...
                        lme.Coefficients.DF(i), lme.Coefficients.pValue(i), gE, isConf}; %#ok<AGROW>
                end
            end
        end
      end
    end
end
R = cell2table(rows, 'VariableNames', {'dataset','variant','measure','window','area','band', ...
    'estimate','ciLow','ciHigh','rawDiffAnimalMeans','t','df','p','hedgesG','confirmatory'});

% Holm within the confirmatory family (4 contrasts per variant)
R.pAdj = nan(height(R),1); R.correction = repmat({''}, height(R), 1);
vList = unique(R.variant);
for k = 1:numel(vList)
    idx = find(R.confirmatory & strcmp(R.variant, vList{k}));
    [ps, o] = sort(R.p(idx)); mm = numel(ps);
    adj = min(1, cummax(ps(:)' .* (mm - (1:mm) + 1)));
    tmp = nan(mm,1); tmp(o) = adj; R.pAdj(idx) = tmp; R.correction(idx) = {'Holm'};
end
% BH within dataset x variant x measure x window, confirmatory cells excluded
expl = ~R.confirmatory;
[~,~,kk] = unique(R(expl, {'dataset','variant','measure','window'}), 'rows');
ei = find(expl);
for i = 1:max(kk)
    idx = ei(kk == i); [ps,o] = sort(R.p(idx)); mm = numel(ps);
    q = min(1, cummin(ps(:)' .* mm ./ (1:mm), 'reverse')); tmp = nan(mm,1); tmp(o) = q;
    R.pAdj(idx) = tmp; R.correction(idx) = {'BH'};
end
writetable(R, fullfile(dirResults, 'S1c_TF_rerun_v2_LMEM.csv'));
disp(R(R.confirmatory, {'dataset','variant','area','band','rawDiffAnimalMeans','estimate','ciLow','ciHigh','pAdj','hedgesG'}));
disp('S1c finished.');
