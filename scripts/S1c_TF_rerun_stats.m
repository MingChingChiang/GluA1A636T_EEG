% S1c_TF_rerun_stats.m
% Genotype contrasts on the re-computed time-frequency data (S1b).
% Model per cell: value ~ genotype + cohort + (1|animal); ITC atanh-transformed.
% Windows: whole evoked (AEP 0-300 ms, VEP 0-500 ms) and early (AEP 0-80, VEP 0-140).
% Families: confirmatory = AC for sound / VC for light, both gamma bands, ERSP+ITC,
%           early window (Holm per variant/baseline); everything else BH.
% Output: Results/S1c_TF_rerun_LMEM.csv
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
rows = {};
mods  = {'AEP', [0 .300], [0 .080], 'AC'; 'VEP', [0 .500], [0 .140], 'VC'};
winNm = {'whole', 'early'};
for m = 1:2
    ds = mods{m,1};
    S = cell(1,2);
    for g = 1:2
        S{g} = load(fullfile(dirDerived, sprintf('TF_rerun_%s_%s.mat', genoNames{g}, ds)));
    end
    freqs = S{1}.freqs; tOut = S{1}.tOut;
    info = [S{1}.sessionInfo; S{2}.sessionInfo];
    for v = 1:2
      for meas = {'ITC','ERSP_bA','ERSP_bB'}
        mn = meas{1};
        if strcmp(mn,'ITC') && false, continue; end
        for w = 1:2
            tw = tOut >= mods{m,1+w}(1) & tOut <= mods{m,1+w}(2);
            for a = 1:4
                ch = areaChannels.(areaNames{a});
                for b = 1:6
                    fb = freqs >= bandEdges(b,1) & freqs <= bandEdges(b,2);
                    val = [];
                    for g = 1:2
                        if strcmp(mn,'ITC'), A = S{g}.itc(:, ch, fb, tw, v);
                        elseif strcmp(mn,'ERSP_bA'), A = S{g}.ersp(:, ch, fb, tw, v, 1);
                        else, A = S{g}.ersp(:, ch, fb, tw, v, 2); end
                        val = [val; double(squeeze(mean(A, [2 3 4])))]; %#ok<AGROW>
                    end
                    y = val; if strcmp(mn,'ITC'), y = atanh(min(val, 0.999)); end
                    tb = table(categorical(info.genotype, {'WT','Het'}), categorical(string(info.cohort)), ...
                               categorical(string(info.animal)), y, 'VariableNames', {'genotype','cohort','animal','y'});
                    lme = fitlme(tb, 'y ~ genotype + cohort + (1|animal)');
                    i = strcmp(lme.Coefficients.Name, 'genotype_Het');
                    gA = findgroups(tb.animal); am = splitapply(@mean, tb.y, gA);
                    ah = splitapply(@(x) any(x=='Het'), tb.genotype, gA);
                    x1 = am(~ah); x2 = am(ah); n1 = numel(x1); n2 = numel(x2);
                    sp = sqrt(((n1-1)*var(x1)+(n2-1)*var(x2))/(n1+n2-2));
                    gE = (mean(x2)-mean(x1))/sp * (1 - 3/(4*(n1+n2)-9));
                    rows(end+1,:) = {ds, S{1}.vNames{v}, mn, winNm{w}, areaNames{a}, bandNames{b}, ...
                        lme.Coefficients.Estimate(i), lme.Coefficients.tStat(i), lme.Coefficients.pValue(i), gE}; %#ok<AGROW>
                end
            end
        end
      end
    end
end
R = cell2table(rows, 'VariableNames', {'dataset','variant','measure','window','area','band','estimate','t','p','hedgesG'});
% BH within dataset x variant x measure x window (24 cells)
R.q = nan(height(R),1);
[~,~,k] = unique(R(:, {'dataset','variant','measure','window'}), 'rows');
for i = 1:max(k)
    idx = find(k==i); [ps,o] = sort(R.p(idx)); mm = numel(ps);
    q = min(1, cummin(ps(:)' .* mm ./ (1:mm), 'reverse')); tmp = nan(mm,1); tmp(o) = q; R.q(idx) = tmp;
end
writetable(R, fullfile(dirResults, 'S1c_TF_rerun_LMEM.csv'));
disp('done');
