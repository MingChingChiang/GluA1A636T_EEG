% Does the band-edge convention change the Fig. 5b result?
%
% Three conventions compared on identical data and identical models:
%   A  current code:  [1 4; 5 8; 9 12; 14 30; 31 55; 65 100], both ends
%                     inclusive -> small unassigned gaps between bands
%   B  manuscript text as written: [1 4; 4 8; 8 12; 12 30; 30 55; 65 100],
%                     both ends inclusive -> shared edge bin counted TWICE
%   C  half-open, the usual convention: [lo, hi) so every bin belongs to
%                     exactly one band and nothing is skipped or doubled
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));
load(fullfile(dirDerived, 'session_table.mat'), 'T');

B = load(fullfile(dirRaw, 'basal_PSD', 'Basal_PSD.mat'));
B = B.Basal_PSD;
faxis = B.faxis(:)';
logPSD = cat(1, B.WT_PSD, B.Het_PSD);
sessFiles = [{B.WT_sessions.name}, {B.Het_sessions.name}]';
Tb = T(strcmp(T.dataset, 'basal'), :);
[tf, loc] = ismember(sessFiles, Tb.file);
assert(all(tf));
Tb = Tb(loc, :);
genotype = categorical(Tb.genotype, {'WT','Het'});
cohort   = categorical(Tb.cohort);
animal   = categorical(Tb.animal);

defs = struct();
defs(1).name = 'A current code (gaps)';
defs(1).edges = [1 4; 5 8; 9 12; 14 30; 31 55; 65 100];
defs(1).halfopen = false;
defs(2).name = 'B manuscript text (shared edges)';
defs(2).edges = [1 4; 4 8; 8 12; 12 30; 30 55; 65 100];
defs(2).halfopen = false;
defs(3).name = 'C half-open [lo,hi)';
defs(3).edges = [1 4; 4 8; 8 12; 12 30; 30 55; 65 100];
defs(3).halfopen = true;

bandNamesL = {'delta','theta','alpha','beta','lowGamma','highGamma'};
est = nan(6,3); pv = nan(6,3); qv = nan(6,3);

for d = 1:3
    E = defs(d).edges;
    for b = 1:6
        if defs(d).halfopen
            fIn = faxis >= E(b,1) & faxis < E(b,2);
        else
            fIn = faxis >= E(b,1) & faxis <= E(b,2);
        end
        % keep the line-noise exclusion in every variant
        fIn = fIn & ~(faxis > 55 & faxis < 65);
        y = log10(mean(10.^mean(logPSD(:, :, fIn), 2), 3));
        tbl = table(y, genotype, cohort, animal, ...
            'VariableNames', {'y','genotype','cohort','animal'});
        lme = fitlme(tbl, 'y ~ genotype + cohort + (1|animal)');
        row = strcmp(lme.Coefficients.Name, 'genotype_Het');
        est(b,d) = lme.Coefficients.Estimate(row);
        pv(b,d)  = lme.Coefficients.pValue(row);
    end
    p = pv(:,d); [ps, o] = sort(p); n = numel(p);
    q = ps .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(o) = q;
    qv(:,d) = q;
end

fprintf('\n%-11s | %-28s | %-28s | %s\n', 'band', defs(1).name, defs(2).name, defs(3).name);
fprintf('%s\n', repmat('-', 1, 105));
for b = 1:6
    fprintf('%-11s | est %+7.4f q %8.5f | est %+7.4f q %8.5f | est %+7.4f q %8.5f\n', ...
        bandNamesL{b}, est(b,1), qv(b,1), est(b,2), qv(b,2), est(b,3), qv(b,3));
end

fprintf('\nmax |estimate| difference vs current code:  B %.5f   C %.5f\n', ...
    max(abs(est(:,2)-est(:,1))), max(abs(est(:,3)-est(:,1))));
fprintf('max |q| difference vs current code:         B %.5f   C %.5f\n', ...
    max(abs(qv(:,2)-qv(:,1))), max(abs(qv(:,3)-qv(:,1))));
sig = qv < 0.05;
fprintf('\nsignificant bands (q<0.05):\n');
for d = 1:3
    fprintf('  %-32s %s\n', defs(d).name, strjoin(bandNamesL(sig(:,d)), ', '));
end
fprintf('\nsame set of significant bands across all three: %d\n', ...
    isequal(sig(:,1), sig(:,2), sig(:,3)));
