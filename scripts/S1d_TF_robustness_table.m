% S1d_TF_robustness_table.m
% -------------------------------------------------------------------------
% Robustness of the Fig. 4 time-frequency statistics to the wavelet setting.
%
% Runs Fig3_ERSP_ITC.m (manuscript Fig. 4) once for each wavelet setting,
% so that every setting goes through exactly the same statistics, and puts
% the results side by side:
%   C15  3 -> 15 cycles (primary; gamma temporal FWHM 56-79 ms)
%   C30  3 -> 30 cycles (= EEGLAB [3 0.8]; gamma FWHM 112-133 ms)
%   S1   3 -> 75 cycles (original EEGLAB [3 0.5]; gamma FWHM ~280 ms)
% Note: the S1 visual data still contain the all-zero first trial of every
% VEP session (see S1b_TF_rerun.m); C15 and C30 exclude it.
%
% Output: Results/Fig4_TF_robustness.xlsx with two sheets
%   early_gamma_ITC  the 16 early-window gamma ITC contrasts (Fig. 4e/f);
%                    adjP = Holm in the confirmatory family (receiving
%                    area), Benjamini-Hochberg elsewhere
%   band_area        evoked-window ERSP and ITC, every band x area
%                    (Fig. 4b/d); q = Benjamini-Hochberg per map
%   plus the same tables as CSV.  Column 'agreement' says whether the
%   contrast is significant under all three settings, none, or only some.
% -------------------------------------------------------------------------
settings = {'C15', 'C30', 'S1'};
scriptDir = fileparts(mfilename('fullpath'));
for k = 1:numel(settings)
    runFig4(settings{k}, scriptDir);
end
run(fullfile(scriptDir, 'config_project.m'));
settings = {'C15', 'C30', 'S1'};
sfx = {'', '_C30', '_S1'};

% ---- early-window gamma ITC (Fig. 4e/f) ----
E = [];
for k = 1:3
    T = readtable(fullfile(dirResults, ['Fig3f_early_gamma_ITC' sfx{k} '.csv']), 'TextType', 'string');
    T = renamevars(T, {'estimate_atanh','p','adjP','hedgesG'}, ...
        strcat({'est_','p_','adjP_','g_'}, settings{k}));
    if isempty(E), E = T; else, E = join(E, T, 'Keys', {'dataset','area','band'}); end
end
recv = (E.dataset == "AEP" & E.area == "AC") | (E.dataset == "VEP" & E.area == "VC");
E.family = repmat("exploratory (BH)", height(E), 1); E.family(recv) = "confirmatory (Holm)";
E.agreement = agreement([E.adjP_C15 E.adjP_C30 E.adjP_S1]);
E = movevars(E, 'family', 'After', 'band');

% ---- evoked-window band x area (Fig. 4b/d) ----
B = [];
for d = {'AEP', 'VEP'}
    Bd = [];
    for k = 1:3
        T = readtable(fullfile(dirResults, sprintf('Fig3_%s_ERSP_ITC_band_area_LMEM%s.csv', d{1}, sfx{k})), 'TextType', 'string');
        T = T(:, {'measure','area','band','estimate_Het_minus_WT','tStat','q_FDR'});
        T = renamevars(T, {'estimate_Het_minus_WT','tStat','q_FDR'}, strcat({'est_','t_','q_'}, settings{k}));
        if isempty(Bd), Bd = T; else, Bd = join(Bd, T, 'Keys', {'measure','area','band'}); end
    end
    Bd = addvars(Bd, repmat(string(d{1}), height(Bd), 1), 'Before', 1, 'NewVariableNames', 'dataset');
    B = [B; Bd]; %#ok<AGROW>
end
B.agreement = agreement([B.q_C15 B.q_C30 B.q_S1]);

writetable(E, fullfile(dirResults, 'Fig4_TF_robustness_early_gamma_ITC.csv'));
writetable(B, fullfile(dirResults, 'Fig4_TF_robustness_band_area.csv'));
xf = fullfile(dirResults, 'Fig4_TF_robustness.xlsx');
if exist(xf, 'file'), delete(xf); end
writetable(E, xf, 'Sheet', 'early_gamma_ITC');
writetable(B, xf, 'Sheet', 'band_area');
disp(E(:, {'dataset','area','band','family','adjP_C15','adjP_C30','adjP_S1','g_C15','g_C30','g_S1','agreement'}));
disp(B(B.agreement ~= "none", {'dataset','measure','area','band','q_C15','q_C30','q_S1','agreement'}));
fprintf('Robustness tables saved to %s\n', xf);

% =========================================================================
function runFig4(tfSource, scriptDir) %#ok<INUSL>
% Runs in its own workspace, so the script's clearvars cannot touch the loop.
run(fullfile(scriptDir, 'Fig3_ERSP_ITC.m'));
end

function a = agreement(P)
s = P < 0.05;
a = repmat("some", size(P, 1), 1);
a(all(s, 2)) = "all three"; a(~any(s, 2)) = "none";
end
