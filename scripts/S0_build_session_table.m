% S0_build_session_table.m
% -------------------------------------------------------------------------
% STEP 0 of the pipeline: build one table that lists every recording session
% (basal, AEP, VEP) together with the information that the statistics need:
%   - genotype   : WT or Het
%   - animal     : animal ID (e.g. WT138, Het1918)
%   - cohort     : 2021 (first batch, sessions named "_1 .. _6") or
%                  2022 (second batch, sessions named "_D7 .. _D24")
%   - dayIndex   : recording-day number inside the animal's series
%   - date       : recording date
%   - cellIndex  : position of the session inside the big .mat cell array
%                  (the ERP files store sessions in the order of the
%                  filelist_*_sessions.txt files)
%
% Output: Results/derived/session_table.mat  and  Results/session_table.csv
% -------------------------------------------------------------------------
clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

allRows = {};   % we collect one row per session as a cell array, then convert to a table

% ---- 1. ERP sessions: read the four file lists ---------------------------
lists = { 'WT','AEP','filelist_WT_AEP_sessions.txt'; ...
          'Het','AEP','filelist_Het_AEP_sessions.txt'; ...
          'WT','VEP','filelist_WT_VEP_sessions.txt'; ...
          'Het','VEP','filelist_Het_VEP_sessions.txt' };

for k = 1:size(lists, 1)
    genotype = lists{k, 1};
    dataset  = lists{k, 2};
    fileNames = strtrim(string(splitlines(fileread(fullfile(dirConfig, lists{k, 3})))));
    fileNames = fileNames(fileNames ~= "");          % drop empty last line
    for i = 1:numel(fileNames)
        allRows(end+1, :) = {dataset, genotype, char(fileNames(i)), i}; %#ok<SAGROW>
    end
end

% ---- 2. Basal sessions: names are stored inside Basal_PSD.mat ------------
B = load(fullfile(dirRaw, 'basal_PSD', 'Basal_PSD.mat'));
B = B.Basal_PSD;
for i = 1:numel(B.WT_sessions)
    allRows(end+1, :) = {'basal', 'WT', B.WT_sessions(i).name, i}; %#ok<SAGROW>
end
for i = 1:numel(B.Het_sessions)
    allRows(end+1, :) = {'basal', 'Het', B.Het_sessions(i).name, i}; %#ok<SAGROW>
end

T = cell2table(allRows, 'VariableNames', {'dataset','genotype','file','cellIndex'});

% ---- 3. Parse animal ID, cohort, day index and date from the file name ---
% File name patterns:
%   2021 cohort :  WT138_2_2021-12-17_19-55-31_AEP.mat      -> animal WT138, day 2
%   2022 cohort :  WT1915_D14_2022-11-23_14-29-13_AEP.mat   -> animal WT1915, day 14
nSess = height(T);
animal   = strings(nSess, 1);
cohort   = zeros(nSess, 1);
dayIndex = zeros(nSess, 1);
recDate  = NaT(nSess, 1);
for i = 1:nSess
    f = T.file{i};
    parts = split(f, '_');                    % e.g. {'WT138','2','2021-12-17','19-55-31','AEP.mat'}
    animal(i) = parts{1};
    if startsWith(parts{2}, 'D')              % 2022 cohort: "D14"
        cohort(i)   = 2022;
        dayIndex(i) = str2double(parts{2}(2:end));
    else                                      % 2021 cohort: "2"
        cohort(i)   = 2021;
        dayIndex(i) = str2double(parts{2});
    end
    recDate(i) = datetime(parts{3}, 'InputFormat', 'yyyy-MM-dd');
end

% Known typo in the original file names: "Het2060" is animal Het2160
% (confirmed by the experimenter).  We correct the animal ID but keep the
% file name unchanged so that the mapping to the .mat cell array stays valid.
animal(animal == "Het2060") = "Het2160";

T.animal   = animal;
T.cohort   = cohort;
T.dayIndex = dayIndex;
T.date     = recDate;

% A "recording day" is one visit of an animal to the setup.  On the same day
% the AEP, VEP and basal recordings were made in sequence, so we build a key
% that lets us join the three datasets later (used by the machine-learning
% figure).
T.dayKey = strcat(T.animal, "_", string(T.cohort), "_d", string(T.dayIndex));

% Reorder columns for readability
T = T(:, {'dataset','genotype','animal','cohort','dayIndex','date','dayKey','cellIndex','file'});

% ---- 4. Summary printed to the command window ----------------------------
fprintf('\nSessions per dataset and genotype:\n');
disp(groupsummary(T, {'dataset','genotype'}));
fprintf('Animals per genotype:\n');
uniqueAnimals = unique(T(:, {'animal','genotype'}));
disp(groupsummary(uniqueAnimals, 'genotype'));

% ---- 5. Save -------------------------------------------------------------
save(fullfile(dirDerived, 'session_table.mat'), 'T');
writetable(T, fullfile(dirResults, 'session_table.csv'));
fprintf('Saved %d sessions to %s\n', height(T), fullfile(dirResults, 'session_table.csv'));
