% config_project.m
% -------------------------------------------------------------------------
% Shared configuration for every analysis script of the Gria1-A636T EEG
% project.  Every figure script starts with
%
%     run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'))
%
% which executes this file and leaves a set of variables in the workspace
% (paths, sampling rate, channel map, colours, frequency bands ...).
% Nothing here is a function: it is a plain script so that a MATLAB beginner
% can read it from top to bottom.
%
% Folder layout expected (relative to the project root, i.e. one level above
% the "scripts" folder):
%   Data/raw/basal_PSD/Basal_PSD.mat
%   Data/raw/ERP/All_WT_AEP.mat  All_Het_AEP.mat  All_WT_VEP.mat  All_Het_VEP.mat
%   Data/raw/Pre-Stim_Basal/{WT,Het}/<session>/*.continuous   (pre-stimulus block)
%   Data/config/filelist_*_sessions.txt      (session name lists)
%   Results/        (tables and derived .mat files are written here)
%   Figures/        (png + svg figures are written here)
%   toolboxes/eeglab*/   (only needed for the time-frequency figure, see below)
%   toolboxes/analysis-tools*/   (Open Ephys reader, only for the stimulus-free blocks)
% -------------------------------------------------------------------------

% ---- 1. Paths ------------------------------------------------------------
% The project root is the parent folder of the "scripts" folder.  Using
% mfilename makes the scripts work no matter where the project is copied.
scriptDir   = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);

dirRaw      = fullfile(projectRoot, 'Data', 'raw');
dirConfig   = fullfile(projectRoot, 'Data', 'config');
dirResults  = fullfile(projectRoot, 'Results');
dirDerived  = fullfile(projectRoot, 'Results', 'derived');   % intermediate .mat files
dirFigures  = fullfile(projectRoot, 'Figures');

if ~exist(dirResults, 'dir'), mkdir(dirResults); end
if ~exist(dirDerived, 'dir'), mkdir(dirDerived); end
if ~exist(dirFigures, 'dir'), mkdir(dirFigures); end

% ---- 2. Recording parameters --------------------------------------------
fs        = 2000;                 % sampling rate of the ERP single trials (Hz)
nSamples  = 8001;                 % samples per trial
tERP      = (-4000:4000) / fs;    % time axis in seconds, stimulus at t = 0 (sample 4001)
tERPms    = tERP * 1000;          % same axis in milliseconds

% ---- 3. Channel map ------------------------------------------------------
% 8 epidural EEG channels.  Coordinates are (ML, AP) in mm relative to bregma
% as drawn in the implant map.  Channels 1-4 are on one hemisphere, 5-8 on
% the other; the two channels of a pair record the same cortical area.
chanNames   = {'PFC_L','SSC_L','AC_L','VC_L','PFC_R','SSC_R','AC_R','VC_R'};
chanArea    = {'PFC','SSC','AC','VC','PFC','SSC','AC','VC'};
chanHemi    = {'L','L','L','L','R','R','R','R'};
chanML      = [ 1.3  3.0  4.3  2.3  -1.3 -3.0 -4.3 -2.3];
chanAP      = [ 2.8 -1.5 -2.54 -3.9  2.8 -1.5 -2.54 -3.9];
areaNames   = {'PFC','SSC','AC','VC'};          % prefrontal, somatosensory, auditory, visual cortex
areaChannels = struct('PFC',[1 5],'SSC',[2 6],'AC',[3 7],'VC',[4 8]);
refML = 0.8;  refAP = -1.0;      % reference electrode
gndML = -1.7; gndAP = 1.3;       % ground electrode

% ---- 4. Frequency bands (Hz) ---------------------------------------------
% Bands are defined with a 1 Hz gap between them (1-4, 5-8, 9-12, 14-30,
% 31-55, 65-100) so that a frequency on a boundary is never counted twice.
% The edges are INCLUSIVE at both ends, i.e. the delta band is 1 <= f <= 4.
% The 56-64 Hz region is left out entirely because of the 60 Hz line noise.
% NOTE: the endpoints 55 Hz (low-gamma upper edge) and 65 Hz (high-gamma lower
% edge) are INCLUDED in their bands; the excluded gap is therefore the open
% interval 55 < f < 65 Hz, i.e. frequency bins at 55.2-64.8 Hz (0.2 Hz
% resolution) are not assigned to any band.
bandNames  = {'delta','theta','alpha','beta','lowGamma','highGamma'};
bandEdges  = [ 1 4;  5 8;  9 12;  14 30;  31 55;  65 100 ];
bandLabels = {'\delta 1-4','\theta 5-8','\alpha 9-12','\beta 14-30','low-\gamma 31-55','high-\gamma 65-100'};
% Two-line tick labels (name above, range below) for plots with the bands
% on the x axis (2026-12-19 meeting: frequency always on the x axis).
bandTicks  = {'\delta\newline1-4','\theta\newline5-8','\alpha\newline9-12','\beta\newline14-30','low-\gamma\newline31-55','high-\gamma\newline65-100'};

% ---- 5. Colours (colour-blind friendly, Okabe-Ito palette) ---------------
colWT   = [0.00 0.45 0.70];   % blue    (Okabe-Ito "blue")
colHet  = [0.80 0.00 0.60];   % magenta (readable for the common red-green colour deficiencies)
colGrey = [0.50 0.50 0.50];

% ---- 5b. ERP component windows (ms) -------------------------------------
% Windows were fixed after inspecting the grand averages of both genotypes
% pooled together; they are used identically for every channel and animal.
% "sign" tells whether the component is a maximum (+1) or a minimum (-1).
compAEP = struct( ...
    'name', {'N0',    'P1',     'N1'}, ...
    'win',  {[5 30],  [20 80],  [100 350]}, ...
    'sign', {-1,      +1,       -1});
compVEP = struct( ...
    'name', {'P1',    'N1',     'P2',      'N2',      'OFF'}, ...
    'win',  {[20 80], [30 180], [100 300], [250 450], [500 620]}, ...
    'sign', {+1,      -1,       +1,        -1,        +1});
% Note: the LED flash lasts 500 ms, so "OFF" is the response to light offset.
% Stimulus durations (ms), drawn as the stimulus bar above traces and maps:
% white-noise burst 100 ms (auditory), LED pulse 500 ms (visual).
stimDurAEP = 100;
stimDurVEP = 500;
genoNames  = {'WT','Het'};
genoColors = [colWT; colHet];

% ---- 6. Figure export ----------------------------------------------------
% Every figure is saved twice: PNG for quick viewing and SVG (vector) for
% the journal.  Width follows the journal guideline (85 mm half page,
% 170 mm full page).
figDPI = 300;
set(groot, 'defaultAxesFontName', 'Arial', 'defaultAxesFontSize', 8, ...
           'defaultTextFontName', 'Arial', 'defaultAxesTickDir', 'out', ...
           'defaultAxesBox', 'off', 'defaultLineLineWidth', 1);

% ---- 7. EEGLAB (only needed by the time-frequency analysis) --------------
% newtimef.m from EEGLAB is used to compute ERSP and ITC.  If EEGLAB is not
% already on the MATLAB path we look for a folder named "eeglab*" inside
% <projectRoot>/toolboxes and add it.
if ~exist('newtimef', 'file')
    eeglabCandidates = dir(fullfile(projectRoot, 'toolboxes', 'eeglab*'));
    eeglabCandidates = eeglabCandidates([eeglabCandidates.isdir]);
    if ~isempty(eeglabCandidates)
        % add the EEGLAB "functions" sub-folders (this is all newtimef needs;
        % starting the EEGLAB GUI is not required)
        eeglabRoot = fullfile(eeglabCandidates(1).folder, eeglabCandidates(1).name);
        addpath(eeglabRoot, genpath(fullfile(eeglabRoot, 'functions')));
    end
end
eeglabAvailable = exist('newtimef', 'file') > 0;

% ---- 8. Open Ephys analysis-tools (only needed for the stimulus-free blocks read from .continuous files)
% load_open_ephys_data_faster.m from https://github.com/open-ephys/analysis-tools reads the
% raw recordings in Fig5pre_prestim_basal_PSD.m and Fig5prepost_paired_PSD.m.  As with EEGLAB,
% put it on the MATLAB path or into <projectRoot>/toolboxes/analysis-tools*.
if ~exist('load_open_ephys_data_faster', 'file')
    oeCandidates = dir(fullfile(projectRoot, 'toolboxes', 'analysis-tools*'));
    oeCandidates = oeCandidates([oeCandidates.isdir]);
    if ~isempty(oeCandidates)
        addpath(fullfile(oeCandidates(1).folder, oeCandidates(1).name));
    end
end
oeLoaderAvailable = exist('load_open_ephys_data_faster', 'file') > 0;

clear eeglabCandidates oeCandidates
