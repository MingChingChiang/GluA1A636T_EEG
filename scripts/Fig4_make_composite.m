% Fig4_make_composite.m
% -------------------------------------------------------------------------
% Combine the six connectivity panels into ONE composite Figure 4.
%
% WHY THIS SCRIPT EXISTS
% ----------------------
% Fig4_connectivity.m writes six separate images: a network view and an
% electrode view for each of three conditions (ongoing, auditory, visual).
% Journals expect one figure per figure number, so this script stitches
% them into a single file.
%
% The six source images cannot simply be stacked.  Each carries its own
% multi-line title block explaining the conventions, and those conventions
% are identical across all six, so a raw stack would repeat the same
% paragraph six times and waste most of the page.  This script therefore:
%
%   1. crops the title block off each source image, keeping only the band
%      grid (each source is itself a 2 x 3 grid of frequency bands);
%   2. trims surrounding white margin so the panels sit close together;
%   3. arranges them as a 3 x 2 grid - one row per condition, network view
%      on the left and electrode view on the right - because stacking all
%      six in a single column gives an aspect ratio near 3.5:1 that no
%      journal page can carry;
%   4. adds a short panel label (a-f);
%   5. leaves the shared conventions to the figure legend in the manuscript.
%
% The crop row is found automatically: the title block is separated from the
% first row of panels by a wide band of blank pixels, so the script looks
% for the first blank run taller than a threshold and cuts there.  Nothing
% is hard-coded to a particular image size.
%
%
% INPUT   Figures/Fig4_{areamatrix,network}_{AEP,VEP}.png            (main)
%         Figures/Fig4_{areamatrix,network}_Between.png              (supp)
%         The area matrix sits in the left column and the network view in
%         the right one (meeting item M8: order swapped, 8 x 8 electrode
%         matrices replaced by the hemisphere-averaged 4 x 4 area matrices).
% OUTPUT  Figures/Fig4_connectivity_composite.png / .pdf             (main)
%         Figures/FigS6_between_stimuli_composite.png / .pdf         (supp)
%
% Plain top-to-bottom MATLAB.
% -------------------------------------------------------------------------

clear; clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'config_project.m'));

fprintf('\n=== Fig 4 composite ===\n\n');

% ---- 1. Panels, in the order they appear in the manuscript legend -------
% Two composites are built: the main Figure 4 (3 conditions x 2 views) and a
% supplementary figure holding the two late post-stimulus conditions.
% Two composites are built.
%   Figure 4  : the two STIMULUS conditions, which carry the result.  Putting
%               auditory and visual side by side makes the contrast the point of
%               the figure - the gamma collapse under sound against the null
%               visual row - instead of burying it among mostly-empty panels.
%   Figure S6 : the between-stimuli window.  It is the control condition that
%               licenses the trait-vs-state reading, but it has only three
%               significant cells and no gamma effect, so it does not need main-
%               figure space; the Results refer to it in one sentence.
composites = struct( ...
    'out',    {'Fig4_connectivity_composite', 'FigS6_between_stimuli_composite'}, ...
    'panels', { ...
       { 'Fig4_areamatrix_AEP',     'a   Area matrix, auditory stimulation'; ...
         'Fig4_areamatrix_VEP',     'b   Area matrix, visual stimulation'; ...
         'Fig4_network_AEP',        'c   Network view, auditory stimulation'; ...
         'Fig4_network_VEP',        'd   Network view, visual stimulation'}, ...
       { 'Fig4_areamatrix_Between', 'a   Area matrix, between stimuli'; ...
         'Fig4_network_Between',    'b   Network view, between stimuli'} });

for iComp = 1:numel(composites)
panels = composites(iComp).panels;
nPanel = size(panels, 1);
if ~all(cellfun(@(f) exist(fullfile(dirFigures, [f '.png']), 'file') > 0, panels(:,1)))
    fprintf('skipping %s: source panels not found\n', composites(iComp).out);
    continue
end

minBlankRun = 25;     % px; a blank run this tall marks the end of a title block
padWhite    = 12;     % px of white kept around each cropped panel
labelBand   = 150;    % px of white above each row for its panel label
labelFontPx = 46;     % label font size in PIXELS (the panels are ~1000 px tall,
                      % so a default 12 pt label would be invisible)

% ---- 2. Load, crop the title block, trim the margins --------------------
crops = cell(nPanel, 1);
widths = zeros(nPanel, 1);

for i = 1:nPanel
    I = imread(fullfile(dirFigures, [panels{i,1} '.png']));
    G = rgb2gray(I);
    ink = any(G < 200, 2);                      % rows that contain any mark
    r = find(ink);

    % The title block is the first group of inked rows.  Find the first
    % blank run taller than minBlankRun and cut immediately after it.
    gaps = diff(r);
    k = find(gaps > minBlankRun, 1, 'first');
    if isempty(k)
        top = 1;                                % no title block detected
    else
        top = r(k + 1);                         % first row of the panel grid
    end

    J = I(top:end, :, :);

    % Trim white margin on all four sides of what is left.
    G2 = rgb2gray(J);
    rowInk = find(any(G2 < 200, 2));
    colInk = find(any(G2 < 200, 1));
    J = J(max(1, rowInk(1) - padWhite) : min(size(J,1), rowInk(end) + padWhite), ...
          max(1, colInk(1) - padWhite) : min(size(J,2), colInk(end) + padWhite), :);

    crops{i}  = J;
    widths(i) = size(J, 2);
    fprintf('%-24s cropped %4d rows of title, panel now %d x %d\n', ...
        panels{i,1}, top - 1, size(J,1), size(J,2));
end

% ---- 3. Arrange as 3 rows (condition) x 2 columns (view) ---------------
% Row order matches the manuscript: between stimuli, auditory, visual.
% Left column is the network view, right column the electrode view.
% Left column = network view, right column = electrode view, one row per
% condition.  With 6 panels that is 3 rows; with 4 panels, 2 rows.
half  = nPanel / 2;
order = [(1:half)', (half+1:nPanel)'];
nRow = size(order, 1);
nCol = size(order, 2);

colW = zeros(1, nCol);
rowH = zeros(1, nRow);
for c = 1:nCol
    colW(c) = max(cellfun(@(x) size(x,2), crops(order(:,c))));
end
for r = 1:nRow
    rowH(r) = max(cellfun(@(x) size(x,1), crops(order(r,:))));
end

gutter  = 40;                      % px between columns
totalW  = sum(colW) + gutter;
totalH  = sum(rowH) + nRow * labelBand;

figC = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', ...
    'Position', [50 50 totalW totalH]);

yCursor = totalH;
for r = 1:nRow
    for c = 1:nCol
        i = order(r, c);
        J = crops{i};
        xLeft = (c - 1) * (colW(1) + gutter);

        % Panel label, in the band above this row.
        annotation(figC, 'textbox', ...
            [(xLeft + 20) / totalW, (yCursor - labelBand*0.95) / totalH, ...
             colW(c) / totalW, labelBand*0.9 / totalH], ...
            'String', panels{i,2}, 'EdgeColor', 'none', ...
            'FontUnits', 'pixels', 'FontSize', labelFontPx, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

        % The panel image, top-aligned within its row.
        ax = axes('Parent', figC, 'Units', 'normalized', ...
            'Position', [xLeft / totalW, ...
                         (yCursor - labelBand - size(J,1)) / totalH, ...
                         size(J,2) / totalW, size(J,1) / totalH]);
        image(ax, J);
        axis(ax, 'off', 'image');
    end
    yCursor = yCursor - labelBand - rowH(r);
end

% ---- 5. Write the composite ---------------------------------------------
% Export at the figure's own pixel size: -r0 keeps 1 figure pixel = 1 image
% pixel, so the composite is not silently upscaled.
set(figC, 'PaperUnits', 'points', 'PaperPositionMode', 'auto');
pp = get(figC, 'Position');
set(figC, 'PaperSize', pp(3:4), 'PaperPosition', [0 0 pp(3:4)]);

outPng = fullfile(dirFigures, [composites(iComp).out '.png']);
print(figC, outPng, '-dpng', '-r0');
close(figC);

% ---- 6. Wrap the PNG in a PDF for the LaTeX build ----------------------
% Printing this figure straight to PDF fails: the canvas is ~7500 px on a
% side and MATLAB's vector renderer gives up, leaving a blank 1 kB file.
% The panels are raster images anyway, so nothing is lost by placing the
% finished PNG on a correctly sized page instead.
C = imread(outPng);
aspect = size(C,1) / size(C,2);
wCm = 17;  hCm = wCm * aspect;              % 17 cm = journal page width

figP = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
    'Position', [1 1 wCm hCm], 'PaperUnits', 'centimeters', ...
    'PaperSize', [wCm hCm], 'PaperPosition', [0 0 wCm hCm]);
axes('Parent', figP, 'Position', [0 0 1 1]);
image(C); axis off image;
print(figP, fullfile(dirFigures, [composites(iComp).out '.pdf']), '-dpdf', '-r300');
close(figP);

info = imfinfo(outPng);
pdfInfo = dir(fullfile(dirFigures, [composites(iComp).out '.pdf']));
fprintf('\nWrote %s (%d x %d)\n', outPng, info.Height, info.Width);
fprintf('Wrote %s (%.2f MB)\n', pdfInfo.name, pdfInfo.bytes/1e6);
if pdfInfo.bytes < 50000
    warning('The PDF looks empty - check the renderer.');
end
end   % of the loop over composites
fprintf('=== done ===\n');
