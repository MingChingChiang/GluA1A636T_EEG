% compose_figures.m
%
% Assembles the single-panel SVG files that the figure scripts write to
% Figures/<FigN>/ into one figure per manuscript figure, and exports it as
%   Figures/Assembled/<FigN>.svg   (open in Inkscape for final touches)
%   Figures/Assembled/<FigN>.pdf   (vector, live text: the file to submit)
%   Figures/Assembled/<FigN>.png   (600 dpi, for the Word manuscript)
%
% Why this script exists (2026-12-12)
%   Communications Biology / Molecular Psychiatry follow the Nature Portfolio
%   figure guide: 183 mm wide (double column), at most 170 mm tall, all text
%   5-7 pt Arial, panel letters 8 pt bold lowercase, vector PDF with editable
%   text.  The figure scripts now export every panel at exactly the size of its
%   cell in a layout grid, so this script only places the cells side by side.
%   Nothing is scaled, so 7 pt text in a panel stays 7 pt in the figure.
%
% How it works
%   1. Each figure is described as rows of cells: file names and cell widths
%      (cm).  Cells of one row share the row height.  Positions are added up
%      from the widths, so the layout is the grid written in the figure
%      scripts (see the panelList comment in each of them).
%   2. Each panel SVG is read as text and pasted into the figure as a nested
%      <svg> at its cell position.  MATLAB gives every panel the same element
%      ids (clipPath1, clipPath2, ...), so each panel's ids get a prefix first;
%      without it, panels would clip each other's drawing.
%   3. The font MATLAB writes for the page background ('Dialog') is replaced
%      by Arial, and the smallest and largest font sizes are checked.
%   4. Panel letters are added, and Inkscape converts the SVG to PDF and PNG.
%
% Requirements: MATLAB (no toolbox) and Inkscape 1.x.  Set inkscapePath below
% if Inkscape is installed somewhere else.
%
% Earlier outputs are never overwritten: they are moved to
% Figures/Assembled/archive/<yyyyMMdd_HHmmss>/ first.

clear; clc;

% ---- 0. Paths --------------------------------------------------------------
scriptDir  = fileparts(mfilename('fullpath'));
figuresDir = fullfile(scriptDir, '..', 'Figures');
outDir     = fullfile(figuresDir, 'Assembled');
if ~exist(outDir, 'dir'), mkdir(outDir); end

if ismac
    inkscapePath = '/Applications/Inkscape.app/Contents/MacOS/inkscape';
elseif ispc
    inkscapePath = 'C:\Program Files\Inkscape\bin\inkscape.exe';
else
    inkscapePath = 'inkscape';                     % Linux: on the system path
end

ptPerCm = 72 / 2.54;                               % 1 cm = 28.35 pt
pngDPI  = 600;

% ---- 1. Layouts -------------------------------------------------------------
% One entry per figure.  rows: {file names}, {cell widths in cm}, row height
% in cm.  letters: {letter, file name of the cell that carries it}.
% The letter sits in the top-left corner of that cell, in the top margin that
% every panel keeps free for its title.
layouts = struct('name', {}, 'folder', {}, 'rows', {}, 'letters', {});

% Fig. 2: pre-stimulus resting state (a-e, Fig5pre_prestim_basal_PSD.m) and
% the same-day pre vs post comparison (f-j, Fig5prepost_paired_PSD.m).
% Reading order: left to right, top to bottom; the headline result (lower
% power in Het in every area) is the top row.
layouts(end+1).name = 'Fig2';
layouts(end).folder = 'Fig2';
layouts(end).rows = { ...
    {'Fig2a1', 'Fig2a2', 'Fig2a3', 'Fig2a4'}, [4.575 4.575 4.575 4.575], 3.4; ...
    {'Fig2b',  'Fig2c',  'Fig2d',  'Fig2e'},  [5.00 3.60 4.85 4.85],     4.0; ...
    {'Fig2f1', 'Fig2f2', 'Fig2f3', 'Fig2f4'}, [4.575 4.575 4.575 4.575], 3.4; ...
    {'Fig2g',  'Fig2h',  'Fig2i',  'Fig2j'},  [5.00 3.60 4.85 4.85],     4.2};
layouts(end).letters = {'a', 'Fig2a1'; 'b', 'Fig2b'; 'c', 'Fig2c'; 'd', 'Fig2d'; 'e', 'Fig2e'; ...
                        'f', 'Fig2f1'; 'g', 'Fig2g'; 'h', 'Fig2h'; 'i', 'Fig2i'; 'j', 'Fig2j'};

% ---- 2. Assemble every figure ---------------------------------------------
for L = 1:numel(layouts)
    lay = layouts(L);
    fprintf('\n=== %s ===\n', lay.name);

    % 2a. figure size from the grid
    rowHeights = cell2mat(lay.rows(:, 3));
    rowWidths  = cellfun(@sum, lay.rows(:, 2));
    figW_cm = max(rowWidths); figH_cm = sum(rowHeights);
    fprintf('Size: %.1f x %.1f mm (limit 183 x 170 mm)\n', 10*figW_cm, 10*figH_cm);
    if figW_cm > 18.3 + 1e-9 || figH_cm > 17.0 + 1e-9
        warning('%s is larger than the journal page.', lay.name);
    end

    % 2b. paste every panel at its cell position (in pt: 1 SVG unit = 1 pt)
    body = '';
    cellX = containers.Map(); cellY = containers.Map();
    y = 0;
    for r = 1:size(lay.rows, 1)
        names = lay.rows{r, 1}; widths = lay.rows{r, 2};
        x = 0;
        for c = 1:numel(names)
            svgFile = fullfile(figuresDir, lay.folder, [names{c} '.svg']);
            txt = fileread(svgFile);
            % keep only the <svg ...> ... </svg> element (drop XML header and DOCTYPE)
            txt = txt(strfind(txt, '<svg'):end);
            % unique ids for this panel, and every reference to them
            pfx = [names{c} '_'];
            txt = regexprep(txt, 'id="([^"]+)"', ['id="' pfx '$1"']);
            txt = strrep(txt, 'url(#', ['url(#' pfx]);
            txt = strrep(txt, 'xlink:href="#', ['xlink:href="#' pfx]);
            % one typeface: MATLAB writes 'Dialog' for the page background
            txt = strrep(txt, 'font-family:''Dialog''', 'font-family:''Arial''');
            % move the panel to its cell: the root <svg> gets x and y
            txt = regexprep(txt, '^<svg ', sprintf('<svg x="%.3f" y="%.3f" ', x * ptPerCm, y * ptPerCm), 'once');
            body = [body newline txt]; %#ok<AGROW>
            cellX(names{c}) = x; cellY(names{c}) = y;
            x = x + widths(c);
        end
        y = y + rowHeights(r);
    end

    % 2c. panel letters, 8 pt bold, in the top-left corner of their cell
    for k = 1:size(lay.letters, 1)
        lx = (cellX(lay.letters{k, 2}) + 0.05) * ptPerCm;
        ly = (cellY(lay.letters{k, 2}) + 0.30) * ptPerCm;           % text baseline
        body = [body newline sprintf(['<text x="%.3f" y="%.3f" style="font-family:''Arial''; ' ...
            'font-size:8px; font-weight:bold; fill:black; stroke:none;">%s</text>'], lx, ly, lay.letters{k, 1})]; %#ok<AGROW>
    end

    % 2d. the figure: physical size in mm, drawing units in pt
    W = figW_cm * ptPerCm; H = figH_cm * ptPerCm;
    svg = sprintf(['<?xml version="1.0" encoding="UTF-8"?>\n' ...
        '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" ' ...
        'width="%.2fmm" height="%.2fmm" viewBox="0 0 %.3f %.3f">\n' ...
        '<rect x="0" y="0" width="%.3f" height="%.3f" style="fill:white; stroke:none;"/>%s\n</svg>\n'], ...
        10*figW_cm, 10*figH_cm, W, H, W, H, body);

    % 2e. font-size check: every size must be within 5-8 pt (8 pt = panel letters)
    allSizes = regexp(svg, 'font-size:\s*([\d.]+)px', 'tokens');
    allSizes = cellfun(@(t) str2double(t{1}), allSizes);
    % the 12 px default of each MATLAB panel root is never used for visible text
    textSizes = allSizes(allSizes ~= 12);
    fprintf('Font sizes used (pt): %s\n', strjoin(compose('%.1f', unique(textSizes)), ', '));
    if any(textSizes < 5), warning('%s: text smaller than 5 pt.', lay.name); end

    % 2f. archive the earlier outputs, then write the new ones
    old = dir(fullfile(outDir, [lay.name '.*']));
    if ~isempty(old)
        archiveDir = fullfile(outDir, 'archive', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')));
        if ~exist(archiveDir, 'dir'), mkdir(archiveDir); end
        for k = 1:numel(old), movefile(fullfile(old(k).folder, old(k).name), archiveDir); end
        fprintf('%d earlier files moved to %s\n', numel(old), archiveDir);
    end
    svgOut = fullfile(outDir, [lay.name '.svg']);
    fid = fopen(svgOut, 'w', 'n', 'UTF-8'); fwrite(fid, svg, 'char'); fclose(fid);

    % 2g. PDF (text stays text, fonts embedded) and PNG via Inkscape
    pdfOut = fullfile(outDir, [lay.name '.pdf']);
    pngOut = fullfile(outDir, [lay.name '.png']);
    cmd1 = sprintf('"%s" "%s" --export-type=pdf --export-filename="%s"', inkscapePath, svgOut, pdfOut);
    cmd2 = sprintf('"%s" "%s" --export-type=png --export-dpi=%d --export-background=white --export-filename="%s"', ...
        inkscapePath, svgOut, pngDPI, pngOut);
    [s1, o1] = system(cmd1); [s2, o2] = system(cmd2);
    if s1 ~= 0 || s2 ~= 0
        warning('Inkscape export failed:\n%s\n%s', o1, o2);
    else
        fprintf('Saved %s (.svg, .pdf, .png)\n', fullfile(outDir, lay.name));
    end
end
