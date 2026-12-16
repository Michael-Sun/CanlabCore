function outfiles = canlab_savefig(h, basepath, varargin)
% Save a figure to publication formats: editable vector (PDF, SVG) + raster preview (PNG)
%
% :Usage:
% ::
%
%     outfiles = canlab_savefig(h, basepath, [optional inputs])
%
% Research/manuscript figures should be stored as VECTOR graphics (PDF, SVG,
% EPS) so that fonts, lines, and colors stay editable in Illustrator / Inkscape /
% Affinity and render crisply at any size for journal submission. This helper
% writes one figure to several formats at once from a single call, and keeps a
% high-resolution PNG alongside for quick previews and for embedding in Word /
% PowerPoint (which rasterize anyway). Figures dominated by 3-D rendered content
% (surface renders, volume montages) do not vectorize usefully - pass 'novector'
% to write a high-DPI PNG only.
%
% ..
%     Author and copyright information:
%
%     Copyright (C) 2026  Michael Sun / CANlab
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     (at your option) any later version.
%
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%     GNU General Public License for more details.
% ..
%
% :Inputs:
%
%   **h:**
%        A figure handle (or axes / tiledlayout handle). If empty, gcf is used.
%
%   **basepath:**
%        Output path WITHOUT extension (char/string). Parent folders are
%        created if needed. One file is written per requested format, e.g.
%        basepath.pdf, basepath.svg, basepath.png.
%
% :Optional Inputs:
%
%   **'formats', [cellstr]:**
%        Formats to write; default {'pdf','svg','png'}. Any of
%        {'pdf','svg','eps','png'}. PDF/EPS/SVG are vector; PNG is raster.
%
%   **'resolution', [scalar]:**
%        DPI for the PNG (and for any rasterized content in vector files);
%        default 300.
%
%   **'novector' / 'vector', [logical]:**
%        'novector' (or 'vector', false) writes PNG only at the given
%        resolution - use for 3-D surface renders / montages that do not
%        vectorize. Default: write vector formats.
%
%   **'doverbose', [logical flag]:**
%        Verbose output; default = true. 'noverbose' to turn off.
%
% :Outputs:
%
%   **outfiles:**
%        Cell array of full paths to the files written.
%
% :Examples:
% ::
%
%     % A simple, vectorizable figure -> pdf + svg + png
%     imgs = load_image_set('emotionreg');
%     m = mean(imgs.dat, 2);
%     fh = figure; histogram(m); title('mean activation');
%     canlab_savefig(fh, fullfile(pwd, 'figures', 'mean_hist'));
%
%     % Only vector, no raster preview
%     canlab_savefig(fh, 'myfig', 'formats', {'pdf','svg'});
%
%     % A 3-D surface render: high-DPI PNG only
%     o2 = canlab_results_fmridisplay(threshold(ttest(imgs), .01, 'unc'));
%     canlab_savefig(gcf, 'surface_render', 'novector', 'resolution', 400);
%
% :References:
%   MATLAB exportgraphics (ContentType 'vector') and print -dsvg.
%
% :See also:
%   exportgraphics, print, saveas, canlab_results_fmridisplay

% ..
%    Programmers' notes:
%    2026 Michael Sun - created. Wraps exportgraphics (pdf/eps/png) + print
%    (-dsvg) so a research figure is saved once in all publication formats.
% ..

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------

% Parse special command keywords and remove them before inputParser
dovector = true;
novec_idx = strcmpi(varargin, 'novector');
if any(novec_idx), dovector = false; varargin(novec_idx) = []; end

verbose = true;
verbose_idx = strcmpi(varargin, 'noverbose');
if any(verbose_idx), verbose = false; varargin(verbose_idx) = []; end

p = inputParser;
p.addRequired('h');
p.addRequired('basepath', @(x) ischar(x) || isstring(x));
p.addParameter('formats', {'pdf','svg','png'}, @(x) iscellstr(x) || isstring(x));
p.addParameter('resolution', 300, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('vector', dovector, @(x) islogical(x) || isnumeric(x));
p.addParameter('doverbose', verbose, @(x) islogical(x) || isnumeric(x));

p.parse(h, char(basepath), varargin{:});

h          = p.Results.h;
basepath   = char(p.Results.basepath);
formats    = lower(cellstr(p.Results.formats));
resolution = p.Results.resolution;
dovector   = logical(p.Results.vector);
doverbose  = logical(p.Results.doverbose);

% -------------------------------------------------------------------------
% Resolve handles and output folder
% -------------------------------------------------------------------------

if isempty(h), h = gcf; end
fh = ancestor(h, 'figure');           % need the figure for print -dsvg
if isempty(fh), fh = h; end

[outdir, ~, ~] = fileparts(basepath);
if ~isempty(outdir) && ~exist(outdir, 'dir'), mkdir(outdir); end

% If vector is off, keep only raster formats (default to png)
if ~dovector
    formats = intersect(formats, {'png'});
    if isempty(formats), formats = {'png'}; end
end

% -------------------------------------------------------------------------
% Write each format
% -------------------------------------------------------------------------

outfiles = {};
for i = 1:numel(formats)
    fmt = formats{i};
    outfile = [basepath '.' fmt];
    try
        switch fmt
            case 'png'
                exportgraphics(h, outfile, 'Resolution', resolution);
            case {'pdf', 'eps'}
                exportgraphics(h, outfile, 'ContentType', 'vector', 'Resolution', resolution);
            case 'svg'
                print(fh, '-dsvg', '-vector', outfile);
            otherwise
                warning('canlab_savefig:unknownFormat', 'Skipping unknown format: %s', fmt);
                continue
        end
        outfiles{end+1} = outfile; %#ok<AGROW>
        if doverbose, fprintf('  wrote %s\n', outfile); end
    catch ME
        warning('canlab_savefig:writeFailed', 'Failed to write %s (%s)', outfile, ME.message);
    end
end

end
