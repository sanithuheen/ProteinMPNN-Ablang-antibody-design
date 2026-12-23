% FIGURE4_DISPLACEMENT_HEATMAP
% Figure 4 - per-residue displacement heatmap, one panel per system.
%
% Just press Run. Everything you might want to change is in the CONFIG
% block below - edit CSV_PATH to point at your data file and go.
%
% TWO FIGURES OPEN, ONE PER SYSTEM. 9NH7 and 9NFU are separate panels with
% different residues and a different number of arms; they are never pooled.
% Place them side by side as Fig. 4a and 4b.
%
%   Rows    : antigen-contact residues in sequence order (ref_aa + resnum),
%             grouped by CDR loop with a separating line.
%   Columns : tierb_full_baseline, tierb_h3prot, tierb_anchor, tierb_full_ensemble
%             The anchor arm is defined only on 9NH7 and is omitted from the
%             9NFU panel, which carries three columns.
%   Cells   : mean_displacement (Angstrom), printed in each cell.
%   Scale   : sequential, 0 to CLIP A, clipped above with a "*" marker.
%
%   Tier A arms (abl_others_*) and the main baseline/ensemble arms are
%   excluded on purpose - their CDR-H3 is native and their displacements
%   run to ~13 A, which would flatten the colour scale.
%
% CAPTION NOTE
%   The single-position arm is defined only on 9NH7: the protected position
%   is the CDR-H3 anchor contacting the camelid hallmark face, which has no
%   counterpart in an scFv.
%   Do not claim per-residue monotonicity - on 9NH7, G107 runs
%   0.54 / 1.40 / 1.38 / 2.76, so anchor sits 0.02 A below h3prot there.

clear; close all; clc;

%% ======================= CONFIG =======================

% Full path to the data file. Windows paths work too, e.g.
%   CSV_PATH = 'C:\Users\you\work\diag_by_residue.csv';
CSV_PATH = '../contact_analysis/contact_analysis_ablation/diag_by_residue.csv';

% Where the figures are written. Leave '' to use the CSV's own folder.
OUT_DIR = '';

% Colour ramp. Palette-based options, built from the supplied swatch:
%   'paper'      pale -> teal -> deep indigo  (full range, the default)
%   'teal'       pale -> teal only            (shallower, single hue)
%   'indigo'     pale -> deep indigo only     (single hue)
% Generic options: 'blue' 'green' 'orange' 'red' 'grey'
% Or your own Nx3 RGB anchors, light first, e.g. [255 247 243; 103 0 31]
COLOUR = 'paper';

% Top of the colour scale, Angstrom. Values above this are clipped and
% printed with a trailing "*".
CLIP = 7.0;

% Output format: 'pdf', 'png' or 'both'
FORMAT = 'both';

% Text appearance
FONT_SIZE  = 9;              % axis labels and tick labels
CELL_FONT  = 9;              % numbers inside the cells
TEXT_DARK  = [0 0 0];        % colour of text on pale cells
TEXT_LIGHT = [1 1 1];        % colour of text on dark cells
FLIP_AT    = 0.62;           % fraction of the scale where text flips to light

%% ===================== END CONFIG - NO EDITS BELOW ======================

ANGSTROM = char(197);        % A with a ring - avoids any TeX escape
ALPHA    = char(945);        % lowercase alpha

CSV_PATH = resolvePath(CSV_PATH);
if ~isfile(CSV_PATH)
    error('figure4:noData', ...
        ['Cannot find the data file:\n  %s\n' ...
         'Edit CSV_PATH at the top of this script.'], CSV_PATH);
end

outDir = OUT_DIR;
if isempty(outDir), outDir = fileparts(CSV_PATH); end
if isempty(outDir), outDir = pwd; end
if ~isfolder(outDir), mkdir(outDir); end

cmap = buildColormap(COLOUR, 256);

% Arms per system. 9NFU has no single-position (anchor) arm, so that column
% is dropped rather than drawn empty.
PANELS = struct( ...
    'system', {'9NH7', '9NFU'}, ...
    'arms',   {{'tierb_full_baseline','tierb_h3prot','tierb_anchor','tierb_full_ensemble'}, ...
               {'tierb_full_baseline','tierb_h3prot','tierb_full_ensemble'}}, ...
    'labels', {{'baseline','h3prot','anchor','ensemble'}, ...
               {'baseline','h3prot','ensemble'}});

LOOP_ORDER = {'H1','H2','H3','L1','L2','L3'};

%% -------------------------------------------------------------------- data
T = readtable(CSV_PATH, 'TextType','char');
req = {'structure','loop','resnum','method','ref_aa','mean_displacement'};
miss = setdiff(req, T.Properties.VariableNames);
if ~isempty(miss)
    error('figure4:badColumns', 'Missing column(s): %s', strjoin(miss, ', '));
end
for v = {'structure','loop','method','ref_aa'}
    if ~iscell(T.(v{1})), T.(v{1}) = cellstr(T.(v{1})); end
    T.(v{1}) = strtrim(T.(v{1}));
end

%% ------------------------------------------------------------------ panels
for s = 1:numel(PANELS)
    sys  = PANELS(s).system;
    arms = PANELS(s).arms;
    labs = PANELS(s).labels;

    S = T(strcmp(T.structure, sys), :);
    if isempty(S)
        warning('figure4:noRows', 'No rows for %s - skipping.', sys);
        continue;
    end

    % rows: unique contact residues, ordered by loop then residue number
    [resKey, ia] = unique(S.resnum, 'stable');
    rowLoop = S.loop(ia);
    rowAA   = S.ref_aa(ia);
    loopRank = zeros(numel(rowLoop),1);
    for i = 1:numel(rowLoop)
        k = find(strcmp(LOOP_ORDER, rowLoop{i}), 1);
        if isempty(k), k = numel(LOOP_ORDER) + 1; end
        loopRank(i) = k;
    end
    [~, ord] = sortrows([loopRank(:), resKey(:)]);
    resKey = resKey(ord); rowLoop = rowLoop(ord); rowAA = rowAA(ord);

    nR = numel(resKey); nC = numel(arms);
    M  = nan(nR, nC);
    for i = 1:nR
        for j = 1:nC
            k = S.resnum == resKey(i) & strcmp(S.method, arms{j});
            if any(k), M(i,j) = mean(S.mean_displacement(k)); end
        end
    end

    gone = arms(all(isnan(M), 1));
    if ~isempty(gone)
        warning('figure4:missingArm', ...
            'No rows for %s on %s - that column will be blank.', ...
            strjoin(gone, ', '), sys);
    end

    rowLabels = cell(nR,1);
    for i = 1:nR
        rowLabels{i} = sprintf('%s%d', rowAA{i}, resKey(i));
    end

    % ------------------------------------------------------------ draw
    f = figure('Color','w', 'Units','centimeters', ...
               'Position',[2 2 2.1*nC + 4.5, 1.05*nR + 4.2], ...
               'PaperPositionMode','auto', ...
               'Name',[sys ' displacement'], 'NumberTitle','off');
    ax = axes(f); hold(ax, 'on');

    Mclip = min(M, CLIP);
    imagesc(ax, Mclip, 'AlphaData', ~isnan(Mclip));
    set(ax, 'YDir','reverse', 'CLim',[0 CLIP], 'Color','w');
    colormap(ax, cmap);

    for i = 1:nR
        for j = 1:nC
            if isnan(M(i,j)), continue; end
            if M(i,j) > CLIP
                txt = sprintf('%.1f*', M(i,j)); fw = 'bold';
            else
                txt = sprintf('%.2f', M(i,j));  fw = 'bold';
            end
            if Mclip(i,j) > FLIP_AT*CLIP
                col = TEXT_LIGHT;
            else
                col = TEXT_DARK;
            end
            text(ax, j, i, txt, 'HorizontalAlignment','center', ...
                 'VerticalAlignment','middle', 'FontSize',CELL_FONT, ...
                 'FontWeight',fw, 'Color',col, 'Interpreter','none');
        end
    end

    % loop separators and loop labels
    bounds = find(~strcmp(rowLoop(1:end-1), rowLoop(2:end)));
    for b = bounds(:)'
        plot(ax, [0.5 nC+0.5], [b+0.5 b+0.5], 'k-', 'LineWidth', 1.6);
    end
    uloops = unique(rowLoop, 'stable');
    for u = 1:numel(uloops)
        idx = find(strcmp(rowLoop, uloops{u}));
        text(ax, nC+0.70, mean(idx), ['CDR-' uloops{u}], ...
             'FontSize',FONT_SIZE, 'FontWeight','bold', 'Color',TEXT_DARK, ...
             'HorizontalAlignment','left', 'Interpreter','none');
    end

    set(ax, 'XTick',1:nC, 'XTickLabel',labs, ...
            'YTick',1:nR, 'YTickLabel',rowLabels, ...
            'TickLength',[0 0], 'FontSize',FONT_SIZE, 'FontWeight','bold', ...
            'Box','on', 'Layer','top', ...
            'XColor',TEXT_DARK, 'YColor',TEXT_DARK, ...
            'TickLabelInterpreter','none');
    xlim(ax, [0.5 nC+0.5]); ylim(ax, [0.5 nR+0.5]);
    ax.XAxisLocation = 'top';
    ax.Position(3) = ax.Position(3) * 0.84;   % room for the loop labels

    titleStr = [sys '  -  mean C' ALPHA ' displacement (' ANGSTROM ')'];
    title(ax, titleStr, 'FontSize',FONT_SIZE+2, 'FontWeight','bold', ...
          'Color',TEXT_DARK, 'Interpreter','none');

    cb = colorbar(ax, 'southoutside');
    cb.FontSize = FONT_SIZE - 1;
    cb.Color    = TEXT_DARK;
    set(cb.Label, 'Interpreter','none', ...
        'String', sprintf('mean displacement (%s), clipped at %g', ANGSTROM, CLIP), ...
        'FontSize', FONT_SIZE, 'Color', TEXT_DARK);

    base = fullfile(outDir, sprintf('fig4_displacement_%s', sys));
    switch lower(FORMAT)
        case 'pdf',  print(f, [base '.pdf'], '-dpdf', '-vector');
        case 'png',  print(f, [base '.png'], '-dpng', '-r300');
        otherwise
            print(f, [base '.pdf'], '-dpdf', '-vector');
            print(f, [base '.png'], '-dpng', '-r300');
    end
    fprintf('wrote %s  (%d residues x %d arms)\n', base, nR, nC);
end

%% ----------------------------------------------------------------- helpers
function pth = resolvePath(pth)
pth = char(pth);
if startsWith(pth, '~')
    if ispc, home = getenv('USERPROFILE'); else, home = getenv('HOME'); end
    if ~isempty(home), pth = fullfile(home, pth(2:end)); end
end
end

function cmap = buildColormap(spec, n)
% Light-to-dark sequential ramp. Accepts a built-in name or an Nx3 matrix of
% anchor colours (light first); linearly interpolated to n levels.
if isnumeric(spec)
    anchors = spec;
    if max(anchors(:)) > 1, anchors = anchors / 255; end
    if size(anchors,1) < 2
        anchors = [1 1 1; anchors];       % white -> the given colour
    end
else
    switch lower(char(spec))
        case {'paper','palette','default'}
            % Supplied swatch, light to dark. #afa9c4 is deliberately left
            % out: it is lighter than #3fa7a0, so placing it between them
            % would make the ramp brighten in the middle.
            anchors = hex2rgb({'#f1f1f1','#bbd8d5','#82c0ba','#3fa7a0', ...
                               '#706698','#2e2a6e'});
        case {'teal','palette-teal'}
            anchors = hex2rgb({'#f1f1f1','#bbd8d5','#82c0ba','#3fa7a0'});
        case {'indigo','palette-indigo','violet'}
            anchors = hex2rgb({'#f1f1f1','#afa9c4','#706698','#2e2a6e'});
        case {'blue','b'}
            anchors = [0.969 0.976 0.992; 0.871 0.918 0.969; 0.682 0.816 0.902
                       0.455 0.678 0.820; 0.270 0.510 0.706; 0.129 0.345 0.580
                       0.031 0.188 0.420];
        case {'green','g'}
            anchors = [0.969 0.988 0.961; 0.898 0.961 0.878; 0.780 0.914 0.753
                       0.631 0.851 0.608; 0.455 0.769 0.463; 0.192 0.639 0.329
                       0.000 0.427 0.173];
        case {'orange','amber'}
            anchors = [1.000 0.961 0.922; 0.996 0.902 0.808; 0.992 0.816 0.635
                       0.992 0.682 0.420; 0.992 0.553 0.235; 0.945 0.412 0.075
                       0.600 0.240 0.020];
        case {'red','crimson'}
            anchors = [1.000 0.961 0.941; 0.996 0.878 0.824; 0.988 0.733 0.631
                       0.988 0.573 0.447; 0.984 0.416 0.290; 0.937 0.231 0.173
                       0.600 0.055 0.082];
        case {'grey','gray','mono'}
            anchors = [1.000 1.000 1.000; 0.906 0.906 0.906; 0.780 0.780 0.780
                       0.600 0.600 0.600; 0.412 0.412 0.412; 0.239 0.239 0.239
                       0.000 0.000 0.000];
        otherwise
            error('figure4:badColour', ...
                ['Unknown colour "%s". Use paper, teal, indigo, blue, ' ...
                 'green, orange, red, grey, or an Nx3 RGB matrix.'], char(spec));
    end
end
x  = linspace(0, 1, size(anchors,1));
xi = linspace(0, 1, n);
cmap = [interp1(x, anchors(:,1), xi)', ...
        interp1(x, anchors(:,2), xi)', ...
        interp1(x, anchors(:,3), xi)'];
cmap = min(max(cmap, 0), 1);
end

function rgb = hex2rgb(hexes)
% Cell array of '#rrggbb' strings -> Nx3 matrix in 0-1.
if ischar(hexes), hexes = {hexes}; end
rgb = zeros(numel(hexes), 3);
for i = 1:numel(hexes)
    h = strrep(char(hexes{i}), '#', '');
    rgb(i,:) = [hex2dec(h(1:2)), hex2dec(h(3:4)), hex2dec(h(5:6))] / 255;
end
end