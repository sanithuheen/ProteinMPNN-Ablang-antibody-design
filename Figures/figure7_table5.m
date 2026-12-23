function make_table5(csvPath, outStem)
% MAKE_TABLE5  Build TABLE V - Humanness, Tier B arms, by chain.
%
%   make_table5                      uses ./oasis_tierb_statistics.csv
%   make_table5(csvPath)             reads the named CSV
%   make_table5(csvPath, outStem)    writes <outStem>.pdf/.png/.tex
%
% Source: oasis_tierb_statistics.csv (Ablation_results/Oasis_TierB_results/).
% Rows are arm x chain. Columns: n, distinct sequences, mean, median, SD,
% difference vs the ensemble with CI, difference vs the baseline with CI,
% retention with CI. Nothing is recomputed here - every number is read
% straight out of the CSV.
%
% Outputs: a vector PDF and a 300 dpi PNG of the rendered table, plus a
% LaTeX booktabs version you can paste into the manuscript.

if nargin < 1 || isempty(csvPath), csvPath = '../Ablation_results/Oasis_TierB_results/oasis_tierb_statistics.csv'; end
if nargin < 2 || isempty(outStem),  outStem = 'figs/table5_humanness_tierb';     end

%% ---------------------------------------------------------------- read
opts = detectImportOptions(csvPath);
opts.VariableNamingRule = 'preserve';
T = readtable(csvPath, opts);

req = {'structure','chain','arm','n_seeds','n_distinct','mean','median','sd', ...
       'delta_vs_ensemble','ci_vs_ensemble_lo','ci_vs_ensemble_hi', ...
       'delta_vs_baseline','ci_vs_baseline_lo','ci_vs_baseline_hi', ...
       'retention','retention_lo','retention_hi'};
missing = req(~ismember(req, T.Properties.VariableNames));
if ~isempty(missing)
    error('make_table5:missingColumns', 'CSV is missing: %s', strjoin(missing, ', '));
end

T.structure = string(T.structure);
T.chain     = string(T.chain);
T.arm       = string(T.arm);

%% ------------------------------------------------- order rows for print
% Structures in paper order; chains heavy -> light -> whole; arms in the
% order the paper discusses them. Any arm or chain not listed still prints,
% appended after the known ones, so an added arm is never silently dropped.
structOrder = ["9NH7","9NFU"];
chainOrder  = ["Heavy","Light","Whole"];
armOrder    = ["full_baseline","full_ensemble","anchor","h3prot"];

armLabel = containers.Map( ...
    {'full_baseline','full_ensemble','anchor','h3prot'}, ...
    {'ProteinMPNN (baseline)','Ensemble','Anchor (pos. 104)','H3-protected'});

ord = @(v, list) arrayfun(@(x) rankIn(x, list), v);
T.so = ord(T.structure, structOrder);
T.co = ord(T.chain,     chainOrder);
T.ao = ord(T.arm,       armOrder);
T = sortrows(T, {'so','co','ao'});

%% -------------------------------------------------------- format cells
nRow = height(T);
hdr = {'System','Chain','Arm','n','distinct','Mean','Median','SD', ...
       '\Deltavs ens. (95% CI)','\Deltavs base. (95% CI)','Retention (95% CI)'};
nCol = numel(hdr);

body   = cell(nRow, nCol);
groupT = false(nRow,1);   % true where a new system/chain block starts

for i = 1:nRow
    r = T(i,:);
    if i == 1 || r.structure ~= T.structure(i-1) || r.chain ~= T.chain(i-1)
        groupT(i)  = true;
        body{i,1}  = char(r.structure);
        body{i,2}  = char(r.chain);
    else
        body{i,1}  = '';
        body{i,2}  = '';
    end

    if isKey(armLabel, char(r.arm)), body{i,3} = armLabel(char(r.arm));
    else,                            body{i,3} = strrep(char(r.arm), '_', ' ');
    end

    body{i,4} = sprintf('%d', r.n_seeds);
    body{i,5} = sprintf('%d', r.n_distinct);
    body{i,6} = sprintf('%.4f', r.mean);
    body{i,7} = sprintf('%.4f', r.median);
    body{i,8} = sprintf('%.4f', r.sd);

    % The reference arm's difference against itself is exactly zero; print a
    % dash rather than 0.0000 (0.0000, 0.0000), which reads as a measurement.
    if abs(r.delta_vs_ensemble) < 1e-12 && abs(r.ci_vs_ensemble_lo) < 1e-12 ...
            && abs(r.ci_vs_ensemble_hi) < 1e-12
        body{i,9} = '--';
    else
        body{i,9} = sprintf('%+.4f (%+.4f, %+.4f)', ...
            r.delta_vs_ensemble, r.ci_vs_ensemble_lo, r.ci_vs_ensemble_hi);
    end

    body{i,10} = sprintf('%+.4f (%+.4f, %+.4f)', ...
        r.delta_vs_baseline, r.ci_vs_baseline_lo, r.ci_vs_baseline_hi);

    body{i,11} = sprintf('%.1f%% (%.1f, %.1f)', ...
        100*r.retention, 100*r.retention_lo, 100*r.retention_hi);
end

%% -------------------------------------------------------------- render
% Text is drawn into a plain axes rather than a uitable, so the PDF stays
% vector and the fonts survive the journal's PDF check.
fs      = 8.5;                 % body font size, points
fsHdr   = 8.5;
rowH    = 1;                   % row height in data units
padX    = 0.35;
align   = {'left','left','left','right','right','right','right','right','center','center','center'};
widths  = [0.55 0.50 1.55 0.30 0.48 0.55 0.58 0.52 1.85 1.85 1.55];  % relative
x0      = cumsum([0 widths]);
totalW  = x0(end);

nHdrRows = 1;
nAnnot   = 4;                              % caption + source + note lines
H = nRow + nHdrRows + nAnnot + 2;

fig = figure('Color','w','Units','inches', ...
             'Position',[1 1 11.0 0.26*H + 1.0], ...
             'PaperPositionMode','auto');
ax = axes(fig,'Position',[0.02 0.02 0.96 0.96]); %#ok<LAXES>
hold(ax,'on'); axis(ax,'off');
set(ax,'XLim',[0 totalW],'YLim',[0 H],'YDir','reverse');

y = 0.8;

% Title
text(ax, 0, y, 'TABLE V — Humanness, Tier B arms, by chain', ...
    'FontSize', fs+2.5, 'FontWeight','bold', ...
    'VerticalAlignment','bottom','Interpreter','none');
y = y + 1.1;

% Top rule
line(ax, [0 totalW], [y y], 'Color','k','LineWidth',1.1);
y = y + 0.25;

% Header row
for c = 1:nCol
    [xc, ha] = cellAnchor(x0, widths, padX, c, align{c});
    text(ax, xc, y+rowH/2, hdr{c}, 'FontSize', fsHdr, 'FontWeight','bold', ...
        'HorizontalAlignment', ha, 'VerticalAlignment','middle', ...
        'Interpreter','tex');
end
y = y + rowH;

% Mid rule
line(ax, [0 totalW], [y y], 'Color','k','LineWidth',0.7);

% Body
for i = 1:nRow
    if groupT(i) && i > 1
        line(ax, [0 totalW], [y y], 'Color',[0.75 0.75 0.75],'LineWidth',0.4);
    end
    for c = 1:nCol
        if isempty(body{i,c}), continue; end
        [xc, ha] = cellAnchor(x0, widths, padX, c, align{c});
        bold = 'normal';
        if c <= 2, bold = 'bold'; end
        text(ax, xc, y+rowH/2, body{i,c}, 'FontSize', fs, 'FontWeight', bold, ...
            'HorizontalAlignment', ha, 'VerticalAlignment','middle', ...
            'Interpreter','none');
    end
    y = y + rowH;
end

% Bottom rule
line(ax, [0 totalW], [y y], 'Color','k','LineWidth',1.1);
y = y + 0.9;

% Caption / source / note
cap = { ...
 'Rows: arm x chain. OASis Heavy Identity per design, scored in BioPhi against its nine-mer database', ...
 'built from the Observed Antibody Space; Kabat scheme, relaxed threshold 10%. Differences are arm minus', ...
 'comparator; intervals are cluster bootstraps over distinct sequences, 10,000 resamples at a fixed seed.', ...
 'For 9NFU, heavy, light and whole-antibody are reported separately and never pooled: the light chain retains', ...
 '100.2% of the gain and the heavy chain 58.0%, because the constraint touches only CDR-H3, a heavy-chain loop.'};
for k = 1:numel(cap)
    text(ax, 0, y, cap{k}, 'FontSize', fs-1.3, 'Color',[0.25 0.25 0.25], ...
        'VerticalAlignment','top','Interpreter','none');
    y = y + 0.62;
end

% Keep the axes tall enough for whatever the caption needed
set(ax,'YLim',[0 max(H, y+0.4)]);

%% --------------------------------------------------------------- export
try
    exportgraphics(fig, [outStem '.pdf'], 'ContentType','vector');
    exportgraphics(fig, [outStem '.png'], 'Resolution', 300);
catch   % older MATLAB without exportgraphics
    print(fig, [outStem '.pdf'], '-dpdf', '-painters');
    print(fig, [outStem '.png'], '-dpng', '-r300');
end

write_latex(T, armLabel, [outStem '.tex']);

fprintf('Wrote %s.pdf, %s.png and %s.tex (%d rows).\n', ...
        outStem, outStem, outStem, nRow);
end

% ===================================================================== %
function k = rankIn(x, list)
idx = find(list == x, 1);
if isempty(idx), k = numel(list) + 1; else, k = idx; end
end

% --------------------------------------------------------------------- %
function [xc, ha] = cellAnchor(x0, widths, padX, c, align)
switch align
    case 'left',   xc = x0(c) + padX*0.4;                 ha = 'left';
    case 'right',  xc = x0(c) + widths(c) - padX*0.4;     ha = 'right';
    otherwise,     xc = x0(c) + widths(c)/2;              ha = 'center';
end
end

% --------------------------------------------------------------------- %
function write_latex(T, armLabel, fname)
% IEEEtran + booktabs version of the same table, same numbers.
fid = fopen(fname, 'w');
c = onCleanup(@() fclose(fid));

fprintf(fid, '%% TABLE V - generated by make_table5.m from oasis_tierb_statistics.csv\n');
fprintf(fid, '\\begin{table*}[t]\n\\centering\n');
fprintf(fid, '\\caption{Humanness, Tier B arms, by chain. OASis Heavy Identity per design.\n');
fprintf(fid, 'Differences are arm minus comparator; intervals are cluster bootstraps over distinct\n');
fprintf(fid, 'sequences, 10,000 resamples at a fixed seed. For 9NFU heavy, light and whole-antibody\n');
fprintf(fid, 'are reported separately and never pooled.}\n');
fprintf(fid, '\\label{tab:tierb_humanness}\n');
fprintf(fid, '\\begin{tabular}{llrrrrrccc}\n\\toprule\n');
fprintf(fid, 'System & Chain & Arm & $n$ & dist. & Mean & Median & SD & ');
fprintf(fid, '$\\Delta$ vs ens. (95\\%% CI) & $\\Delta$ vs base. (95\\%% CI) & Retention (95\\%% CI) \\\\\n');
fprintf(fid, '\\midrule\n');

for i = 1:height(T)
    r = T(i,:);
    if i == 1 || r.structure ~= T.structure(i-1) || r.chain ~= T.chain(i-1)
        if i > 1, fprintf(fid, '\\addlinespace\n'); end
        s = char(r.structure); ch = char(r.chain);
    else
        s = ''; ch = '';
    end
    if isKey(armLabel, char(r.arm)), a = armLabel(char(r.arm));
    else,                            a = strrep(char(r.arm), '_', '\_');
    end

    if abs(r.delta_vs_ensemble) < 1e-12 && abs(r.ci_vs_ensemble_lo) < 1e-12
        dEns = '--';
    else
        dEns = sprintf('$%+.4f$ ($%+.4f$, $%+.4f$)', ...
            r.delta_vs_ensemble, r.ci_vs_ensemble_lo, r.ci_vs_ensemble_hi);
    end

    fprintf(fid, '%s & %s & %s & %d & %d & %.4f & %.4f & %.4f & %s & $%+.4f$ ($%+.4f$, $%+.4f$) & %.1f\\%% (%.1f, %.1f) \\\\\n', ...
        s, ch, a, r.n_seeds, r.n_distinct, r.mean, r.median, r.sd, dEns, ...
        r.delta_vs_baseline, r.ci_vs_baseline_lo, r.ci_vs_baseline_hi, ...
        100*r.retention, 100*r.retention_lo, 100*r.retention_hi);
end

fprintf(fid, '\\bottomrule\n\\end{tabular}\n\\end{table*}\n');
end