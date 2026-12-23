function make_table4()
% MAKE_TABLE4  Build TABLE IV -- Tier B paired contrasts.
%
% Reads diag_cluster_bootstrap.csv and renders the table as a figure
% (PDF + PNG) and as a LaTeX table* block. Nothing is recomputed:
% mean_delta_pp, cluster_boot_lo, cluster_boot_hi and cluster_boot_verdict
% are transcribed as they appear in the file.
%
% Rows: the five Tier B contrasts for 9NH7 and the two for 9NFU.
% The two `others` rows are Tier A (loop-group ablation) and are excluded
% from the body; `others` on 9NH7 supplies the seed-level footnote.
%
% Tested on MATLAB R2021b+. No toolboxes required.

% ------------------------------------------------------------------ CONFIG
CSV_IN    = '../contact_analysis/contact_analysis_ablation/diag_cluster_bootstrap.csv';
OUT_PDF   = 'figs/table4_tierb_paired_contrasts.pdf';
OUT_PNG   = 'figs/table4_tierb_paired_contrasts.png';
OUT_TEX   = 'figs/table4_tierb_paired_contrasts.tex';

% Row order in the printed table (contrast, structure).
ROW_ORDER = { ...
    '9NH7', 'h3prot_vs_baseline'   ; ...
    '9NH7', 'h3prot_vs_ensemble'   ; ...
    '9NH7', 'anchor_vs_baseline'   ; ...
    '9NH7', 'anchor_vs_ensemble'   ; ...
    '9NH7', 'anchor_vs_h3prot'     ; ...
    '9NFU', 'h3prot_vs_baseline'   ; ...
    '9NFU', 'h3prot_vs_ensemble'   };

FOOTNOTE_ROW = {'9NH7', 'others'};   % seed-vs-cluster verdict change

% Human-readable contrast labels.
LBL = containers.Map( ...
    {'h3prot_vs_baseline','h3prot_vs_ensemble','anchor_vs_baseline', ...
     'anchor_vs_ensemble','anchor_vs_h3prot','others'}, ...
    {'h3prot vs. baseline','h3prot vs. ensemble','anchor vs. baseline', ...
     'anchor vs. ensemble','anchor vs. h3prot','others vs. all-CDR'});

% Verdict wording is derived from the interval, not mapped from the code --
% see verdictLabel() below. NONINFERIOR prints as "equivalent" only when both
% bounds lie inside the margin.

% ------------------------------------------------------------------- READ
assert(isfile(CSV_IN), 'Input not found: %s', CSV_IN);
T = readtable(CSV_IN, 'TextType','char');

req = {'condition','structure','n_seed_pairs','n_distinct_ensemble', ...
       'mean_delta_pp','seed_boot_lo','seed_boot_hi','seed_boot_verdict', ...
       'cluster_boot_lo','cluster_boot_hi','cluster_boot_verdict', ...
       'verdict_changes','margin_pp','n_boot','seed'};
missing = setdiff(req, T.Properties.VariableNames);
assert(isempty(missing), 'Missing column(s): %s', strjoin(missing, ', '));

% ------------------------------------------------------- SANITY CHECKS
margins = unique(T.margin_pp);
assert(numel(margins) == 1, 'Margin is not constant across rows.');
margin = margins;
nboots = unique(T.n_boot);  assert(numel(nboots) == 1, 'n_boot varies.');
seeds  = unique(T.seed);    assert(numel(seeds)  == 1, 'seed varies.');

% The interval must bracket the point estimate, and the verdict must follow
% from the interval and the margin. Both are checks on the file, not a
% recomputation of the statistic.
for i = 1:height(T)
    lo = T.cluster_boot_lo(i); hi = T.cluster_boot_hi(i);
    pt = T.mean_delta_pp(i);
    if pt < lo - 1e-9 || pt > hi + 1e-9
        warning('Row %d (%s/%s): mean %.4f outside CI [%.4f, %.4f].', ...
            i, T.structure{i}, T.condition{i}, pt, lo, hi);
    end
    if      lo >  margin, want = 'SUPERIOR';
    elseif  hi < -margin, want = 'INFERIOR';
    elseif  lo >= -margin && hi <= margin, want = 'NONINFERIOR';
    else,   want = 'INDETERMINATE';
    end
    if ~strcmp(want, T.cluster_boot_verdict{i})
        warning('Row %d (%s/%s): verdict %s, interval implies %s.', ...
            i, T.structure{i}, T.condition{i}, T.cluster_boot_verdict{i}, want);
    end
end

% ------------------------------------------------------------ ASSEMBLE
nR = size(ROW_ORDER, 1);
body = cell(nR, 6);
for i = 1:nR
    r = findRow(T, ROW_ORDER{i,1}, ROW_ORDER{i,2});
    body(i,:) = { ...
        LBL(ROW_ORDER{i,2}), ...
        sprintf('%d',      T.n_seed_pairs(r)), ...
        sprintf('%d',      T.n_distinct_ensemble(r)), ...
        sprintf('%+.2f',   T.mean_delta_pp(r)), ...
        sprintf('%+.2f to %+.2f', T.cluster_boot_lo(r), T.cluster_boot_hi(r)), ...
        verdictLabel(T.cluster_boot_verdict{r}, ...
                     T.cluster_boot_lo(r), T.cluster_boot_hi(r), margin) };
end
grpStart = [1, find(~strcmp(ROW_ORDER(2:end,1), ROW_ORDER(1:end-1,1)))' + 1];
grpName  = ROW_ORDER(grpStart, 1);

hdr = {'Contrast','n seed pairs','Distinct seqs (test arm)', ...
       sprintf('Mean paired diff. (pp)'), ...
       'Cluster-bootstrap 95%% CI', ...
       sprintf('Verdict (\\Delta = %.1f pp)', margin)};

% Footnote: the seed-level interval for `others` on 9NH7.
fr = findRow(T, FOOTNOTE_ROW{1}, FOOTNOTE_ROW{2});
footTxt = sprintf([ ...
    'Footnote. On 9NH7 the loop-group contrast (%s) is the one case where ', ...
    'respecting the repetition changes the verdict: resampling seeds gives ', ...
    '%+.2f pp (%+.2f to %+.2f, %s), whereas resampling the %d distinct ', ...
    'sequences gives %+.2f to %+.2f (%s).'], ...
    LBL(T.condition{fr}), T.mean_delta_pp(fr), T.seed_boot_lo(fr), ...
    T.seed_boot_hi(fr), verdictLabel(T.seed_boot_verdict{fr}, ...
        T.seed_boot_lo(fr), T.seed_boot_hi(fr), margin), ...
    T.n_distinct_ensemble(fr), T.cluster_boot_lo(fr), ...
    T.cluster_boot_hi(fr), verdictLabel(T.cluster_boot_verdict{fr}, ...
        T.cluster_boot_lo(fr), T.cluster_boot_hi(fr), margin));

capTxt = sprintf([ ...
    'TABLE IV. Tier B paired contrasts. Differences are the first-named ', ...
    'arm minus the second, in percentage points of antigen-contact ', ...
    'preservation at 3 A; this is not the ensemble-minus-baseline ', ...
    'convention used elsewhere in this work. The estimator is the mean ', ...
    'paired difference and not the Hodges-Lehmann shift, because ', ...
    'per-design rates are multiples of 1/14 and the Hodges-Lehmann ', ...
    'interval quantises to the width of the margin itself. Intervals are ', ...
    'cluster bootstraps over distinct sequences, %s resamples at seed %d; ', ...
    'the distinct-sequence count given is that of the test arm. A verdict ', ...
    'is recorded only where the interval falls wholly on one side of the ', ...
    'margin. 9NFU carries two contrasts rather than five because it has ', ...
    'no anchor arm: the hallmark-face anchor is specific to the VHH, and ', ...
    'with no position to protect that arm would be identical to the ', ...
    'unrestricted ensemble.'], addComma(nboots), seeds);

% ------------------------------------------------------------- RENDER
colW  = [0.215 0.100 0.160 0.150 0.205 0.170];   % fractions of table width
colX  = [0, cumsum(colW(1:end-1))];
align = {'left','center','center','center','center','left'};

rowH   = 0.040;  nLines = nR + numel(grpName) + 2;
figH   = 2.1 + nLines*0.30;
f = figure('Units','inches','Position',[1 1 9.0 figH], 'Color','w', ...
           'PaperUnits','inches','PaperSize',[9.0 figH], ...
           'PaperPosition',[0 0 9.0 figH]);
ax = axes('Parent',f,'Position',[0.04 0.02 0.92 0.96]); axis(ax,[0 1 0 1]);
axis(ax,'off'); hold(ax,'on');

FS = 9.5; FN = 'Helvetica';
y = 0.955;

% Caption above the rules, wrapped.
y = putWrapped(ax, capTxt, 0, y, 1, FS-1.0, FN, 'normal', 118);
y = y - 0.020;

line(ax,[0 1],[y y],'Color','k','LineWidth',1.1); y = y - 0.012;

% Header
for c = 1:6
    putCell(ax, hdr{c}, colX(c), colW(c), y, align{c}, FS, FN, 'bold');
end
y = y - rowH; line(ax,[0 1],[y y],'Color','k','LineWidth',0.6);

% Body, grouped by structure
g = 0;
for i = 1:nR
    if any(i == grpStart)
        g = g + 1; y = y - 0.030;
        text(ax, 0, y, grpName{g}, 'FontName',FN,'FontSize',FS, ...
             'FontWeight','bold','FontAngle','italic', ...
             'HorizontalAlignment','left','VerticalAlignment','middle');
        y = y - rowH;
    end
    for c = 1:6
        xoff = colX(c) + 0.018*(c == 1);   % indent the contrast column
        w    = colW(c) - 0.018*(c == 1);
        putCell(ax, body{i,c}, xoff, w, y, align{c}, FS, FN, 'normal');
    end
    y = y - rowH;
end

y = y + rowH - 0.012;
line(ax,[0 1],[y y],'Color','k','LineWidth',1.1); y = y - 0.030;
putWrapped(ax, footTxt, 0, y, 1, FS-1.0, FN, 'normal', 118);

% -------------------------------------------------------------- EXPORT
try
    exportgraphics(f, OUT_PDF, 'ContentType','vector');
    exportgraphics(f, OUT_PNG, 'Resolution',300);
catch
    print(f, OUT_PDF, '-dpdf', '-painters');
    print(f, OUT_PNG, '-dpng', '-r300');
end

writeLatex(OUT_TEX, hdr, body, ROW_ORDER, grpStart, grpName, capTxt, footTxt);

fprintf('Wrote %s, %s and %s (%d body rows).\n', OUT_PDF, OUT_PNG, OUT_TEX, nR);
end

% ===================================================================== util
function r = findRow(T, structure, condition)
idx = find(strcmp(T.structure, structure) & strcmp(T.condition, condition));
assert(numel(idx) == 1, 'Expected one row for %s/%s, found %d.', ...
       structure, condition, numel(idx));
r = idx;
end

function putCell(ax, s, x, w, y, al, fs, fn, fw)
switch al
    case 'left',   xx = x;         ha = 'left';
    case 'center', xx = x + w/2;   ha = 'center';
    case 'right',  xx = x + w;     ha = 'right';
end
text(ax, xx, y, s, 'FontName',fn, 'FontSize',fs, 'FontWeight',fw, ...
     'HorizontalAlignment',ha, 'VerticalAlignment','middle', ...
     'Interpreter','tex');
end

function y = putWrapped(ax, s, x, y, ~, fs, fn, fw, nchars)
lines = wrapText(s, nchars);
for k = 1:numel(lines)
    text(ax, x, y, lines{k}, 'FontName',fn,'FontSize',fs,'FontWeight',fw, ...
         'HorizontalAlignment','left','VerticalAlignment','middle', ...
         'Interpreter','none');
    y = y - 0.028;
end
end

function lines = wrapText(s, n)
words = strsplit(strtrim(s)); lines = {}; cur = '';
for i = 1:numel(words)
    if isempty(cur), trial = words{i}; else, trial = [cur ' ' words{i}]; end
    if numel(trial) > n && ~isempty(cur)
        lines{end+1} = cur; %#ok<AGROW>
        cur = words{i};
    else
        cur = trial;
    end
end
if ~isempty(cur), lines{end+1} = cur; end
end

function s = addComma(v)
s = sprintf('%d', v);
for k = numel(s)-3 : -3 : 1
    s = [s(1:k) ',' s(k+1:end)];
end
end

function writeLatex(fn, hdr, body, rowOrder, grpStart, grpName, cap, foot)
fid = fopen(fn, 'w');  assert(fid > 0, 'Cannot write %s', fn);
cap  = strrep(cap,  '%%', '\%');
hdr6 = strrep(hdr{6}, '\\Delta', '$\Delta$');
hdr5 = strrep(hdr{5}, '%%', '\%');
fprintf(fid, '%% Generated by make_table4.m -- do not edit by hand.\n');
fprintf(fid, '%% Single-column table. If IEEE sets it cramped, change table ->\n');
fprintf(fid, '%% table* and tabular -> tabular* to span both columns.\n');
fprintf(fid, '\\begin{table}[t]\n\\centering\n\\caption{%s}\n', cap);
fprintf(fid, '\\label{tab:tierb_contrasts}\n');
fprintf(fid, '\\begin{tabular}{lccrcl}\n\\hline\n');
fprintf(fid, '%s & %s & %s & %s & %s & %s \\\\\n\\hline\n', ...
        hdr{1}, hdr{2}, hdr{3}, hdr{4}, hdr5, hdr6);
g = 0;
for i = 1:size(body,1)
    if any(i == grpStart)
        g = g + 1;
        fprintf(fid, '\\multicolumn{6}{l}{\\textit{%s}} \\\\\n', grpName{g});
    end
    fprintf(fid, '\\quad %s & %s & %s & %s & %s & %s \\\\\n', body{i,:});
end
fprintf(fid, '\\hline\n\\end{tabular}\n');
fprintf(fid, '\\\\[2pt]\n\\footnotesize{%s}\n', foot);
fprintf(fid, '\\end{table}\n');
fclose(fid);
end

function s = verdictLabel(code, lo, hi, margin)
% Wording follows the interval, not the code. "Noninferior" needs only the
% unfavourable bound inside the margin; "equivalent" needs both. Mapping
% NONINFERIOR straight to "equivalent" would overclaim if the table were
% regenerated and a row came back with its favourable bound past the margin.
switch code
    case 'SUPERIOR',      s = 'superior';
    case 'INFERIOR',      s = 'inferior';
    case 'INDETERMINATE', s = 'indeterminate';
    case 'NONINFERIOR'
        if lo >= -margin && hi <= margin
            s = 'equivalent';
        else
            s = 'noninferior';
        end
    otherwise
        error('Unrecognised verdict code: %s', code);
end
end