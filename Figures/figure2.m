%% FIGURE 2 - CDR-H3 rmsd_fw bimodality on 9NH7, coloured by residue at position 104
%
% Needs:
%   1. h3_rigid_body.csv                 (rmsd_fw per design, both arms)
%   2. 9NH7 ensemble CDR design FASTA    (100 sequences, seeds 0-99)
%   3. 9NH7 baseline CDR design FASTA    (100 sequences, for the sanity check)
%
% Position 104 is a PDB residue number; the offset on 9NH7 is -2, so
% 104 -> zero-based character index 102 -> MATLAB index 103.
%
% Set the three paths below and run.

clear; clc; close all;

CSV_PATH      = '../vhh_support_analysis/output/h3_rigid_body.csv';
FASTA_ENS     = '../ensemble_sequences/ensemble_sequences_final_filled/9NH7.fa';
FASTA_BASE    = '../baseline_sequences/baseline_sequences_final_filled/9NH7_EBH.fa'; 
  

STRUCT        = '9NH7';
POS104_IDX    = 103;      % MATLAB 1-based index for PDB position 104
DEPOSITED_RES = 'L';      % expected residue at that index in the deposited sequence
BIN_W         = 0.25;     % histogram bin width, Angstrom
X_MAX         = 8;
CUT           = 3.5;      % descriptive split, read from the observed gap
SMALL_SET     = 'GSA';
LARGE_SET     = 'IL';

%% ---------------------------------------------------------------- load CSV
T = readtable(CSV_PATH);
T.structure = string(T.structure);
T.arm       = string(T.arm);

ens  = T(T.structure == STRUCT & T.arm == "ensemble",  :);
base = T(T.structure == STRUCT & T.arm == "baseline", :);

ens  = sortrows(ens,  'design');
base = sortrows(base, 'design');

fprintf('CSV: %d ensemble designs, %d baseline designs for %s\n', ...
        height(ens), height(base), STRUCT);

%% --------------------------------------------------------------- read FASTA
[ensHdr, ensSeq] = readFasta(FASTA_ENS);
fprintf('FASTA: %d ensemble sequences\n', numel(ensSeq));

ensRes = repmat(' ', numel(ensSeq), 1);
for i = 1:numel(ensSeq)
    s = ensSeq{i};
    if numel(s) < POS104_IDX
        error('Sequence %d is only %d residues; cannot read index %d.', ...
              i, numel(s), POS104_IDX);
    end
    ensRes(i) = upper(s(POS104_IDX));
end

%% ------------------------------------------------------------ sanity checks
fprintf('\n--- sanity checks ---\n');
fprintf('Residues seen at position 104 in the ensemble arm:\n');
u = unique(ensRes);
for k = 1:numel(u)
    fprintf('   %s : %3d designs\n', u(k), sum(ensRes == u(k)));
end

baseRes = [];
if ~isempty(FASTA_BASE)
    [~, baseSeq] = readFasta(FASTA_BASE);
    baseRes = repmat(' ', numel(baseSeq), 1);
    for i = 1:numel(baseSeq)
        baseRes(i) = upper(baseSeq{i}(POS104_IDX));
    end
    nI = sum(baseRes == 'I');
    fprintf('Baseline arm at position 104: %d/%d isoleucine', nI, numel(baseRes));
    if nI == numel(baseRes)
        fprintf('   [OK]\n');
    else
        fprintf('   [WARNING - expected all I; check the offset]\n');
        ub = unique(baseRes);
        for k = 1:numel(ub)
            fprintf('      %s : %d\n', ub(k), sum(baseRes == ub(k)));
        end
    end
end

if ~isempty(baseRes) && ~any(ensRes == DEPOSITED_RES) && ~any(baseRes == DEPOSITED_RES)
    warning(['Neither arm writes %s at index %d. The deposited residue is %s, ' ...
             'so the -2 offset may not hold for these FASTA records.'], ...
             DEPOSITED_RES, POS104_IDX, DEPOSITED_RES);
end

%% ------------------------------------------------- join FASTA to CSV designs
seedFromHdr = nan(numel(ensHdr), 1);
for i = 1:numel(ensHdr)
    tok = regexp(ensHdr{i}, '(?:seed|_s|design)[_=]?(\d+)\s*$', 'tokens', 'once');
    if isempty(tok)
        tok = regexp(ensHdr{i}, '(\d+)\s*$', 'tokens', 'once');
    end
    if ~isempty(tok), seedFromHdr(i) = str2double(tok{1}); end
end

if all(~isnan(seedFromHdr)) && numel(unique(seedFromHdr)) == numel(seedFromHdr)
    fprintf('Join: matching FASTA headers to the CSV design column by seed.\n');
    [tf, loc] = ismember(ens.design, seedFromHdr);
    if ~all(tf)
        error('%d CSV designs have no matching FASTA record.', sum(~tf));
    end
    resByDesign = ensRes(loc);
else
    fprintf(['Join: no usable seed in the FASTA headers; using record order ' ...
             '(record k -> design k-1).\n']);
    if numel(ensSeq) ~= height(ens)
        error('Record order join needs equal counts: %d FASTA vs %d CSV rows.', ...
              numel(ensSeq), height(ens));
    end
    resByDesign = ensRes(ens.design + 1);
end

%% ------------------------------------------------------------ classify + bin
isSmall = ismember(resByDesign, SMALL_SET(:));
isLarge = ismember(resByDesign, LARGE_SET(:));
isOther = ~(isSmall | isLarge);

fprintf('\nResidue classes at position 104 (ensemble arm):\n');
fprintf('   small (%s): %d\n', SMALL_SET, sum(isSmall));
fprintf('   large (%s): %d\n', LARGE_SET, sum(isLarge));
if any(isOther)
    fprintf('   other      : %d  (%s)\n', sum(isOther), ...
            strjoin(cellstr(unique(resByDesign(isOther))), ','));
end

rmsdEns  = ens.rmsd_fw;
rmsdBase = base.rmsd_fw;

hold_ = rmsdEns <  CUT;
swing = rmsdEns >= CUT;
nAgree = sum(hold_ & isLarge) + sum(swing & isSmall);
fprintf('\nBimodality (cut at %.2f A, descriptive):\n', CUT);
fprintf('   hold  (<%.2f A): %3d designs, median %.3f A, %d large / %d small\n', ...
        CUT, sum(hold_), median(rmsdEns(hold_)),  sum(hold_ & isLarge), sum(hold_ & isSmall));
fprintf('   swing (>=%.2f A): %3d designs, median %.3f A, %d small / %d large\n', ...
        CUT, sum(swing), median(rmsdEns(swing)), sum(swing & isSmall), sum(swing & isLarge));
fprintf('   residue at 104 classifies %d of %d designs\n', nAgree, numel(rmsdEns));
fprintf('   baseline: median %.3f A, 5th-95th pct %.2f-%.2f A\n', ...
        median(rmsdBase), prctile(rmsdBase, 5), prctile(rmsdBase, 95));

edges   = 0:BIN_W:X_MAX;
ctrs    = edges(1:end-1) + BIN_W/2;
cLarge  = histcounts(rmsdEns(isLarge), edges);
cSmall  = histcounts(rmsdEns(isSmall), edges);
cOther  = histcounts(rmsdEns(isOther), edges);
cBase   = histcounts(rmsdBase,         edges);

ensMax  = max(sum([cLarge; cSmall; cOther], 1));
baseMax = max(cBase);

%% ------------------------------------------------------------------- figure
colLarge = [0.18 0.16 0.43];   % large residue (I, L) - loop held
colSmall = [0.25 0.65 0.63];   % small residue (G, S, A) - loop swings
colOther = [0.51 0.75 0.73];
colBase  = [1.00 0 0];
colText  = [0.69 0.66 0.77];

fig = figure('Color', 'w', 'Units', 'centimeters', ...
             'Position', [2 2 19 9.5], 'InvertHardcopy', 'off');

% force a light theme on R2025a+ where new figures inherit the dark desktop
try, theme(fig, 'light'); catch, end                                   %#ok<CTCH>
try, set(fig, 'ToolBar', 'none', 'MenuBar', 'none'); catch, end        %#ok<CTCH>

ax = axes(fig); hold(ax, 'on'); box(ax, 'off');
set(ax, 'Color', 'w');

headroom = 1.30;                       % same factor on both axes
rugFrac  = 0.040;                      % rug depth as a fraction of panel height
rugL     = rugFrac * ensMax  * headroom;
rugR     = rugFrac * baseMax * headroom;

% ---- right axis first: baseline outline, on its own count scale
yyaxis(ax, 'right');
sx = reshape([edges(1:end-1); edges(2:end)], 1, []);
sy = reshape([cBase; cBase], 1, []);
hBase = plot(ax, [edges(1) sx edges(end)], [0 sy 0], '-', ...
             'Color', colBase, 'LineWidth', 1.0, 'Marker', 'none');
ylim(ax, [-rugR baseMax * headroom]);
ylabel(ax, 'Baseline designs');

% ---- left axis: stacked ensemble histogram
yyaxis(ax, 'left');
hb = bar(ax, ctrs, [cLarge(:) cSmall(:) cOther(:)], 1.0, 'stacked', ...
         'EdgeColor', 'none');
hb(1).FaceColor = colLarge;
hb(2).FaceColor = colSmall;
hb(3).FaceColor = colOther;
ylim(ax, [-rugL ensMax * headroom]);
ylabel(ax, 'Ensemble designs');

% baseline rug, drawn on the left axis below zero
plot(ax, [rmsdBase rmsdBase]', ...
     [zeros(size(rmsdBase)) -rugL*ones(size(rmsdBase))]', ...
     '-', 'Color', [colBase 0.40], 'LineWidth', 0.6, 'Marker', 'none');

% descriptive split, label placed left of the line to clear the legend
plot(ax, [CUT CUT], [-rugL ensMax * headroom], '--', ...
     'Color', [0.30 0.30 0.30], 'LineWidth', 1.1, 'Marker', 'none');
AA = char(197);   % Angstrom sign
text(ax, CUT - 0.15, ensMax * headroom * 0.97, ...
     sprintf(['%.1f ' AA '\nread from the observed gap\n(descriptive, not prespecified)'], CUT), ...
     'FontSize', 7.5, 'HorizontalAlignment', 'right', ...
     'VerticalAlignment', 'top', 'Color', [0.30 0.30 0.30], 'Interpreter', 'none');

xlim(ax, [0 X_MAX]);
xlabel(ax, ['CDR-H3 RMSD to deposited coordinates, framework fit (' AA ')'], ...
       'Interpreter', 'none');

title(ax, '9NH7 CDR-H3 displacement by residue class at position 104', ...
      'FontWeight', 'normal', 'FontSize', 10, 'Color', colText);
try
    subtitle(ax, sprintf(['Two modes split at %.1f ' AA '; the residue at 104 ' ...
                          'classifies %d of %d designs'], CUT, nAgree, numel(rmsdEns)), ...
             'FontSize', 8.5, 'Color', [0.35 0.35 0.35], 'Interpreter', 'none');
catch                                                                   %#ok<CTCH>
end

% ---- legend
lgHandles = [hb(1) hb(2)];
lgEntries = {sprintf('Ensemble, large at 104 (I, L), n = %d', sum(isLarge)), ...
             sprintf('Ensemble, small at 104 (G, S, A), n = %d', sum(isSmall))};
if any(isOther)
    lgHandles(end+1) = hb(3);
    lgEntries{end+1} = sprintf('Ensemble, other, n = %d', sum(isOther));
end
lgHandles(end+1) = hBase;
lgEntries{end+1} = sprintf('ProteinMPNN baseline, n = %d (outline, right axis; rug below)', ...
                           numel(rmsdBase));
lg = legend(ax, lgHandles, lgEntries, 'Box', 'off', 'FontSize', 8, ...
            'Location', 'northeast');
try, lg.ItemTokenSize = [14 8]; catch, end                              %#ok<CTCH>

% ---- explicit light styling, so this holds on older releases too
set(ax, 'FontSize', 9, 'TickDir', 'out', 'Layer', 'top', ...
        'XTick', 0:1:X_MAX, 'XColor', colText, 'Color', 'w');
ax.YAxis(1).Color = colText;
ax.YAxis(2).Color = colBase;
set(lg, 'TextColor', colText);

%% ------------------------------------------------------------------ export
exportgraphics(fig, 'fig2_bimodality_pos104.pdf', ...
               'ContentType', 'vector', 'BackgroundColor', 'white');
exportgraphics(fig, 'fig2_bimodality_pos104.png', ...
               'Resolution', 600, 'BackgroundColor', 'white');
fprintf('\nWrote fig2_bimodality_pos104.pdf and .png\n');

%% ------------------------------------------------------------------ helper
function [headers, seqs] = readFasta(path)
    fid = fopen(path, 'r');
    if fid < 0, error('Cannot open FASTA: %s', path); end
    headers = {}; seqs = {}; cur = '';
    while true
        ln = fgetl(fid);
        if ~ischar(ln), break; end
        ln = strtrim(ln);
        if isempty(ln), continue; end
        if ln(1) == '>'
            if ~isempty(headers), seqs{end+1} = cur; end %#ok<AGROW>
            headers{end+1} = ln(2:end); %#ok<AGROW>
            cur = '';
        else
            cur = [cur ln]; %#ok<AGROW>
        end
    end
    if ~isempty(headers), seqs{end+1} = cur; end
    fclose(fid);
    headers = headers(:); seqs = seqs(:);
end