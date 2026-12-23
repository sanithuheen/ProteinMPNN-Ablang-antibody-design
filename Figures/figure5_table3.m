function make_tierb_table(dataDir, outDir, tableLabel)
% MAKE_TIERB_TABLE  Build Table III (the Tier B arms) from the analysis CSVs.
%
%   make_tierb_table                        % CSVs in the current folder
%   make_tierb_table('data','figs')         % read ./data, write ./figs
%
% Third argument renames the outputs; the spec assigns Table III, so leave it.
%
% Expects (hash-prefixed copies are matched automatically):
%   contact_summary.csv                  (contact_analysis_ablation/)
%   diag_by_loop.csv
%   oasis_tierb_statistics.csv
%   esmfold_ablation_dedup_manifest.csv
%
% Writes two tables:
%   <tableLabel>.{csv,tex,png}       main text; every column is cited in
%                                    Section IV-F
%   <tableLabel>_supp.{csv,tex,png}  supplement; adds 2 A preservation,
%                                    identity conservation and the bootstrap
%                                    intervals on retention
%
% Column provenance, fixed deliberately and not switchable:
%   Pres. 3 A / 2 A / ident. cons., all 14 contacts -> contact_summary.csv
%       The quantities Section IV-F's verdicts are computed on.
%   Pres. 3 A, CDR-H3                              -> diag_by_loop.csv (H3)
%       The per-loop dose-response the figure shows.
%   Mean Ca displacement, CDR-H3                   -> diag_by_loop.csv (H3)
%       Displacement is defined per loop, so there is no all-14 form.

if nargin < 1 || isempty(dataDir),    dataDir = pwd;         end
if nargin < 2 || isempty(outDir),     outDir  = dataDir;     end
if nargin < 3 || isempty(tableLabel), tableLabel = 'table3'; end
if ~exist(outDir,'dir'), mkdir(outDir); end

%% ---- load -------------------------------------------------------------
csum = readtable(findfile(dataDir,'contact_analysis\contact_analysis_ablation\contact_summary.csv'), 'TextType','string');
loop = readtable(findfile(dataDir,'contact_analysis\contact_analysis_ablation\diag_by_loop.csv'),    'TextType','string');
oas  = readtable(findfile(dataDir,'Ablation_results\Oasis_TierB_results\oasis_tierb_statistics.csv'), 'TextType','string');
man  = readtable(findfile(dataDir,'esmfold_results\esmfold_ablation_dedup_manifest.csv'), ...
                 'TextType','string');

%% ---- CDR-H3 length and prior coverage, read from the Tier B headers ----
% run_TierB.py writes "n_designed=" and "n_prior_suppressed=" into every
% FASTA header, and the dedup manifest carries those headers verbatim on
% every row. The H3-protected arm suppresses the prior at exactly the CDR-H3
% positions, so its n_prior_suppressed IS the loop length: read it directly,
% with no reference to the abl_others arms.
[h3len, suppressed, usesPrior] = tierb_prior_coverage(man);

%% ---- row plan ---------------------------------------------------------
arms = { ...
 '9NH7','tierb_full_baseline','prior off (baseline)',          'none';
 '9NH7','tierb_full_ensemble','prior on, all CDRs (ensemble)', 'full_ensemble';
 '9NH7','tierb_anchor',       'prior off at position 104',     'anchor';
 '9NH7','tierb_h3prot',       'prior off across CDR-H3',       'h3prot';
 '9NFU','tierb_full_baseline','prior off (baseline)',          'none';
 '9NFU','tierb_full_ensemble','prior on, all CDRs (ensemble)', 'full_ensemble';
 '9NFU','tierb_h3prot',       'prior off across CDR-H3',       'h3prot'};

n = size(arms,1);
Structure = strings(n,1); Arm = strings(n,1);
PriorH3   = strings(n,1); PriorOther = strings(n,1);
P3all = nan(n,1); P2all = nan(n,1); IdAll = nan(n,1);
P3h3  = nan(n,1); DispH3 = nan(n,1); OASis = nan(n,1);
RetHpt = strings(n,1); RetWpt = strings(n,1);
RetHci = strings(n,1); RetWci = strings(n,1);
Distinct = nan(n,1);

for i = 1:n
    st = string(arms{i,1});  mt = string(arms{i,2});
    key = [char(st) '|' char(mt)];
    Structure(i) = st;  Arm(i) = string(arms{i,3});

    % --- where the prior acts -------------------------------------------
    L = h3len(char(st));
    if ~usesPrior(key)
        PriorH3(i)    = sprintf('0 of %d', L);   % no AbLang term at all
        PriorOther(i) = "no";
    else
        PriorH3(i)    = sprintf('%d of %d', L - suppressed(key), L);
        PriorOther(i) = "yes";
    end

    % --- all-14-contact endpoints (Sec. IV-F verdicts) -------------------
    r = csum(csum.structure==st & csum.method==mt, :);
    assert(height(r)==1, 'contact_summary.csv: expected one row for %s', key);
    P3all(i) = r.preserved_3A_pct;
    P2all(i) = r.preserved_2A_pct;
    IdAll(i) = r.identity_conserved_pct;

    % --- CDR-H3 endpoints (per-loop dose-response) -----------------------
    q = loop(loop.structure==st & loop.method==mt & loop.loop=="H3", :);
    assert(height(q)==1, 'diag_by_loop.csv: expected one H3 row for %s', key);
    P3h3(i)   = q.preserved_3A_pct;
    DispH3(i) = q.mean_displacement;

    % --- humanness --------------------------------------------------------
    [OASis(i), RetHpt(i), RetHci(i)] = oasis_cell(oas, st, "Heavy", string(arms{i,4}));
    if st == "9NFU"
        [~, RetWpt(i), RetWci(i)] = oasis_cell(oas, st, "Whole", string(arms{i,4}));
    else
        RetWpt(i) = "--";   % VHH: the whole antibody IS the heavy domain
        RetWci(i) = "--";
    end

    % --- distinct sequences ----------------------------------------------
    d = man.n_distinct_in_arm(man.structure==st & man.method==mt);
    Distinct(i) = d(1);
end

T = table(Structure, Arm, PriorH3, PriorOther, P3all, P3h3, DispH3, OASis, ...
          RetHpt, RetWpt, Distinct, P2all, IdAll, RetHci, RetWci, ...
          'VariableNames', ...
   {'Structure','Arm','PriorH3Positions','PriorOnOtherLoops', ...
    'Pres3A_all14_pct','Pres3A_CDRH3_pct','MeanCaDisp_CDRH3_A', ...
    'OASisHeavyMean','RetentionHeavy','RetentionWhole','DistinctSequences', ...
    'Pres2A_all14_pct','IdentCons_all14_pct','RetentionHeavyCI','RetentionWholeCI'});

% Main text: the first eleven columns. 2 A preservation and identity
% conservation are carried by Table II for the main arms and are not
% discussed for the Tier B arms, so they go to the supplement, as do the
% bootstrap intervals on retention.
Tmain = T(:, 1:11);

disp(Tmain);
writetable(Tmain, fullfile(outDir,[tableLabel '.csv']));
write_tex_main(Tmain, fullfile(outDir,[tableLabel '.tex']));
render_png(Tmain, ...
   {'Sys.','Arm','Prior: H3 pos.','Prior: oth. loops','Pres 3A all14 (%)', ...
    'Pres 3A H3 (%)','Disp H3 (A)','OASis heavy','Reten. heavy', ...
    'Reten. whole','Distinct'}, ...
   {52 212 100 110 124 110 92 90 92 92 66}, 1300, ...
   fullfile(outDir,[tableLabel '.png']), 'Table III: Tier B arms');

writetable(T, fullfile(outDir,[tableLabel '_supp.csv']));
write_tex_supp(T, fullfile(outDir,[tableLabel '_supp.tex']));
render_png(T, ...
   {'Sys.','Arm','Prior: H3 pos.','Prior: oth. loops','Pres 3A all14 (%)', ...
    'Pres 3A H3 (%)','Disp H3 (A)','OASis heavy','Reten. heavy', ...
    'Reten. whole','Distinct','Pres 2A all14 (%)','Ident all14 (%)', ...
    'Reten. heavy 95% CI','Reten. whole 95% CI'}, ...
   {52 200 96 104 118 104 88 86 88 88 62 118 110 140 140}, 1660, ...
   fullfile(outDir,[tableLabel '_supp.png']), 'Table III (supplement)');

fprintf('\nWrote %s.{csv,tex,png} and %s_supp.{csv,tex,png} to %s\n', ...
        tableLabel, tableLabel, outDir);
end

% =======================================================================
function p = findfile(d, name)
p = fullfile(d, name);
if isfile(p), return; end
hits = dir(fullfile(d, ['*' name]));
assert(~isempty(hits), 'Could not find %s in %s', name, d);
p = fullfile(hits(1).folder, hits(1).name);
end

% -----------------------------------------------------------------------
function [h3len, supp, uses] = tierb_prior_coverage(man)
% NOTE: n_prior_suppressed is 0 for the baseline arm as well as for the full
% ensemble, because in run_TierB.py both get an empty blocked list; the
% baseline differs by carrying no AbLang term at all rather than by
% suppressing one. The model tag is what separates them, so
% "L - n_prior_suppressed" is applied only to arms that actually run a prior.
sel = startsWith(man.method, 'tierb_');
assert(any(sel), 'No tierb_* rows in the dedup manifest.');
M = man(sel, :);

ns = regexp(M.fasta_header, 'n_prior_suppressed=(\d+)', 'tokens', 'once');
assert(~any(cellfun(@isempty, ns)), ...
   ['A tierb_ FASTA header carries no n_prior_suppressed field. ' ...
    'Regenerate the manifest from Ablation_results/tierb_filled_seq/.']);
ns = cellfun(@(c) str2double(c{1}), ns);

md = regexp(M.fasta_header, 'model=(\S+)', 'tokens', 'once');
md = string(cellfun(@(c) c{1}, md, 'UniformOutput', false));
hasPrior = contains(md, 'AbLang');

supp = containers.Map('KeyType','char','ValueType','double');
uses = containers.Map('KeyType','char','ValueType','logical');
for k = unique(M.structure + "|" + M.method)'
    s = (M.structure + "|" + M.method) == k;
    assert(numel(unique(ns(s)))==1 && numel(unique(hasPrior(s)))==1, ...
           'Inconsistent headers within arm %s', k);
    supp(char(k)) = ns(find(s,1));
    uses(char(k)) = hasPrior(find(s,1));
end

% CDR-H3 length = the positions the H3-protected arm suppresses.
h3len = containers.Map('KeyType','char','ValueType','double');
for st = unique(M.structure)'
    s = M.structure==st & M.method=="tierb_h3prot";
    assert(any(s), 'No tierb_h3prot arm for %s; cannot read CDR-H3 length.', st);
    h3len(char(st)) = ns(find(s,1));
end
end

% -----------------------------------------------------------------------
function [meanVal, ptStr, ciStr] = oasis_cell(oas, st, chain, armKind)
o = oas(oas.structure==st & oas.chain==chain, :);
assert(~isempty(o), 'No OASis rows for %s / %s', st, chain);
switch armKind
    case "none"            % reference by construction, not measured
        meanVal = o.baseline_mean(1);
        ptStr   = "0*";      ciStr = "--";
    case "full_ensemble"   % reference by construction, not measured
        meanVal = o.ensemble_mean(1);
        ptStr   = "1.000*";  ciStr = "--";
    otherwise
        oi = o(o.arm==armKind, :);
        assert(height(oi)==1, 'No %s arm for %s / %s', armKind, st, chain);
        meanVal = oi.mean;
        ptStr   = sprintf('%.3f', oi.retention);
        ciStr   = sprintf('[%.3f, %.3f]', oi.retention_lo, oi.retention_hi);
end
end

% -----------------------------------------------------------------------
function write_tex_main(T, f)
fid = fopen(f,'w');
fprintf(fid, '%% Generated by make_tierb_table.m -- do not edit by hand.\n');
fprintf(fid, '\\begin{table*}[t]\n\\centering\n');
fprintf(fid, ['\\caption{DESIGN ARMS RESTRICTING WHERE THE REPERTOIRE PRIOR ' ...
  'ACTS. The four arms of Section~III-E. All four redesign every CDR ' ...
  'position and ran through one decode loop with a seed per design, which is ' ...
  'what makes them comparable with Tables~I and~II and distinguishes them ' ...
  'from the loop-group ablation of Section~IV-G, whose arms redesign one loop ' ...
  'group each. Contact preservation over all 14 ' ...
  'antigen-contact residues is from \\texttt{contact\\_summary.csv} and is the ' ...
  'quantity the verdicts in the text are computed on; CDR-H3 preservation and ' ...
  'mean C$\\alpha$ displacement are the H3 rows of \\texttt{diag\\_by\\_loop.csv}, ' ...
  'displacement being defined per loop only. OASis heavy means and retention ' ...
  'are from \\texttt{oasis\\_tierb\\_statistics.csv}; retention is of the full ' ...
  'ensemble gain over the baseline. Entries marked $^{*}$ are 0 and 1 by ' ...
  'construction and are not measured. Whole-antibody retention is given for ' ...
  '9NFU only, the VHH having no light chain, so its whole-antibody and heavy ' ...
  'values coincide. Distinct sequence counts are from ' ...
  '\\texttt{esmfold\\_ablation\\_dedup\\_manifest.csv}. 9NFU carries no anchor ' ...
  'arm. Bootstrap intervals on retention, 2\\,\\AA\\ preservation and identity ' ...
  'conservation are in Table~S14.}\n']);
fprintf(fid, '\\label{tab:tierb}\n\\footnotesize\n');
fprintf(fid, '\\begin{tabular}{llccrrrrrrr}\n\\hline\n');
fprintf(fid, [' & & \\multicolumn{2}{c}{Prior acts on} & All 14 & ' ...
   '\\multicolumn{2}{c}{CDR-H3} & & \\multicolumn{2}{c}{Retention} & \\\\\n']);
fprintf(fid, '\\cline{3-4}\\cline{6-7}\\cline{9-10}\n');
fprintf(fid, ['Sys. & Arm & H3 pos. & oth.\\ loops & Pres.\\ 3\\,\\AA & ' ...
   'Pres.\\ 3\\,\\AA & Disp.\\ (\\AA) & OASis & heavy & whole & Distinct \\\\\n']);
fprintf(fid, ' & & & & (\\%%) & (\\%%) & & & & & \\\\\n\\hline\n');
for i = 1:height(T)
    fprintf(fid, '%s & %s & %s & %s & %.2f & %.1f & %.2f & %.3f & %s & %s & %d \\\\\n', ...
        T.Structure(i), T.Arm(i), T.PriorH3Positions(i), T.PriorOnOtherLoops(i), ...
        T.Pres3A_all14_pct(i), T.Pres3A_CDRH3_pct(i), T.MeanCaDisp_CDRH3_A(i), ...
        T.OASisHeavyMean(i), tex_esc(T.RetentionHeavy(i)), ...
        tex_esc(T.RetentionWhole(i)), T.DistinctSequences(i));
    if i == 4, fprintf(fid, '\\hline\n'); end
end
fprintf(fid, '\\hline\n\\end{tabular}\n\\end{table*}\n');
fclose(fid);
end

% -----------------------------------------------------------------------
function write_tex_supp(T, f)
fid = fopen(f,'w');
fprintf(fid, '%% Generated by make_tierb_table.m -- do not edit by hand.\n');
fprintf(fid, '\\begin{table*}[t]\n\\centering\n');
fprintf(fid, ['\\caption{RESTRICTED-PRIOR ARMS, FULL ENDPOINT SET. Table~III with ' ...
  'the columns not discussed in Section~IV-F restored: 2\\,\\AA\\ contact ' ...
  'preservation and identity conservation over all 14 contacts, both from ' ...
  '\\texttt{contact\\_summary.csv}, and the 95\\%% bias-corrected and ' ...
  'accelerated bootstrap intervals on retention, 10{,}000 resamples at a fixed ' ...
  'seed, clustered over distinct sequences. Entries marked $^{*}$ are ' ...
  'references by construction and carry no interval.}\n']);
fprintf(fid, '\\label{tab:tierb-supp}\n\\scriptsize\n');
fprintf(fid, '\\begin{tabular}{llccrrrrrrrrrll}\n\\hline\n');
fprintf(fid, ['Sys. & Arm & H3 pos. & oth.\\ loops & Pres.\\ 3\\,\\AA & ' ...
   'Pres.\\ 2\\,\\AA & Ident. & Pres.\\ 3\\,\\AA & Disp.\\ (\\AA) & OASis & ' ...
   'Ret.\\ H & Ret.\\ W & Dist. & Ret.\\ H 95\\%% CI & Ret.\\ W 95\\%% CI \\\\\n']);
fprintf(fid, '\\hline\n');
for i = 1:height(T)
    fprintf(fid, ['%s & %s & %s & %s & %.2f & %.2f & %.2f & %.1f & %.2f & ' ...
                  '%.3f & %s & %s & %d & %s & %s \\\\\n'], ...
        T.Structure(i), T.Arm(i), T.PriorH3Positions(i), T.PriorOnOtherLoops(i), ...
        T.Pres3A_all14_pct(i), T.Pres2A_all14_pct(i), T.IdentCons_all14_pct(i), ...
        T.Pres3A_CDRH3_pct(i), T.MeanCaDisp_CDRH3_A(i), T.OASisHeavyMean(i), ...
        tex_esc(T.RetentionHeavy(i)), tex_esc(T.RetentionWhole(i)), ...
        T.DistinctSequences(i), tex_esc(T.RetentionHeavyCI(i)), ...
        tex_esc(T.RetentionWholeCI(i)));
    if i == 4, fprintf(fid, '\\hline\n'); end
end
fprintf(fid, '\\hline\n\\end{tabular}\n\\end{table*}\n');
fclose(fid);
end

function s = tex_esc(s)
s = string(s);
s = strrep(s, '[', '{[}');
s = strrep(s, ']', '{]}');
s = strrep(s, '--', '\textemdash');
s = strrep(s, '*', '$^{*}$');
end

% -----------------------------------------------------------------------
function render_png(T, hdr, widths, figW, f, name)
vars = T.Properties.VariableNames;
C = cell(height(T), numel(vars));
for i = 1:height(T)
    for j = 1:numel(vars)
        v = T.(vars{j})(i);
        if isnumeric(v)
            if contains(vars{j},'OASis')
                C{i,j} = sprintf('%.3f', v);          % 0.819
            elseif contains(vars{j},'Disp')
                C{i,j} = sprintf('%.2f', v);          % 2.76
            elseif contains(vars{j},'CDRH3')
                C{i,j} = sprintf('%.1f', v);          % 100.0, keeps the .0
            elseif contains(vars{j},'Distinct')
                C{i,j} = sprintf('%d', v);            % 65
            else
                C{i,j} = sprintf('%.2f', v);          % 87.14
            end
        else
            C{i,j} = char(v);
        end
    end
end
fig = figure('Color','w','Units','pixels','Position',[60 60 figW 300], ...
             'MenuBar','none','Name',name);
uitable(fig, 'Data', C, 'ColumnName', hdr, 'RowName', [], ...
        'Units','normalized','Position',[0.005 0.01 0.99 0.98], ...
        'FontName','Helvetica','FontSize',11, 'ColumnWidth', widths);
drawnow;
try
    exportgraphics(fig, f, 'Resolution', 300);
catch
    print(fig, f, '-dpng', '-r300');
end
end