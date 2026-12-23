function figure1_tradeoff()
% FIGURE1_TRADEOFF  Humanness against interface geometry, by design arm.
%
% Call it with its name and nothing else:
%
%     figure1_tradeoff
%
% Set the three paths in the USER PATHS block just below. They may be
% absolute, or relative to wherever this .m file sits, so the script and
% the data can live in different folders and you never pass anything in
% from the command line.
%
% X: OASis Heavy Identity, arm mean, from the OASis file (column
%    'Heavy OASis Identity'; arm read off the id).
% Y: antigen-contact preservation at 3 A, arm mean in percent, from the
%    contact file (column 'preserved_3A_rate' x 100, filtered by
%    'structure' and 'method').
% Error bars: 95% percentile cluster bootstrap on both axes.
%
% Writes <OUT_STEM>.pdf and <OUT_STEM>.png and prints every plotted
% number. Base MATLAB only; no toolboxes required.


OASIS_CSV    = '../Ablation_results/Oasis_TierB_results/oasis_scores.csv';
CONTACT_CSV  = '../contact_analysis/contact_analysis_ablation/contact_per_design.csv';
MANIFEST_CSV = '../esmfold_results/esmfold_ablation_dedup_manifest.csv';
OUT_STEM     = 'figs/fig1_tradeoff';   % no extension; .pdf and .png added



% ------------------------------------------------------------- settings
NBOOT       = 10000;     % bootstrap resamples
RNGSEED     = 0;         % fixed seed, so the figure is reproducible
MARGIN_PP   = 7.1;       % noninferiority margin, percentage points
clusterMode = 'seq';     % 'seq'    = cluster bootstrap over distinct
                         %            sequences, from the manifest
                         % 'design' = force a per-design bootstrap
                         %            everywhere (for comparison only)

% Arms: oasis-side name, contact-side method, label, marker, colour
arms = { ...
  'full_baseline',  'tierb_full_baseline',  'baseline', 'o', [0.18 0.16 0.43]; ...
  'full_ensemble',  'tierb_full_ensemble',  'ensemble', 's', [0.44 0.40 0.60]; ...
  'anchor',         'tierb_anchor',         'anchor',   '^', [0.51 0.75 0.73]; ...
  'h3prot',         'tierb_h3prot',         'h3prot',   'd', [0.15 0.45 0.75]};

systems  = {'9NH7','9NFU'};
sysTitle = {'9NH7  (VHH, anti-HA)','9NFU  (scFv, anti-TcdB)'};

% --------------------------------------------------- resolve the paths
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end

oasisCsv   = anchorPath(OASIS_CSV,   scriptDir);
contactCsv = anchorPath(CONTACT_CSV, scriptDir);

mustExist(oasisCsv,   'OASIS_CSV',   scriptDir);
mustExist(contactCsv, 'CONTACT_CSV', scriptDir);

if isempty(MANIFEST_CSV)
    manifestCsv = '';
else
    manifestCsv = anchorPath(MANIFEST_CSV, scriptDir);
    if ~isfile(manifestCsv)
        warning('figure1_tradeoff:noManifest', ...
            ['Manifest not found:\n    %s\nFalling back to a per-design ' ...
             'bootstrap. Fix MANIFEST_CSV, or set it to '''' to silence ' ...
             'this.'], manifestCsv);
        manifestCsv = '';
    end
end

fprintf('OASis   : %s\n', oasisCsv);
fprintf('Contacts: %s\n', contactCsv);

outPath = anchorPath(OUT_STEM, scriptDir);
[outDir, outName, outExt] = fileparts(outPath);
if ~isempty(outExt), outName = [outName outExt]; end   % tolerate a suffix
if ~isfolder(outDir), mkdir(outDir); end
outPath = fullfile(outDir, outName);

rng(RNGSEED);

% ------------------------------------------------------------- read data
O = readtable(oasisCsv,   'VariableNamingRule','preserve');
C = readtable(contactCsv, 'VariableNamingRule','preserve');

requireVars(O, {'id','Heavy OASis Identity'}, oasisCsv);
requireVars(C, {'structure','method','preserved_3A_rate'}, contactCsv);

% Parse the OASis id: <STRUCTURE>_<arm>_s<seed>
oid   = string(O.id);
tok   = regexp(oid, '^(9NH7|9NFU)_(.+)_s(\d+)$', 'tokens', 'once');
keep  = ~cellfun(@isempty, tok);
tok   = vertcat(tok{keep});
O     = O(keep,:);
O.sys  = string(tok(:,1));
O.arm  = string(tok(:,2));
O.seed = str2double(string(tok(:,3)));

oHeavy = O.('Heavy OASis Identity');
if ~isnumeric(oHeavy), oHeavy = str2double(string(oHeavy)); end
% Where the heavy column is blank, fall back to the single 'oasis' score
fallback = isnan(oHeavy);
if any(fallback) && ismember('oasis', O.Properties.VariableNames)
    oall = O.oasis;
    if ~isnumeric(oall), oall = str2double(string(oall)); end
    oHeavy(fallback) = oall(fallback);
end
O.heavy = oHeavy;

cStruct = string(C.structure);
cMethod = string(C.method);
cPres   = C.preserved_3A_rate;
if ~isnumeric(cPres), cPres = str2double(string(cPres)); end
cPres   = cPres * 100;    % to percentage points

if ismember('design_id', C.Properties.VariableNames)
    cDesignId = string(C.design_id);
else
    cDesignId = strings(0,1);
end

% ------------------------------------------ dedup manifest (clusters)
% Clusters for the bootstrap are distinct sequences, identified by
% seq_sha256_12 in the dedup manifest and joined on design_id:
%     oasis id  9NH7_anchor_s12
%       -> structure 9NH7, arm 'anchor', seed 12
%       -> contact/manifest method  'tierb_' + arm  = tierb_anchor
%       -> design_id  9NH7_tierb_anchor_012   (3 digits, no 's')
% An arm the manifest does not cover falls back to a per-design
% bootstrap, and the printout at the end says which arms did.
seqMap = containers.Map('KeyType','char','ValueType','char');
haveManifest = false;
if ~isempty(manifestCsv)
    M = readtable(manifestCsv, 'VariableNamingRule','preserve');
    idCol  = pickVar(M, {'design_id','designID','design'});
    shaCol = pickVar(M, {'seq_sha256_12','seq_sha256','sha256_12','seq_hash'});
    if isempty(idCol) || isempty(shaCol)
        warning('figure1_tradeoff:manifestCols', ...
            ['Manifest has no design_id / seq_sha256_12 pair; ' ...
             'falling back to a per-design bootstrap everywhere.']);
    else
        mid  = string(M.(idCol));
        msha = string(M.(shaCol));
        for k = 1:numel(mid)
            seqMap(char(mid(k))) = char(msha(k));
        end
        haveManifest = true;
        fprintf('Manifest: %s  (%d design_ids)\n', manifestCsv, numel(mid));
    end
else
    fprintf('Manifest: none set - bootstrapping over designs.\n');
end

% ------------------------------------------------------------ assemble
res = struct([]);
for s = 1:numel(systems)
    for a = 1:size(arms,1)
        method = arms{a,2};

        mx = O.sys == systems{s} & O.arm == arms{a,1};
        my = cStruct == systems{s} & cMethod == method;

        x  = O.heavy(mx);
        sx = O.seed(mx);
        okx = ~isnan(x);  x = x(okx);  sx = sx(okx);

        y = cPres(my);
        if ~isempty(cDesignId)
            yIds = cDesignId(my);
        else
            yIds = strings(numel(y),1);
        end
        oky = ~isnan(y);  y = y(oky);  yIds = yIds(oky);

        if isempty(x) || isempty(y)
            continue    % arm absent for this system (9NFU has no anchor)
        end

        % design_id for the OASis rows, built by the mapping above
        xIds = strings(numel(sx),1);
        for k = 1:numel(sx)
            xIds(k) = sprintf('%s_%s_%03d', systems{s}, method, sx(k));
        end

        [kx, foundX] = seqKeys(seqMap, xIds, haveManifest);
        [ky, foundY] = seqKeys(seqMap, yIds, haveManifest);

        modeX = 'seq';  modeY = 'seq';
        if ~all(foundX), kx = string((1:numel(x))'); modeX = 'design'; end
        if ~all(foundY), ky = string((1:numel(y))'); modeY = 'design'; end
        if strcmpi(clusterMode, 'design')
            kx = string((1:numel(x))'); modeX = 'design';
            ky = string((1:numel(y))'); modeY = 'design';
        end

        [mX, loX, hiX] = clusterBoot(x, kx, NBOOT);
        [mY, loY, hiY] = clusterBoot(y, ky, NBOOT);

        r = struct('sys', systems{s}, 'label', arms{a,3}, ...
                   'marker', arms{a,4}, 'colour', arms{a,5}, ...
                   'x', mX, 'xlo', loX, 'xhi', hiX, ...
                   'y', mY, 'ylo', loY, 'yhi', hiY, ...
                   'nx', numel(x), 'ny', numel(y), ...
                   'ncx', numel(unique(kx)), 'ncy', numel(unique(ky)), ...
                   'modeX', modeX, 'modeY', modeY);
        if isempty(res), res = r; else, res(end+1) = r; end %#ok<AGROW>
    end
end

if isempty(res)
    error('figure1_tradeoff:noArms', ...
          'No arm matched in both files. Check the id and method names.');
end

% ---------------------------------------------------------------- plot
% Forced light styling: MATLAB's dark theme would otherwise give the
% axes a black background and white text, which is not a paper figure.
fig = figure('Color','w','Units','centimeters','Position',[2 2 24 10.5], ...
             'InvertHardcopy','off');
try, theme(fig,'light'); catch, end       %#ok<CTCH>  R2025a and later
set(fig,'Color','w');

tl = tiledlayout(fig, 1, numel(systems), 'TileSpacing','compact', ...
                 'Padding','compact');

ANG = char(197);   % the A-ring character, no LaTeX needed

for s = 1:numel(systems)
    ax = nexttile(tl); hold(ax,'on'); box(ax,'on');
    set(ax, 'Color','w', 'XColor','k', 'YColor','k', ...
            'GridColor',[0.15 0.15 0.15], ...
            'FontName','Helvetica', 'FontSize',9, 'LineWidth',0.7, ...
            'TickDir','out', 'Layer','top');

    idx = find(strcmp({res.sys}, systems{s}));
    if isempty(idx)
        title(ax, sysTitle{s}, 'FontWeight','normal', 'Color','k');
        continue
    end

    % Axis limits first, so label placement can use them
    xl = [min([res(idx).xlo]) - 0.045, max([res(idx).xhi]) + 0.045];
    ySpan = [min([res(idx).ylo]), max([res(idx).yhi])];
    b = idx(strcmp({res(idx).label}, 'baseline'));
    if ~isempty(b)
        yb = res(b).y;
        ySpan = [min(ySpan(1), yb-MARGIN_PP), max(ySpan(2), yb+MARGIN_PP)];
    end
    pad = max(4, 0.18*diff(ySpan));
    yl  = [ySpan(1)-pad, ySpan(2)+pad];
    xlim(ax, xl); ylim(ax, yl);

    % Reference band: baseline mean, +/- the noninferiority margin
    if ~isempty(b)
        fill(ax, [xl(1) xl(2) xl(2) xl(1)], ...
                 [yb-MARGIN_PP yb-MARGIN_PP yb+MARGIN_PP yb+MARGIN_PP], ...
             [0.90 0.92 0.95], 'EdgeColor','none', 'FaceAlpha',1, ...
             'HandleVisibility','off');
        plot(ax, xl, [yb yb], '-',  'Color',[0.45 0.45 0.45], 'LineWidth',0.9);
        plot(ax, xl, [yb-MARGIN_PP yb-MARGIN_PP], ':', ...
             'Color',[0.45 0.45 0.45], 'LineWidth',0.8);
        plot(ax, xl, [yb+MARGIN_PP yb+MARGIN_PP], ':', ...
             'Color',[0.45 0.45 0.45], 'LineWidth',0.8);
        text(ax, xl(2)-0.004, yb-MARGIN_PP-0.6, ...
             sprintf('%.1f pp margin', MARGIN_PP), ...
             'FontName','Helvetica','FontSize',7.5,'Color',[0.40 0.40 0.40], ...
             'HorizontalAlignment','right','VerticalAlignment','top');
    end

    % Points with 95% CI on both axes
    for k = idx
        r = res(k);
        plot(ax, [r.xlo r.xhi], [r.y r.y], '-', 'Color',r.colour, 'LineWidth',1.1);
        plot(ax, [r.x r.x], [r.ylo r.yhi], '-', 'Color',r.colour, 'LineWidth',1.1);
        plot(ax, r.x, r.y, r.marker, 'MarkerSize',7, ...
             'MarkerFaceColor',r.colour, 'MarkerEdgeColor','w', 'LineWidth',0.8);
    end

    % Labels, placed to avoid the bars, the band edges and each other
    placeLabels(ax, res(idx), xl, yl);

    xlabel(ax, 'OASis Heavy Identity', 'Color','k');
    if s == 1
        ylabel(ax, ['Antigen contacts preserved at 3 ' ANG ' (%)'], 'Color','k');
    end
    title(ax, sysTitle{s}, 'FontWeight','normal', 'Color','k');
end

% ------------------------------------------------------------- numbers
fprintf('\n%-6s %-10s %8s %8s %8s   %8s %8s %8s   %5s %5s\n', ...
        'sys','arm','OASis','lo','hi','pres%','lo','hi','nX','nY');
for k = 1:numel(res)
    r = res(k);
    fprintf('%-6s %-10s %8.4f %8.4f %8.4f   %8.2f %8.2f %8.2f   %5d %5d\n', ...
            r.sys, r.label, r.x, r.xlo, r.xhi, r.y, r.ylo, r.yhi, r.nx, r.ny);
end

fprintf('\nBootstrap: %d resamples, seed %d.\n', NBOOT, RNGSEED);
fprintf('%-6s %-10s %-24s %-24s\n', 'sys','arm','OASis axis','contact axis');
anyDesign = false;
for k = 1:numel(res)
    r = res(k);
    fprintf('%-6s %-10s %-24s %-24s\n', r.sys, r.label, ...
            sprintf('%d %s clusters', r.ncx, clusterWord(r.modeX)), ...
            sprintf('%d %s clusters', r.ncy, clusterWord(r.modeY)));
    anyDesign = anyDesign || strcmp(r.modeX,'design') || strcmp(r.modeY,'design');
end
if anyDesign
    fprintf(['\nNOTE: arms marked "design" had no manifest coverage, so ' ...
             'their\n      intervals are a per-design bootstrap. Say so ' ...
             'in the caption.\n']);
end
fprintf('\nNoninferiority band: baseline mean +/- %.1f pp.\n\n', MARGIN_PP);

% -------------------------------------------------------------- export
try
    exportgraphics(fig, [outPath '.pdf'], 'ContentType','vector');
    exportgraphics(fig, [outPath '.png'], 'Resolution',600);
catch
    set(fig,'PaperPositionMode','auto');
    print(fig, [outPath '.pdf'], '-dpdf', '-painters');
    print(fig, [outPath '.png'], '-dpng', '-r600');
end
fprintf('Wrote %s.pdf and %s.png\n', outPath, outPath);

end

% ===================================================================
function name = pickVar(T, candidates)
% First of CANDIDATES present in table T, case-insensitive; '' if none.
name = '';
vars = T.Properties.VariableNames;
for k = 1:numel(candidates)
    hit = find(strcmpi(vars, candidates{k}), 1);
    if ~isempty(hit), name = vars{hit}; return; end
end
end

% ===================================================================
function [keys, found] = seqKeys(seqMap, ids, haveManifest)
% Look design_ids up in the manifest. KEYS are sequence fingerprints;
% FOUND is false wherever an id is missing, which sends that arm to a
% per-design bootstrap.
n     = numel(ids);
keys  = strings(n,1);
found = false(n,1);
if ~haveManifest || n == 0
    return;
end
for k = 1:n
    key = char(ids(k));
    if ~isempty(key) && isKey(seqMap, key)
        keys(k)  = string(seqMap(key));
        found(k) = true;
    end
end
end

% ===================================================================
function p = anchorPath(p, scriptDir)
% Leave an absolute path alone; anchor a relative one to the script folder.
p = char(p);
if isempty(p)
    error('figure1_tradeoff:emptyPath', ...
          'A path in the USER PATHS block is empty.');
end
isAbs = startsWith(p, filesep) ...
        || ~isempty(regexp(p, '^[A-Za-z]:[\\/]', 'once')) ...   % C:\ or C:/
        || startsWith(p, '\\');                                 % UNC share
if ~isAbs
    p = fullfile(scriptDir, p);
end
end

% ===================================================================
function mustExist(f, varName, scriptDir)
if isfile(f), return; end
error('figure1_tradeoff:missingFile', ...
      ['Cannot find the file set in %s:\n    %s\n\n' ...
       'Edit the %s line in the USER PATHS block at the top of this ' ...
       'script.\nA relative path is taken from the script folder:\n    %s\n'], ...
      varName, f, varName, scriptDir);
end

% ===================================================================
function requireVars(T, names, srcFile)
missing = names(~ismember(names, T.Properties.VariableNames));
if ~isempty(missing)
    error('figure1_tradeoff:missingColumn', ...
          '%s is missing column(s): %s', srcFile, strjoin(missing, ', '));
end
end

% ===================================================================
function [m, lo, hi] = clusterBoot(v, key, nboot)
% Mean of v with a 95% percentile cluster bootstrap. Clusters are drawn
% with replacement; every member of a drawn cluster enters the resample.

v = v(:); key = key(:);
m = mean(v);

[uk, ~, g] = unique(key);
nc = numel(uk);
cells = accumarray(g, (1:numel(v))', [nc 1], @(ix){v(ix)});

sums = cellfun(@sum,   cells);
cnts = cellfun(@numel, cells);

bm = zeros(nboot,1);
for b = 1:nboot
    pick  = randi(nc, nc, 1);
    bm(b) = sum(sums(pick)) / sum(cnts(pick));
end

lo = prctileLocal(bm, 2.5);
hi = prctileLocal(bm, 97.5);
end

% ===================================================================
function q = prctileLocal(x, p)
% Linear-interpolation percentile; no Statistics Toolbox needed.
x = sort(x(:));
n = numel(x);
if n == 1, q = x; return; end
pos = (p/100) * n + 0.5;
pos = min(max(pos, 1), n);
lo = floor(pos); hi = ceil(pos);
if lo == hi
    q = x(lo);
else
    q = x(lo) + (pos - lo) * (x(hi) - x(lo));
end
end

% ===================================================================
function w = clusterWord(mode)
if strcmp(mode, 'seq'), w = 'sequence'; else, w = 'design'; end
end

% ===================================================================
function placeLabels(ax, rs, xl, yl)
% Put each arm name next to its point: above by default, below when
% above would collide with a label already placed or leave the axes.
dx = diff(xl);  dy = diff(yl);
gap  = 0.028*dy;          % vertical clearance from the error bar
halfW = 0.085*dx;         % rough half-width of a label, in data units
placed = zeros(0,2);

[~, order] = sort([rs.x]);
for k = order(:)'
    r = rs(k);
    cand = [r.x, r.yhi + gap, 1; ...     % above, bottom-aligned
            r.x, r.ylo - gap, 0];        % below, top-aligned
    chosen = 1;
    for c = 1:size(cand,1)
        yv = cand(c,2);
        if yv > yl(2) - 0.02*dy || yv < yl(1) + 0.02*dy, continue; end
        clash = false;
        for p = 1:size(placed,1)
            if abs(placed(p,1) - cand(c,1)) < 2*halfW && ...
               abs(placed(p,2) - yv) < 0.085*dy
                clash = true; break
            end
        end
        if ~clash, chosen = c; break; end
    end
    yv = cand(chosen,2);
    yv = min(max(yv, yl(1)+0.02*dy), yl(2)-0.02*dy);
    if cand(chosen,3) == 1, va = 'bottom'; else, va = 'top'; end

    ha = 'center';  xv = r.x;
    if xv - halfW < xl(1), ha = 'left';  xv = r.x - 0.2*halfW; end
    if xv + halfW > xl(2), ha = 'right'; xv = r.x + 0.2*halfW; end

    text(ax, xv, yv, r.label, 'FontName','Helvetica', 'FontSize',9, ...
         'FontWeight','bold', 'Color',r.colour, ...
         'HorizontalAlignment',ha, 'VerticalAlignment',va, 'Clipping','on');
    placed(end+1,:) = [r.x, yv]; %#ok<AGROW>
end
end