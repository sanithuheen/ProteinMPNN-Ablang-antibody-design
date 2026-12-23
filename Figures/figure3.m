%% FIGURE 3 - Dose-response: interface cost against how much of CDR-H3 the
%  repertoire prior writes.  One panel, 9NH7, CDR-H3 only.
%
%  Edit the CONFIG block below, then press Run.
%  The script does not care where this .m file lives.
%
%  Left axis  : CDR-H3 antigen-contact preservation at 3 A (line + markers)
%               from diag_by_loop.csv, column preserved_3A_pct
%  Right axis : fraction of CDR-H3 contacts displaced beyond 3 A (bars)
%               from diag_displacement_bands.csv, band == ">3A", column pct
%
%  Expected values (asserted below):
%    preservation 100.0, 97.9, 83.8, 67.1
%    beyond-3A      0.0,  2.1, 16.2, 32.9

clear; close all; clc;

%% ======================= CONFIG - EDIT THESE ============================
% Full paths to the two input CSVs.
byLoopCsv = '../contact_analysis/contact_analysis_ablation/diag_by_loop.csv';
bandsCsv  = '../contact_analysis/contact_analysis_ablation/diag_displacement_bands.csv';

% Where the figure files are written (base name, no extension).
% Leave as '' to write them next to this .m file.
outBase   = '';

% ---- colours ----------------------------------------------------------
% RGB triplets in the range 0-1, or any MATLAB colour spec ('r', '#1C4F8C').
% Hex strings work in R2019a and later.
colLine   = [0.18 0.16 0.43];   % preservation line, markers and left axis
colBar    = [0.25 0.65 0.63];   % beyond-3A bars and right axis
barAlpha  = 0.45;               % bar fill transparency, 0 (clear) to 1 (solid)
colText   = colLine;            % the numeric labels above each point
colBg     = 'w';                % figure background
showLabels = true;              % print the preservation value above each point

% A few ready-made pairs, if you would rather not pick:
%   blue / orange   [0.11 0.31 0.55]  [0.78 0.49 0.16]   (default)
%   teal / rust     [0.00 0.40 0.45]  [0.70 0.27 0.10]
%   navy / gold     [0.08 0.17 0.38]  [0.85 0.65 0.13]
%   grey / red      [0.35 0.35 0.35]  [0.75 0.15 0.15]
%   print-safe grey [0.20 0.20 0.20]  [0.60 0.60 0.60]

% ---- size -------------------------------------------------------------
figWidthCm  = 17;    % single-column IEEE is about 8.9 cm, double is 18.2 cm
figHeightCm = 9;
fontSize    = 9;
% ========================================================================

if isempty(outBase)
    here = fileparts(mfilename('fullpath'));
    if isempty(here), here = pwd; end
    outBase = fullfile(here, 'fig3_dose_response');
end

assert(isfile(byLoopCsv), 'Cannot find diag_by_loop.csv at:\n  %s', byLoopCsv);
assert(isfile(bandsCsv),  'Cannot find diag_displacement_bands.csv at:\n  %s', bandsCsv);

STRUCT = '9NH7';
LOOP   = 'H3';
ANG    = char(197);   % the Angstrom sign, drawn by the default TeX interpreter

%% ---- arms, in dose order ----------------------------------------------
% The x axis is categorical: four equally spaced slots, in dose order.
% Slots 1 and 2 are both dose 0 and differ only in whether the prior acts
% on the other CDR loops, so they are drawn as separate slots, not merged.
arms    = {'tierb_full_baseline','tierb_h3prot','tierb_anchor','tierb_full_ensemble'};
tickLab = {'0 of 15','0 of 15','14 of 15','15 of 15'};
subLab  = {'(no prior anywhere)','(prior on other loops)','',''};
xpos    = 1:4;

%% ---- read --------------------------------------------------------------
L = readtable(byLoopCsv, 'TextType','string');
B = readtable(bandsCsv,  'TextType','string');

pres = nan(1,numel(arms));
beyd = nan(1,numel(arms));

for k = 1:numel(arms)
    a = arms{k};

    rL = L(L.structure == STRUCT & L.loop == LOOP & L.method == a, :);
    assert(height(rL) == 1, 'Expected exactly 1 row in %s for %s/%s/%s, found %d.', ...
           byLoopCsv, STRUCT, LOOP, a, height(rL));
    pres(k) = rL.preserved_3A_pct;

    rB = B(B.structure == STRUCT & B.loop == LOOP & B.method == a & B.band == ">3A", :);
    assert(height(rB) == 1, 'Expected exactly 1 row in %s for %s/%s/%s/>3A, found %d.', ...
           bandsCsv, STRUCT, LOOP, a, height(rB));
    beyd(k) = rB.pct;
end

%% ---- check against the values stated in the figure spec ----------------
expPres = [100.0 97.9 83.8 67.1];
expBeyd = [  0.0  2.1 16.2 32.9];
assert(all(abs(pres - expPres) < 0.05), ...
    'Preservation values do not match the spec: got [%s], expected [%s].', ...
    num2str(pres,'%.1f '), num2str(expPres,'%.1f '));
assert(all(abs(beyd - expBeyd) < 0.05), ...
    'Beyond-3A values do not match the spec: got [%s], expected [%s].', ...
    num2str(beyd,'%.1f '), num2str(expBeyd,'%.1f '));

%% ---- figure ------------------------------------------------------------
f  = figure('Color',colBg,'Units','centimeters', ...
            'Position',[2 2 figWidthCm figHeightCm]);
ax = axes(f); hold(ax,'on');

yLo = 0; yHi = 104;   % left axis
rLo =  0; rHi = 40;    % right axis

% right axis first, so the bars sit behind the line
yyaxis(ax,'right');
hBar = bar(ax, xpos, beyd, 0.5, 'FaceColor', colBar, 'FaceAlpha', barAlpha, ...
           'EdgeColor', colBar, 'LineWidth', 0.75);
ylabel(ax, ['CDR-H3 contacts beyond 3 ' ANG ' (%)']);
ylim(ax, [rLo rHi]);
ax.YColor = colBar;

yyaxis(ax,'left');
% The line joins the three distinct dose levels. Slot 2 is a second arm at
% dose 0, so it is a free-standing marker rather than a point on the curve.
ord   = [1 3 4];
hLine = plot(ax, xpos(ord), pres(ord), '-o', 'Color', colLine, 'LineWidth', 1.6, ...
             'MarkerFaceColor', colLine, 'MarkerSize', 7);
hSq   = plot(ax, xpos(2), pres(2), 's', 'Color', colLine, 'LineWidth', 1.6, ...
             'MarkerFaceColor', colBg, 'MarkerSize', 8);
ylabel(ax, ['CDR-H3 contacts preserved at 3 ' ANG ' (%)']);
ylim(ax, [yLo yHi]);
ax.YColor = colLine;

% value labels above each point
if showLabels
    for k = 1:numel(arms)
        text(ax, xpos(k), pres(k) + 0.030*(yHi-yLo), sprintf('%.1f', pres(k)), ...
            'HorizontalAlignment','center', 'FontSize', fontSize-1, 'Color', colText);
    end
end

xlim(ax, [0.4 4.6]);
xticks(ax, xpos);
xticklabels(ax, tickLab);
xlabel(ax, 'CDR-H3 positions at which the repertoire prior acts');
title(ax, ['9NH7: interface cost scales with how much of CDR-H3 the prior writes'], ...
      'FontWeight','bold');

set(ax, 'FontSize', fontSize, 'Box','off', 'TickDir','out', ...
        'XGrid','off', 'YGrid','on', 'Layer','top');

% the two dose-0 slots get a second line under the tick, drawn by hand so
% that it works on every MATLAB version
for k = 1:numel(subLab)
    if ~isempty(subLab{k})
        text(ax, xpos(k), yLo - 0.055*(yHi-yLo), subLab{k}, ...
            'HorizontalAlignment','center', 'VerticalAlignment','top', ...
            'FontSize', fontSize-1.5, 'Clipping','off');
    end
end

legend(ax, [hLine hSq hBar], ...
       {['preserved at 3 ' ANG ' (left axis)'], ...
        'dose 0, prior on the other loops', ...
        ['beyond 3 ' ANG ' (right axis)']}, ...
       'Location','southwest', 'Box','off', 'FontSize', fontSize-1);

%% ---- export ------------------------------------------------------------
try
    exportgraphics(f, [outBase '.pdf'], 'ContentType','vector');
    exportgraphics(f, [outBase '.png'], 'Resolution', 400);
catch   % MATLAB older than R2020a
    set(f, 'PaperPositionMode','auto');
    print(f, [outBase '.pdf'], '-dpdf', '-painters');
    print(f, [outBase '.png'], '-dpng', '-r400');
end
fprintf('Wrote %s.pdf and %s.png\n', outBase, outBase);

%% ---- caption -----------------------------------------------------------
fprintf(['\nCaption draft:\n' ...
 'Fig. 3. Interface cost against the extent of CDR-H3 the repertoire prior writes, 9NH7.\n' ...
 'CDR-H3 antigen-contact preservation at 3 A (left axis, line) and the fraction of CDR-H3\n' ...
 'contacts displaced beyond 3 A (right axis, bars), over 10 contact residues x 100 designs\n' ...
 'per arm. The x axis is categorical and ordered by dose. The two leftmost slots are both\n' ...
 'dose 0 and differ only in whether the prior acts on the other CDR loops: the first applies\n' ...
 'no prior anywhere, the second applies it everywhere except CDR-H3. They are shown at the\n' ...
 'same dose and not merged, because they are distinct design arms; the second is drawn as a\n' ...
 'free-standing marker rather than a point on the curve. Points are arm means over 100\n' ...
 'designs; no intervals are shown, because the input tables are aggregated per arm and\n' ...
 'carry no per-design values.\n']);