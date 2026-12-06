%% BP vs BP+OSD-0 at every evaluated point, with the number of OSD invocations
%  Data are entered by hand in the DATA block below (taken from the simulation log). ONE figure is produced:
%  QC code (left), SC code (right). Teal = random errors, purple = random errors + burst.
%    top row    : LER of BP alone (dashed) vs BP+OSD-0 (solid)
%    bottom row : number of frames on which OSD was invoked (= BP did not converge), light bars,
%                 and how many of them OSD-0 corrected, dark bars; labels give invoked/simulated frames
%
%  Definitions (per point, N = number of simulated frames):
%    BP only      : every frame on which BP did not converge is a failure, plus the frames on which BP
%                   converged to a wrong estimate:   LER_BP     = (BPfail + BPwrong) / N
%    BP + OSD-0   : frames on which OSD-0 also fails, plus BP converged-wrong frames:
%                                                     LER_BP+OSD = log_err / N = (OSDfail + BPwrong) / N
%    OSD invoked  : BPfail;   OSD corrected : BPfail - OSDfail
%
%  Re-run after updating the DATA block.
clear; clc; close all

outprefix = 'bp_vs_osd';           % output file prefix

%% ============================ DATA (edit here) ============================
% One row per evaluated point; add rows / change values by hand when new results are available.
% Columns:  p_d | frames | BPfail (= OSD invoked) | OSD corrected | BP converged-wrong | log_err
% (all taken from the BREAKDOWN / OSD STATS lines of the log; log_err = BPfail - OSDcorrected + BPwrong)
%   random : random depolarizing errors only       burst : random errors + burst
%   p_d  frames  BPfail  OSDcorr  BPwrong  log_err
QC_random = [
  0.010   10000      5      2     22     25;
  0.020   10000     48     26    195    217;
  0.030    1000     45     17     68     96;
  0.040    1000    128     57    147    218;
  0.050    1000    356     99    232    489;
  0.060    1000    731     82    121    770;
  0.070     100     95      5      4     94;
  0.080     100    100      0      0    100;
  0.090     100    100      0      0    100;
  0.100     100    100      0      0    100;
];

QC_burst = [
  0.010   10000     27     15     38     50;
  0.020   10000    248    106    293    435;
  0.030    1000    106     37     97    166;
  0.040    1000    318     93    157    382;
  0.050    1000    665    117    163    711;
  0.060    1000    920     37     51    934;
  0.070     100    100      0      0    100;
  0.080     100    100      0      0    100;
  0.090     100    100      0      0    100;
  0.100     100    100      0      0    100;
];

SC_random = [
  0.020  100000      2      0      0      2;
  0.030   10000      3      0      0      3;
  0.040    1000      3      1      0      2;
  0.050    1000      7      0      0      7;
  0.060    1000     27      3      1     25;
  0.070    1000    121     41      5     85;
  0.080     100     57     10      2     49;
  0.090     100     97      0      0     97;
  0.100     100    100      0      0    100;
];

SC_burst = [
  0.010  100000      1      0      0      1;
  0.020  100000     19      0      0     19;
  0.030   10000     10      0      1     11;
  0.040    1000      5      1      0      4;
  0.050    1000     10      0      0     10;
  0.060    1000     42      4      2     40;
  0.070    1000    208     76      5    137;
  0.080     100     77      6      1     72;
  0.090     100     99      0      0     99;
  0.100     100    100      0      0    100;
];

cases = {'QC', 0, QC_random; 'QC', 1, QC_burst; 'SC', 0, SC_random; 'SC', 1, SC_burst};
Code = {};  Bust = [];  A = zeros(0, 6);
for c = 1:size(cases, 1)
    n = size(cases{c, 3}, 1);
    Code = [Code; repmat(cases(c, 1), n, 1)];
    Bust = [Bust; repmat(cases{c, 2}, n, 1)];
    A    = [A; cases{c, 3}];
end
T = table(Code, Bust, A(:,1), A(:,2), A(:,3), A(:,4), A(:,5), A(:,6), ...
          'VariableNames', {'Code', 'Bust', 'pr', 'frames', 'inv', 'corr', 'bpwrong', 'logerr'});
T = sortrows(T, {'Code', 'Bust', 'pr'});
bad = T.inv - T.corr + T.bpwrong ~= T.logerr | T.corr > T.inv;
if any(bad)
    warning('%d row(s) are inconsistent (log_err ~= BPfail - OSDcorr + BPwrong): first %s, burst %d, p_d=%.3f', ...
            sum(bad), T.Code{find(bad, 1)}, T.Bust(find(bad, 1)), T.pr(find(bad, 1)));
end
fprintf('%d evaluated points used\n\n', height(T));

%% ---------- console summary ----------
fprintf('%-4s %-6s %-6s %-8s %-10s %-10s %-12s %-12s %-12s %-8s\n', ...
        'Code', 'Burst', 'p_d', 'Frames', 'OSDinvoked', 'OSDcorr', 'LER_BP', 'LER_BP+OSD', 'BPwrong', 'Gain');
for k = 1:height(T)
    lb = (T.inv(k) + T.bpwrong(k)) / T.frames(k);
    lo = T.logerr(k) / T.frames(k);
    fprintf('%-4s %-6d %-6.3f %-8d %-10d %-10d %-12.3e %-12.3e %-12d %-8.2f\n', ...
        T.Code{k}, T.Bust(k), T.pr(k), T.frames(k), T.inv(k), T.corr(k), lb, lo, T.bpwrong(k), lb / max(lo, eps));
end

%% ---------- one figure: QC (left) and SC (right); LER on top, OSD statistics below ----------
codes = {'QC', 'SC'};
names = {'QC code (p=24)', 'SC code (p=12)'};
blab  = {'random', 'random + burst'};
bcol  = {[0.20 0.65 0.60], [0.68 0.48 0.82]};     % pastel teal: random errors | pastel purple: random + burst
fs    = 14;                                        % base font size of the axes (ticks, labels, titles scale with it)

allpr = unique(T.pr);                              % common p_d grid for all four panels
xl    = [min(allpr) / 1.15, max(allpr) * 1.15];

lerAll = [(T.inv + T.bpwrong) ./ T.frames; T.logerr ./ T.frames];
lerAll = lerAll(lerAll > 0);
yl     = [min(lerAll) / 2, 1.5];                   % common LER range
ymaxN  = max([T.inv; 1]);                          % common range for the OSD counts

figure('Position', [50 50 1600 1000], 'Color', 'w');
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'BP vs BP + OSD-0 and number of OSD invocations', 'FontWeight', 'bold', 'FontSize', fs + 5);

for ci = 1:2
    %% ---- top: LER ----
    ax1 = nexttile(ci);  hold(ax1, 'on');
    hl = gobjects(0);
    for b = 0:1
        S = sortrows(T(strcmp(T.Code, codes{ci}) & T.Bust == b, :), 'pr');
        if isempty(S), continue; end
        pr = S.pr;
        lerBP  = (S.inv + S.bpwrong) ./ S.frames;
        lerOSD = S.logerr ./ S.frames;
        col = bcol{b + 1};
        both = lerBP > 0 & lerOSD > 0;
        if any(both)          % shaded gap = improvement due to OSD-0
            xx = pr(both);  yb = lerBP(both);  yo = lerOSD(both);
            patch([xx; flipud(xx)], [yb; flipud(yo)], col, 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
                  'HandleVisibility', 'off');
        end
        m1 = lerBP > 0;   m2 = lerOSD > 0;
        h1 = plot(pr(m1), lerBP(m1),  '--o', 'Color', col, 'LineWidth', 2.0, 'MarkerSize', 9, ...
                  'MarkerFaceColor', 'w', 'DisplayName', [blab{b + 1} ', BP only']);
        h2 = plot(pr(m2), lerOSD(m2), '-s',  'Color', col, 'LineWidth', 2.4, 'MarkerSize', 9, ...
                  'MarkerFaceColor', col, 'DisplayName', [blab{b + 1} ', BP + OSD-0']);
        hl = [hl h1 h2]; %#ok<AGROW>
    end
    set(ax1, 'XScale', 'log', 'YScale', 'log', 'XTick', allpr, 'XTickLabel', compose('%.3g', allpr), ...
             'XMinorTick', 'off');
    xlim(ax1, xl);  ylim(ax1, yl);
    grid(ax1, 'on');  box(ax1, 'on');
    ylabel(ax1, 'Logical error rate');
    xlabel(ax1, 'Depolarizing probability p_d');
    title(ax1, names{ci});
    set(ax1, 'FontSize', fs);
    if ~isempty(hl), legend(ax1, hl, 'Location', 'southeast', 'FontSize', fs - 2); end

    %% ---- bottom: OSD invocations ----
    ax2 = nexttile(2 + ci);  hold(ax2, 'on');
    hb = gobjects(0);
    for b = 0:1
        S = sortrows(T(strcmp(T.Code, codes{ci}) & T.Bust == b, :), 'pr');
        if isempty(S), continue; end
        col  = bcol{b + 1};
        [~, ix] = ismember(S.pr, allpr);
        xb   = ix(:) + (b - 0.5) * 0.4;               % two bars per p_d: random | burst
        nInv = S.inv;   nCor = S.corr;
        invp = nInv;  invp(invp == 0) = NaN;          % zeros cannot be drawn on a log axis
        corp = nCor;  corp(corp == 0) = NaN;
        hb1 = bar(ax2, xb, invp, 0.36, 'FaceColor', 0.5 * col + 0.5, 'EdgeColor', col, ...
                  'BaseValue', 0.5, 'DisplayName', [blab{b + 1} ': invoked']);
        hb2 = bar(ax2, xb, corp, 0.16, 'FaceColor', col, 'EdgeColor', 'none', ...
                  'BaseValue', 0.5, 'DisplayName', [blab{b + 1} ': corrected']);
        hb = [hb hb1 hb2]; %#ok<AGROW>
        for k = 1:numel(xb)    % label: invoked count / simulated frames
            text(ax2, xb(k), max(nInv(k), 0.7) * 1.2, sprintf('%d/%d', nInv(k), S.frames(k)), ...
                 'Rotation', 90, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
                 'FontSize', fs - 3, 'FontWeight', 'bold', 'Color', col * 0.4);
        end
    end
    set(ax2, 'YScale', 'log', 'XTick', 1:numel(allpr), 'XTickLabel', compose('%.3g', allpr), ...
             'YTick', 10.^(0:ceil(log10(ymaxN))));
    xlim(ax2, [0.4, numel(allpr) + 0.6]);
    ylim(ax2, [0.5, ymaxN * 200]);                      % headroom: bar labels and the two-row legend
    grid(ax2, 'on');  box(ax2, 'on');
    ylabel(ax2, 'Frames with OSD invoked');
    xlabel(ax2, 'Depolarizing probability p_d');
    set(ax2, 'FontSize', fs);
    if ~isempty(hb), legend(ax2, hb, 'Location', 'north', 'FontSize', fs, 'NumColumns', 2); end
end

exportgraphics(gcf, sprintf('%s.png', outprefix), 'Resolution', 300);
savefig(gcf, sprintf('%s.fig', outprefix));
