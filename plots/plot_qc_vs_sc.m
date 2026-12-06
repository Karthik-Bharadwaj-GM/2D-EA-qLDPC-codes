%% Logical error rate of the QC code (p=24) and the SC code (p=12), n = 5184, rate >= 1/3
%  QC: QBLNMS + OSD-0.   SC: sliding-window QBLNMS + OSD-0.
%  Each curve is entered as rows [p_d, frames, log_err] from the simulation logs; LER = log_err / frames.
%  Add rows (or change values) when new points are available, then re-run.
clc; clear all; close all

p_qc = 24;
p_sc = 12;

%   p_d     frames   log_err
QC_random = [
  0.010   10000     25;
  0.020   10000    217;
  0.030    1000     96;
  0.040    1000    218;
  0.050    1000    489;
  0.060    1000    770;
  0.070     100     94;
  0.080     100    100;
  0.090     100    100;
  0.100     100    100;
];

QC_burst = [
  0.010   10000     50;
  0.020   10000    435;
  0.030    1000    166;
  0.040    1000    382;
  0.050    1000    711;
  0.060    1000    934;
  0.070     100    100;
  0.080     100    100;
  0.090     100    100;
  0.100     100    100;
];

SC_random = [
  0.020  100000      2;
  0.030   10000      3;
  0.040    1000      2;
  0.050    1000      7;
  0.060    1000     25;
  0.070    1000     85;
  0.080     100     49;
  0.090     100     97;
  0.100     100    100;
];

SC_burst = [
  0.010  100000      1;
  0.020  100000     19;
  0.030   10000     11;
  0.040    1000      4;
  0.050    1000     10;
  0.060    1000     40;
  0.070    1000    137;
  0.080     100     72;
  0.090     100     99;
  0.100     100    100;
];

curves = {QC_random, QC_burst, SC_random, SC_burst};

legend_labels = { ...
    sprintf('QC-QLDPC (p=%d) with random errors (QBLNMS + OSD-0 decoder)', p_qc), ...
    sprintf('QC-QLDPC (p=%d) with random and %dx%d 2D burst error (QBLNMS + OSD-0 decoder)', p_qc, p_qc, p_qc), ...
    sprintf('SC-QLDPC (p=%d) with random errors (SW + OSD-0 decoder)', p_sc), ...
    sprintf('SC-QLDPC (p=%d) with random and %dx%d 2D burst error (SW + OSD-0 decoder)', p_sc, p_sc, p_sc), ...
    };
line_styles = {'-o', '--s', '-o', '--s'};
colors = [
    0.00 0.00 1.00;
    0.00 0.00 1.00;
    0.44 0.26 0.08;
    0.44 0.26 0.08
    ];

fs = 18;                                   % base font size (ticks); labels and title are larger

figure('Position', [100 100 1400 950], 'Color', 'w');
hold on;
for k = 1:4
    D   = curves{k};
    ler = D(:, 3) ./ D(:, 2);
    loglog(D(:, 1), ler, line_styles{k}, ...
        'Color', colors(k, :), ...
        'LineWidth', 2.5, ...
        'MarkerSize', 10, ...
        'DisplayName', legend_labels{k});
end
hold off;
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', fs, 'LineWidth', 1.2);
grid on;
legend('show', 'Location', 'southeast', 'FontSize', fs - 4);
title('Logical error rate vs. Depolarizing noise probability', 'FontSize', fs + 2);
xlabel('Depolarizing noise probability p_d', 'FontSize', fs + 2);
ylabel('Logical error rate (LER)', 'FontSize', fs + 2);

savefig(gcf, 'p24qc_p12sc_n5184_rt0pt33_compare.fig');
exportgraphics(gcf, 'p24qc_p12sc_n5184_rt0pt33_compare.png', 'Resolution', 300);
