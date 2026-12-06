%% Logical error rate of the girth-6 and girth-8 QC codes (p=29, n=5046, rate >= 1/3)
%  Both codes use QBLNMS + OSD-0. Curves are entered by hand from the simulation logs.
clc; clear all; close all

pr = [0.001:0.002:0.01 0.01 0.02 0.03 0.05 0.07 0.1];    % depolarizing probabilities (one per column of all_results)
p_qc = 29;

all_results = zeros(4,11);

all_results(1,:) = [6.7e-3 4.7e-2 1.14e-1 2.16e-1 3.7e-1 4.3e-1 8.9e-1 9.8e-1 1 1 1]; % girth 6, random errors
all_results(2,:) = [2.77e-2 1.07e-1 2.29e-1 3.91e-1 5.44e-1 6.18e-1 9.6e-1 1 1 1 1]; % girth 6, random + burst
all_results(3,:) = [3.3e-3 2.6e-2 6.1e-2 1.44e-1 2.48e-1 2.86e-1 7.3e-1 9.5e-1 1 1 1]; % girth 8, random errors
all_results(4,:) = [4.2e-3 3.7e-2 8.5e-2 1.97e-1 2.98e-1 3.5e-1 8.5e-1 9.7e-1 1 1 1]; % girth 8, random + burst

legend_labels = { ...
    sprintf('QC-QLDPC (girth=6) (p=%d) with random errors (QBLNMS + OSD-0 decoder)', p_qc), ...
    sprintf('QC-QLDPC (girth=6) (p=%d) with random and %dx%d 2D burst error (QBLNMS + OSD-0 decoder)', p_qc, p_qc, p_qc), ...
    sprintf('QC-QLDPC (girth=8) (p=%d) with random errors (QBLNMS + OSD-0 decoder)', p_qc), ...
    sprintf('QC-QLDPC (girth=8) (p=%d) with random and %dx%d 2D burst error (QBLNMS + OSD-0 decoder)', p_qc, p_qc, p_qc), ...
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
    loglog(pr, all_results(k,:), line_styles{k}, ...
        'Color', colors(k,:), ...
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

savefig(gcf, 'p29g6_p29g8_n5046_rt0pt33_compare.fig');
exportgraphics(gcf, 'p29g6_p29g8_n5046_rt0pt33_compare.png', 'Resolution', 300);
