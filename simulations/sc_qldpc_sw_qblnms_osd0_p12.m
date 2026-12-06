%% SC-QLDPC (p=12, L=4, n=5184): sliding-window QBLNMS + OSD-0
%% under random and random + 2-D burst errors.
% Crash-safe: every chunk of frames is checkpointed; re-run the script to resume.
% Requires construct_H_qc_comp_two.m and flatten_H_sc.m on the MATLAB path.

clc
clear all
warning off

diary('cwo_p12_sw_multilap_osd0.txt');      % appends on restart
diary on;
fprintf('Script started at: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));

n_workers = 24;
delete(gcp('nocreate'));
parpool('local', n_workers);

%% ============ Code parameters ============
% Note: w1xp and w2xp count single p x p x p tensor blocks along k (p rows each) in H_x and H_z.
% In the paper, w1 and w2 count block layers of p such blocks, so w1xp = w1*p and w2xp = w2*p.
% (w1 = w1xp/p and w2 = w2xp/p in the paper; here w1 = w2 = 3.)
p = 12;  c = 3;  b = 3;  h = 72;  w1xp = 36;  w2xp = 36;

%% ============ Decoder parameters ============
blk_size    = p;
alpha_start = 1.0;  alpha_end = 0.625;
beta_start  = 0.7;  beta_end  = 0.98;
L = 4;  m_s = 1;  W = 2;          % number of blocks, memory, window width (W + m_s <= L)
max_window_iter = 25;             % maximum iterations per window
n_laps       = 4;                 % maximum number of laps
min_win_iter = 1;                 % minimum iterations before a window may exit early
osd_w      = 0;
osd_lambda = [];

%% ============ Simulation parameters ============
max_err     = [1e4, 1e4, 1e3, 1e3, 1e3, 1e3, 1e3, 1e2, 1e2, 1e2];
max_err_cap = 1e6;                 % cap of the automatic 10x frame escalation
pr          = 0.01:0.01:0.1;
pr_list     = 10:-1:1;             % indices into pr to simulate
meu         = 0.5;
chunk_size  = 1000;                % frames per checkpoint
pool_restart_every = 20;           % restart the pool every this many chunks (inf = never)
tag         = sprintf('sw_W%d_lap%d_osd%d', W, n_laps, osd_w);

%% ============ Build code ============
H     = construct_H_sc_comp_two(p, c, b, h, w1xp, w2xp);
H_css = flatten_H_sc(H, p);
clear H

C = size(H_css, 2) / 2;
assert(C == 4*c*b*p^2, 'Expected C = %d, got %d.', 4*c*b*p^2, C);
N  = C;
R  = size(H_css, 1);
Rx = 4*w1xp*p;
H_x = H_css(1:Rx, 1:C);
H_z = H_css(Rx+1:R, C+1:2*C);

nb_per_block   = c*b*p^2;
mb_per_block_x = w1xp*p;
mb_per_block_z = w2xp*p;

H_quat   = H_css(:, 1:C) + 2 * H_css(:, C+1:2*C);
RowNeigh = cell(R, 1);
for ii = 1:R
    RowNeigh{ii} = find(H_quat(ii, :));
end

fprintf('Computing GF(2) row reduction of H_css ...\n');
t_rref = tic;
[Rref, piv] = gf2_rref(full(H_css));
Rref = double(Rref);
fprintf('GF(2) rref done: rank = %d, %.1f s\n', size(Rref,1), toc(t_rref));

W_cw = 4*c*p;
D_cw = b*p;

sc = parallel.pool.Constant(RandStream('Threefry', 'Seed', 0));

%% ============ Result storage ============
all_results = zeros(2, length(pr));
frames_all  = zeros(2, length(pr));
cnt_all     = zeros(2, length(pr), 6);   % [bp_logical osd_logical osd_rescued synfail osd_invoked decoded]
res_file    = sprintf('res_p%d_%s.mat', p, tag);

n_tasks     = 2 * numel(pr_list);
tasks_done  = 0;
chunks_done = 0;

%% ============ Tasks: for each pr, no burst then burst ============
for i = pr_list
    for Bust_req = 0:1
        prv      = pr(i);
        ckpt     = sprintf('ckpt_Bust%d_pr%.3f_p%d_%s.mat', Bust_req, prv, p, tag);
        ckpt_tmp = [ckpt '.tmp'];

        % ---- load checkpoint if present ----
        if isfile(ckpt)
            S_ck = load(ckpt);
            n_done = S_ck.n_done;  n_target = S_ck.n_target;  log_err = S_ck.log_err;
            cnt_bp_logical = S_ck.cnt_bp_logical;  cnt_osd_logical = S_ck.cnt_osd_logical;
            cnt_osd_rescued = S_ck.cnt_osd_rescued; cnt_synfail = S_ck.cnt_synfail;
            cnt_osd_invoked = S_ck.cnt_osd_invoked; cnt_decoded = S_ck.cnt_decoded;
            finished = S_ck.finished;
            fprintf('Task Bust_req=%d pr=%.3f: RESUMING (n_done=%d, n_target=%d, log_err=%d, finished=%d)\n', ...
                    Bust_req, prv, n_done, n_target, log_err, finished);
        else
            if i == 1
                if Bust_req == 1, n_target = 1e5; else, n_target = 1e6; end
            else
                n_target = max_err(i);
            end
            n_done = 0;  finished = false;  log_err = 0;
            cnt_bp_logical = 0; cnt_osd_logical = 0; cnt_osd_rescued = 0; cnt_synfail = 0;
            cnt_osd_invoked = 0; cnt_decoded = 0;
            fprintf('Task Bust_req=%d pr=%.3f: starting, target %d frames | at: %s\n', ...
                    Bust_req, prv, n_target, datestr(now, 'yyyy-mm-dd HH:MM:SS'));
        end

        t_start = tic;
        n_start = n_done;

        % ---- chunked simulation with checkpoints ----
        while ~finished
            if n_done >= n_target
                if log_err > 0 || n_target >= max_err_cap
                    finished = true;
                else
                    n_target = min(n_target * 10, max_err_cap);
                    fprintf('  pr=%.3f burst=%d: log_err = 0 after %d frames -> extending to %d frames | at: %s\n', ...
                            prv, Bust_req, n_done, n_target, datestr(now, 'yyyy-mm-dd HH:MM:SS'));
                end
            else
                j_first = n_done + 1;
                j_last  = min(n_done + chunk_size, n_target);
                ck_log = 0; ck_bpl = 0; ck_osdl = 0; ck_resc = 0; ck_syn = 0; ck_inv = 0; ck_dec = 0;

                parfor j = j_first:j_last
                    warning off
                    stream = sc.Value;
                    stream.Substream = j;
                    RandStream.setGlobalStream(stream);

                    Err    = randsrc(1, N, [0 1 2 3; 1-prv prv/3 prv/3 prv/3]);
                    e_true = [floor(Err/2), mod(Err, 2)];

                    if Bust_req == 1
                        col_start  = randi([1, W_cw - p + 1]);
                        page_start = randi([1, D_cw - p + 1]);
                        vals  = generate_2d_burst_mesh(prv, meu, p) - 1;
                        bitsX = floor(vals/2);
                        bitsZ = mod(vals, 2);
                        burstX = zeros(1, W_cw, D_cw);
                        burstZ = zeros(1, W_cw, D_cw);
                        burstX(1, col_start:col_start+p-1, page_start:page_start+p-1) = bitsX;
                        burstZ(1, col_start:col_start+p-1, page_start:page_start+p-1) = bitsZ;
                        Burst  = [flatten_H_sc(burstX, p), flatten_H_sc(burstZ, p)];
                        e_true = mod(Burst + e_true, 2);
                    end

                    Syn_x = mod(H_x * e_true(1:N)', 2)';
                    Syn_z = mod(H_z * e_true(N+1:2*N)', 2)';
                    if ~any(Syn_x) && ~any(Syn_z)
                        continue
                    end
                    S = [Syn_x Syn_z];

                    [E, ~, stage] = decode_H_sc(H_css, prv, S, max_window_iter, blk_size, ...
                        alpha_start, alpha_end, beta_start, beta_end, ...
                        L, mb_per_block_x, mb_per_block_z, nb_per_block, m_s, W, ...
                        H_quat, RowNeigh, osd_w, osd_lambda, n_laps, min_win_iter);

                    ck_dec = ck_dec + 1;
                    if stage >= 1, ck_inv = ck_inv + 1; end

                    stab = mod(e_true + [E(N+1:2*N) E(1:N)], 2);
                    if any(mod(H_css * stab', 2))
                        ck_log = ck_log + 1;  ck_syn = ck_syn + 1;
                    else
                        y_vec = [stab(N+1:2*N) stab(1:N)];
                        resid = mod(y_vec + y_vec(piv) * Rref, 2);
                        if any(resid)
                            ck_log = ck_log + 1;
                            if stage == 0, ck_bpl = ck_bpl + 1;
                            else,          ck_osdl = ck_osdl + 1; end
                        elseif stage == 2
                            ck_resc = ck_resc + 1;
                        end
                    end
                end % parfor

                n_done          = j_last;
                log_err         = log_err + ck_log;
                cnt_bp_logical  = cnt_bp_logical  + ck_bpl;
                cnt_osd_logical = cnt_osd_logical + ck_osdl;
                cnt_osd_rescued = cnt_osd_rescued + ck_resc;
                cnt_synfail     = cnt_synfail     + ck_syn;
                cnt_osd_invoked = cnt_osd_invoked + ck_inv;
                cnt_decoded     = cnt_decoded     + ck_dec;

                save(ckpt_tmp, 'n_done', 'n_target', 'log_err', 'cnt_bp_logical', 'cnt_osd_logical', ...
                     'cnt_osd_rescued', 'cnt_synfail', 'cnt_osd_invoked', 'cnt_decoded', 'finished');
                movefile(ckpt_tmp, ckpt, 'f');

                % progress and estimated finish time of this task
                elapsed   = toc(t_start);
                rate      = (n_done - n_start) / max(elapsed, 1e-9);
                eta_sec   = max(n_target - n_done, 0) / max(rate, 1e-9);
                fprintf(['  [burst=%d pr=%.3f | task %d/%d | %5.1f%%] %d/%d frames | log_err=%d BPfail=%d ' ...
                         'OSDcorr=%d OSDfail=%d BPwrong=%d | %.2f fr/s | elapsed %s | ETA %s (~%s)\n'], ...
                        Bust_req, prv, tasks_done+1, n_tasks, 100*n_done/n_target, n_done, n_target, ...
                        log_err, cnt_osd_invoked, cnt_osd_rescued, cnt_osd_logical, cnt_bp_logical, ...
                        rate, fmt_dur(elapsed), fmt_dur(eta_sec), ...
                        datestr(now + eta_sec/86400, 'yyyy-mm-dd HH:MM'));

                chunks_done = chunks_done + 1;
                if mod(chunks_done, pool_restart_every) == 0
                    delete(gcp('nocreate'));
                    parpool('local', n_workers);
                    sc = parallel.pool.Constant(RandStream('Threefry', 'Seed', 0));
                end
            end
        end

        % ---- task finished: store, print and save ----
        finished = true;
        save(ckpt, 'n_done', 'n_target', 'log_err', 'cnt_bp_logical', 'cnt_osd_logical', ...
             'cnt_osd_rescued', 'cnt_synfail', 'cnt_osd_invoked', 'cnt_decoded', 'finished');

        all_results(Bust_req+1, i) = log_err / n_done;
        frames_all(Bust_req+1, i)  = n_done;
        cnt_all(Bust_req+1, i, :)  = [cnt_bp_logical, cnt_osd_logical, cnt_osd_rescued, ...
                                      cnt_synfail, cnt_osd_invoked, cnt_decoded];
        tasks_done = tasks_done + 1;

        fprintf('Bust_req=%d, pr=%.3f done: log_err=%d / %d frames, LER=%.6e | at: %s\n', ...
                Bust_req, prv, log_err, n_done, log_err/n_done, datestr(now, 'yyyy-mm-dd HH:MM:SS'));
        fprintf(['  OSD STATS: BP failed (OSD invoked)=%d (%.3f%%) | OSD corrected=%d | OSD failed=%d | ' ...
                 'BP converged-wrong=%d | syndrome fail=%d | decoded=%d\n'], ...
                cnt_osd_invoked, 100*cnt_osd_invoked/n_done, cnt_osd_rescued, cnt_osd_logical, ...
                cnt_bp_logical, cnt_synfail, cnt_decoded);
        fprintf('  tasks finished: %d / %d\n', tasks_done, n_tasks);

        save(res_file, 'all_results', 'cnt_all', 'frames_all', 'pr', 'pr_list', ...
             'W', 'm_s', 'n_laps', 'min_win_iter', 'max_window_iter');
    end
end

%% ============ Plot ============
figure;
legend_labels = { ...
    sprintf('SC-QLDPC (p=%d) with random errors (SW W=%d, %d laps + OSD-%d)', p, W, n_laps, osd_w), ...
    sprintf('SC-QLDPC (p=%d) with random and %dx%d 2D burst error (SW W=%d, %d laps + OSD-%d)', p, p, p, W, n_laps, osd_w)};
line_styles = {'-o', '--s'};
colors = [0 0 1; 1 0 0];
hold on;
for k = 1:2
    idx = all_results(k,:) > 0;
    loglog(pr(idx), all_results(k,idx), line_styles{k}, 'Color', colors(k,:), ...
        'LineWidth', 1.5, 'DisplayName', legend_labels{k});
end
hold off;
set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;
legend('show', 'Location', 'best');
title('Logical error rate vs. Depolarizing noise probability');
xlabel('Depolarizing noise probability p_d');
ylabel('Logical error rate (LER)');
savefig(gcf, sprintf('p%d_%s.fig', p, tag));
exportgraphics(gcf, sprintf('p%d_%s.png', p, tag), 'Resolution', 300);
close(gcf);

fprintf('Simulation finished at: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
diary off;


%% ============ Code construction (SC) ============
function H = construct_H_sc_comp_two(p, c, b, h, w1xp, w2xp)
% Spatially-coupled tensor built from the QC bases H_x, H_z, split by a
% staircase cell mask into (H0,H1) and (G0,G1), coupled over 4 positions.
% w1xp = w1*p and w2xp = w2*p in the paper's notation (single k-blocks here, layers of p blocks there).
% Constraints: w1xp+w2xp<=h; w1xp,w2xp multiples of p with w1xp/p, w2xp/p >= 2; c,b >= w1xp/p, w2xp/p.
    if w1xp < 1 || w2xp < 1 || w1xp + w2xp > h
        error('Need w1xp,w2xp >= 1 and w1xp+w2xp <= h.');
    end
    if mod(w1xp, p) ~= 0 || mod(w2xp, p) ~= 0
        error('w1xp and w2xp must be multiples of p.');
    end
    Lw1 = w1xp / p;  Lw2 = w2xp / p;
    if Lw1 < 2 || Lw2 < 2
        error('w1xp/p and w2xp/p must each be >= 2.');
    end
    if min(floor(c/Lw1), floor(c/Lw2)) < 1 || min(floor(b/Lw1), floor(b/Lw2)) < 1
        error('Need c >= Lw and b >= Lw, else H0/G0 is all-zero.');
    end

    n_sc = 4*c*p*b*p;
    k_sc = n_sc - 4*(w1xp + w2xp)*p;
    fprintf('SC code: p=%d c=%d b=%d h=%d w1xp=%d w2xp=%d, n=%d, k>=%d, rate>=%.6f\n', ...
            p, c, b, h, w1xp, w2xp, n_sc, k_sc, k_sc/n_sc);

    [~, ~, H_x, H_z] = construct_H_qc_comp_two(p, c, b, h, w1xp, w2xp);
    [H0, H1] = split_by_condition(H_x, p, c, b, w1xp);
    [G0, G1] = split_by_condition(H_z, p, c, b, w2xp);

    n_row_H = w1xp*p;  n_row_G = w2xp*p;  n_col = c*p;  n_page = b*p;
    ZH = zeros(n_row_H, n_col, n_page);
    ZG = zeros(n_row_G, n_col, n_page);

    grid = {H0, ZH, ZH, H1, ZH, ZH, ZH, ZH;
            H1, H0, ZH, ZH, ZH, ZH, ZH, ZH;
            ZH, H1, H0, ZH, ZH, ZH, ZH, ZH;
            ZH, ZH, H1, H0, ZH, ZH, ZH, ZH;
            ZG, ZG, ZG, ZG, G0, ZG, ZG, G1;
            ZG, ZG, ZG, ZG, G1, G0, ZG, ZG;
            ZG, ZG, ZG, ZG, ZG, G1, G0, ZG;
            ZG, ZG, ZG, ZG, ZG, ZG, G1, G0};

    H = zeros(4*n_row_H + 4*n_row_G, 8*n_col, n_page);
    r_off = 0;
    for br = 1:8
        if br <= 4, nr = n_row_H; else, nr = n_row_G; end
        for bc = 1:8
            H(r_off + (1:nr), (bc-1)*n_col + (1:n_col), :) = grid{br, bc};
        end
        r_off = r_off + nr;
    end
end

function [B0, B1] = split_by_condition(Base, p, c, b, wxp)
    B0 = Base;  B1 = Base;
    for rc = 0:wxp-1
        for cc = 0:c-1
            for pc = 0:b-1
                [i, j, k] = matlab2user_idx(rc+1, cc+1, pc+1, wxp);
                r_idx = rc*p + (1:p);
                c_idx = cc*p + (1:p);
                d_idx = pc*p + (1:p);
                if staircase_condition(i, j, k, p, c, b, wxp) == 1
                    B0(r_idx, c_idx, d_idx) = 0;
                else
                    B1(r_idx, c_idx, d_idx) = 0;
                end
            end
        end
    end
end

function cnd = staircase_condition(i, j, k, p, ncol, npage, wxp)
% 0 = keep in H0/G0, 1 = zero there (belongs to H1/G1).
    Lw      = wxp / p;
    m0      = floor(k / p);
    bound_i = (Lw - m0) * floor(ncol  / Lw) - 1;
    bound_j = (Lw - m0) * floor(npage / Lw) - 1;
    cnd = double(~(i <= bound_i && j <= bound_j));
end

function [i, j, k] = matlab2user_idx(row, col, page, N_up)
    i = col - 1;
    j = page - 1;
    k = N_up - row;
end

function [A, piv] = gf2_rref(A)
    A = logical(mod(A,2)); [m,n] = size(A); piv = []; r = 1;
    for col = 1:n
        k = find(A(r:m,col),1); if isempty(k), continue; end
        k = k + r - 1;
        A([r k],:) = A([k r],:);
        rows = find(A(:,col)); rows(rows==r) = [];
        A(rows,:) = xor(A(rows,:), A(r,:));
        piv(end+1) = col; r = r + 1;
        if r > m, break; end
    end
    A = A(1:r-1,:);
end

%% ============ 2-D causal Markov mesh burst ============
function burst_states = generate_2d_burst_mesh(p_err, eta, p)
% p x p causal 2-D Markov mesh of Pauli states (1..4 = I,X,Y,Z), raster order.
    marg = [1 - p_err, p_err/3, p_err/3, p_err/3];
    burst_states = zeros(p, p);
    for i = 1:p
        for j = 1:p
            if i == 1 && j == 1
                dist = marg;
            elseif i == 1
                dist = one_parent_dist(marg, eta, burst_states(i, j-1));
            elseif j == 1
                dist = one_parent_dist(marg, eta, burst_states(i-1, j));
            else
                dist = two_parent_dist(marg, eta, burst_states(i-1, j), burst_states(i, j-1));
            end
            burst_states(i, j) = find(rand <= cumsum(dist), 1, 'first');
        end
    end
end

function dist = one_parent_dist(marg, eta, s)
    dist = (1 - eta) * marg;
    dist(s) = dist(s) + eta;
end

function dist = two_parent_dist(marg, eta, s_up, s_left)
    dist = (1 - eta) * marg;
    dist(s_up)   = dist(s_up)   + eta/2;
    dist(s_left) = dist(s_left) + eta/2;
end

%% ============ Sliding-window BLNMS + global OSD ============
function [Err_b, flag, stage] = decode_H_sc(H_css, p_err, S, max_window_iter, blk_size, ...
                                alpha_start, alpha_end, beta_start, beta_end, ...
                                L, mb_per_block_x, mb_per_block_z, nb_per_block, m_s, W, ...
                                H_quat, RowNeigh, osd_w, osd_lambda, n_laps, min_win_iter)
% Up to n_laps circular laps of L windows; Lambda/meu/neu/ell persist across
% laps. After each lap the full syndrome is checked and decoding stops as soon
% as it is met. min_win_iter: a window may exit early on its local syndrome
% only after this many iterations. If the final global syndrome is unmet, OSD
% runs on the full system.  stage: 0 = BP converged (or OSD off), 1 = OSD
% failed, 2 = OSD succeeded.
    assert(W >= 1 && W <= L && m_s >= 0 && W + m_s <= L, 'Require 1<=W<=L and W+m_s<=L.');
    [R, C_full] = size(H_css);
    C = C_full / 2;
    assert(R == L*(mb_per_block_x + mb_per_block_z), 'Row count mismatch.');
    assert(C == L*nb_per_block, 'Column count mismatch.');
    if nargin < 20 || isempty(n_laps),       n_laps = 1;       end
    if nargin < 21 || isempty(min_win_iter), min_win_iter = 1; end

    H = H_quat;

    gamma = log(p_err / (3 - 3 * p_err));
    Lb    = [0, gamma, gamma, gamma];
    llr_v = max_exp(0, gamma) - max_exp(gamma, gamma);

    neu = inf(R, C);
    for i = 1:R, neu(i, RowNeigh{i}) = llr_v; end
    meu    = zeros(R, C, 4);
    Lambda = zeros(C, 4);

    ell      = zeros(1, C);    % hard-decision persistence, for OSD ordering
    Err_prev = zeros(1, C);

    Hz_offset = L * mb_per_block_x;
    WinNeigh  = cell(R, 1);
    in_win    = false(1, C);

    for lap = 1:n_laps
        for pw = 1:L
            row_blocks = mod((pw:pw+W-1) - 1, L) + 1;
            col_blocks = mod((pw-m_s:pw+W-1) - 1, L) + 1;
            win_rows = [wrapped_indices(row_blocks, mb_per_block_x, 0), ...
                        wrapped_indices(row_blocks, mb_per_block_z, Hz_offset)];
            win_cols = wrapped_indices(col_blocks, nb_per_block, 0);

            % neighbour lists restricted to window columns, once per window
            in_win(:) = false;
            in_win(win_cols) = true;
            for r = win_rows
                nbr = RowNeigh{r};
                WinNeigh{r} = nbr(in_win(nbr));
            end

            H_win_css = H_css(win_rows, [win_cols, win_cols + C]);
            S_win     = S(win_rows);
            num_blocks_win = ceil(length(win_rows) / blk_size);

            for win_iter = 1:max_window_iter
                block_perm = randperm(num_blocks_win);

                for bb = 1:num_blocks_win
                    idx_start  = (block_perm(bb)-1)*blk_size + 1;
                    idx_end    = min(block_perm(bb)*blk_size, length(win_rows));
                    block_rows = win_rows(idx_start:idx_end);
                    nb = length(block_rows);

                    % syndrome-driven alpha/beta
                    unsat = 0;
                    for idx = 1:nb
                        i = block_rows(idx);
                        Neigh_Chk = WinNeigh{i};
                        if isempty(Neigh_Chk), continue; end
                        neu_signs = zeros(1, length(Neigh_Chk));
                        for j = 1:length(Neigh_Chk)
                            vn = Neigh_Chk(j);
                            ex = Lb + Lambda(vn, :) - reshape(meu(i, vn, :), 1, 4);
                            neu_signs(j) = sign(var_to_chk(ex, H(i, vn)));
                        end
                        if (-1)^(S(i)) * prod(neu_signs) < 0, unsat = unsat + 1; end
                    end
                    sat_ratio = unsat / nb;
                    alpha = alpha_end + (alpha_start - alpha_end) * sat_ratio;
                    beta  = beta_end  - (beta_end   - beta_start) * sat_ratio;

                    Lambda_snap  = Lambda;
                    delta_Lambda = zeros(C, 4);
                    new_meu_blk  = meu(block_rows, :, :);

                    % refresh neu from the snapshot
                    for idx = 1:nb
                        i = block_rows(idx);
                        Neigh_Chk = WinNeigh{i};
                        for j = 1:length(Neigh_Chk)
                            vn = Neigh_Chk(j);
                            ex = Lb + Lambda_snap(vn, :) - reshape(meu(i, vn, :), 1, 4);
                            neu(i, vn) = var_to_chk(ex, H(i, vn));
                        end
                    end

                    % normalized min-sum + damped meu update
                    for idx = 1:nb
                        i = block_rows(idx);
                        Neigh_Chk = WinNeigh{i};
                        nc = length(Neigh_Chk);
                        if nc == 0, continue; end
                        neu_chk = neu(i, Neigh_Chk);

                        for j = 1:nc
                            vn = Neigh_Chk(j);
                            abs_neu    = abs(neu_chk);
                            abs_neu(j) = inf;
                            min1  = min(abs_neu);
                            abs_neu(find(abs_neu == min1, 1)) = inf;
                            min2  = min(abs_neu);

                            sign_prod = (-1)^(S(i)) * prod(sign(neu_chk([1:j-1, j+1:end])));
                            if min1 == 0
                                x = sign_prod;
                            elseif abs(neu_chk(j)) == min1
                                x = sign_prod * min2;
                            else
                                x = sign_prod * min1;
                            end
                            x = alpha * x;

                            if H(i, vn) == 1
                                new_meu = [0,  0, -x, -x];
                            elseif H(i, vn) == 2
                                new_meu = [0, -x,  0, -x];
                            else
                                new_meu = [0, -x, -x,  0];
                            end

                            old_meu  = reshape(meu(i, vn, :), 1, 4);
                            meu_damp = beta * new_meu + (1 - beta) * old_meu;
                            new_meu_blk(idx, vn, :) = meu_damp;
                            delta_Lambda(vn, :) = delta_Lambda(vn, :) - old_meu + meu_damp;
                        end
                    end

                    Lambda = Lambda + delta_Lambda;
                    meu(block_rows, :, :) = new_meu_blk;
                end

                % hard decision on window columns, persistence update, local syndrome check
                [~, Err_win] = max(Lb + Lambda(win_cols, :), [], 2);   % 1..4 = I,X,Z,Y
                Err_win = Err_win.';
                X_win = double((Err_win == 2) | (Err_win == 4));
                Z_win = double((Err_win == 3) | (Err_win == 4));

                same  = (Err_win == Err_prev(win_cols));
                ell_w = ell(win_cols);
                ell_w(same)  = ell_w(same) + 1;
                ell_w(~same) = 0;
                ell(win_cols)      = ell_w;
                Err_prev(win_cols) = Err_win;

                if win_iter >= min_win_iter && all(S_win(:) == mod(H_win_css * [Z_win, X_win]', 2)), break; end
            end
        end

        % stop laps as soon as the full (global) syndrome is satisfied
        [~, Err_g] = max(Lb + Lambda, [], 2);
        Err_g = Err_g.';
        Eb_g  = double([(Err_g == 2) | (Err_g == 4), (Err_g == 3) | (Err_g == 4)]);
        if all(S(:) == mod(H_css * [Eb_g(C+1:2*C), Eb_g(1:C)]', 2)), break; end
    end

    % final global decision and full syndrome check
    [~, Err] = max(Lb + Lambda, [], 2);
    Err = Err.';
    Err_b = double([(Err == 2) | (Err == 4), (Err == 3) | (Err == 4)]);   % [X | Z]
    flag  = all(S(:) == mod(H_css * [Err_b(C+1:2*C), Err_b(1:C)]', 2));
    stage = 0;
    if flag || isempty(osd_w), return; end

    % global OSD, accepted only if it reproduces the syndrome
    stage = 1;
    [Err_b_osd, osd_ok] = osd4_decode(H_css, S, Err_b, Lambda + Lb, ell, osd_w, osd_lambda);
    if osd_ok, Err_b = Err_b_osd; flag = true; stage = 2; end
end

function val = var_to_chk(ex, Hval)
% Variable-to-check LLR for check element type Hval (1=X, 2=Z, 3=Y).
    if Hval == 1
        val = max_exp(ex(1), ex(2)) - max_exp(ex(3), ex(4));
    elseif Hval == 2
        val = max_exp(ex(1), ex(3)) - max_exp(ex(2), ex(4));
    else
        val = max_exp(ex(1), ex(4)) - max_exp(ex(2), ex(3));
    end
end

function idx = wrapped_indices(block_list, block_size, row_offset)
    idx = [];
    for blk = block_list
        idx = [idx, row_offset + (blk-1)*block_size + (1:block_size)]; %#ok<AGROW>
    end
end

function A = max_exp(a, b)
    A = max(a, b) + log(1 + exp(-abs(a - b)));
end

%% ============ OSD ============
function [Err_b_out, success] = osd4_decode(H_css, S, Err_b_bp, Q, ell, w, lambda)
% OSD-w on the quaternary BP output. Q: C x 4 soft vector [I,X,Z,Y];
% ell: persistence counts. Least-reliable bits are preferred as pivots.
    [R, C2] = size(H_css);
    C = C2 / 2;
    S = S(:);

    Qp = exp(Q - max(Q, [], 2));
    Qp = Qp ./ sum(Qp, 2);                              % columns: I,X,Z,Y
    phiX = max(Qp(:,2) + Qp(:,4), Qp(:,1) + Qp(:,3));
    phiZ = max(Qp(:,3) + Qp(:,4), Qp(:,1) + Qp(:,2));

    relKey = [ell(:), phiX(:); ell(:), phiZ(:)];
    [~, order] = sortrows(relKey, [1 2]);

    M     = [H_css(:, C+1:2*C), H_css(:, 1:C)];
    Mperm = mod(M(:, order), 2);
    Eperm0 = Err_b_bp(order);

    Aug = [Mperm, mod(S, 2)];
    rank = 0;
    pivotCols = [];
    for col = 1:2*C
        pr = find(Aug(rank+1:R, col), 1);
        if isempty(pr), continue; end
        pr = pr + rank;
        rank = rank + 1;
        Aug([rank pr], :) = Aug([pr rank], :);
        rows2clear = find(Aug(:, col));
        rows2clear(rows2clear == rank) = [];
        Aug(rows2clear, :) = mod(Aug(rows2clear, :) + Aug(rank, :), 2);
        pivotCols(end+1) = col; %#ok<AGROW>
        if rank == R, break; end
    end
    if isempty(pivotCols)
        success = false; Err_b_out = Err_b_bp; return;
    end

    freeCols = setdiff(1:2*C, pivotCols);
    zp = Aug(1:rank, end);
    A  = Aug(1:rank, freeCols);
    xfree_base = Eperm0(freeCols);

    xpivot_base = mod(zp' + mod(xfree_base * A', 2), 2);
    best = zeros(1, 2*C);
    best(pivotCols) = xpivot_base;
    best(freeCols)  = xfree_base;
    bestW = qubit_weight(best, C);

    nFree = numel(freeCols);
    searchIdx = 1:nFree;
    if ~isempty(lambda) && lambda < nFree, searchIdx = 1:lambda; end

    for k = 1:w
        if nchoosek(numel(searchIdx), k) > 2e6
            warning('osd4_decode: skipping order-%d search (too large); set lambda.', k);
            continue;
        end
        combs = nchoosek(searchIdx, k);
        for ci = 1:size(combs, 1)
            xfree = xfree_base;
            xfree(combs(ci, :)) = 1 - xfree(combs(ci, :));
            cand = zeros(1, 2*C);
            cand(pivotCols) = mod(zp' + mod(xfree * A', 2), 2);
            cand(freeCols)  = xfree;
            wgt = qubit_weight(cand, C);
            if wgt < bestW, bestW = wgt; best = cand; end
        end
    end

    Err_b_out = zeros(1, 2*C);
    Err_b_out(order) = best;
    success = all(S == mod(H_css * [Err_b_out(C+1:2*C), Err_b_out(1:C)]', 2));
end

function wgt = qubit_weight(bitvec, C)
    wgt = sum(bitvec(1:C) | bitvec(C+1:2*C));
end

function s = fmt_dur(sec)
% Formats a duration in seconds as d h m s
if ~isfinite(sec), s = 'n/a'; return; end
d = floor(sec/86400);  sec = sec - 86400*d;
hh = floor(sec/3600);  sec = sec - 3600*hh;
mm = floor(sec/60);    ss = floor(sec - 60*mm);
if d > 0
    s = sprintf('%dd %02dh %02dm', d, hh, mm);
elseif hh > 0
    s = sprintf('%dh %02dm %02ds', hh, mm, ss);
else
    s = sprintf('%dm %02ds', mm, ss);
end
end