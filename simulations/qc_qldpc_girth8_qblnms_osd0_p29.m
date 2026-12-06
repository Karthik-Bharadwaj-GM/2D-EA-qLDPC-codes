%% QC-QLDPC, girth 8 (p=29, c=2, b=3, h=116, n=5046): QBLNMS + OSD-0
%% under random and random + 2-D burst errors, with BP/OSD statistics.
% Crash-safe: every chunk of frames is checkpointed; re-run the script to resume.
% Requires flatten_H_sc.m on the MATLAB path.

clc
clear all
warning off

diary('cwo_p29_g8_osd0.txt');
diary on;
fprintf('Simulation started at: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));

%% ============ Code parameters ============
p  = 29;
c  = 2;          % blocks along i
b  = 3;          % blocks along j
h  = 116;        % blocks along k  (h = w*p, w = 4, so p | h)
% Note: w1xp and w2xp count single p x p x p tensor blocks along k (p rows each) in H_x and H_z.
% In the paper, w1 and w2 count block layers of p such blocks, so w1xp = w1*p and w2xp = w2*p.
w1xp = 58;       % k-blocks of H_x  (w1 = w1xp/p in the paper)
w2xp = 58;       % k-blocks of H_z  (w2 = w2xp/p in the paper;  w1xp + w2xp = h)

%% ============ Decoder parameters ============
max_iter    = 100;
blk_size    = p;
alpha_start = 1.0;  alpha_end = 0.625;
beta_start  = 0.7;  beta_end  = 0.98;
osd_w       = 0;       % OSD order
osd_lambda  = [];      % optional cap on free-set search size

%% ============ Simulation / checkpoint parameters ============
max_err     = [1e4, 1e3, 1e3, 1e3, 1e3, 1e3, 1e2, 1e2, 1e2, 1e2, 1e2];   % initial frames per pr point
max_err_cap = 1e6;                 % cap of the automatic 10x frame escalation
pr          = [0.001:0.002:0.01 0.01 0.02 0.03 0.05 0.07 0.1];
meu         = 0.5;                 % burst correlation weight
chunk_size  = 200;                 % frames per checkpoint
n_workers   = [];                  % [] = default pool size
tag = sprintf('p%d_c%d_b%d_h%d_w%d_blnms_osd%d_g8', p, c, b, h, w1xp, osd_w);

if isempty(gcp('nocreate'))
    if isempty(n_workers), parpool; else, parpool('local', n_workers); end
end

%% ============ Build the parity-check structure ============
[H, ~, ~, ~, a_vals, b_vals] = construct_H_qc_comp_two_g8(p, c, b, h, w1xp, w2xp);
H_flat = flatten_H_sc(H, p);
clear H
H_css = H_flat;  clear H_flat

assert(mod(size(H_css,2), 2) == 0, 'H_css column count must be even.');
C = size(H_css,2) / 2;
assert(C == c*b*p^2, 'Expected C = c*b*p^2 = %d, got %d.', c*b*p^2, C);
N  = C;
R  = size(H_css, 1);
Rx = w1xp*p;
H_x = H_css(1:Rx, 1:C);
H_z = H_css(Rx+1:R, C+1:2*C);

%% ============ Girth check on the stacked matrix [H_x; H_z] (checks of H_x and H_z share the qubit columns) ============
% #4-cycles = sum over row pairs of C(shared columns, 2)
% #6-cycles = #triangles in the row graph - #row triples sharing one column (valid when #4-cycles = 0)
H_stack = spones(sparse([H_x; H_z]));
G  = H_stack * H_stack';                         % G(r,s) = columns shared by rows r and s
G0 = G - spdiags(diag(G), 0, size(G,1), size(G,2));
g  = nonzeros(triu(G0));
girth_n4 = full(sum(g .* (g - 1) / 2));          % number of 4-cycles
A1 = spones(G0);
n_tri  = full(sum(sum((A1 * A1) .* A1))) / 6;    % triangles in the row graph
dc     = full(sum(H_stack, 1));                  % column degrees
n_star = sum(dc .* (dc - 1) .* (dc - 2) / 6);    % row triples sharing a single column (not 6-cycles)
girth_n6 = n_tri - n_star;
if girth_n4 > 0
    fprintf('[H_x;H_z]: %d 4-cycles (girth 4); 6-cycle count not evaluated\n', girth_n4);
elseif girth_n6 > 0
    fprintf('[H_x;H_z]: no 4-cycles, %d 6-cycles -> girth exactly 6\n', girth_n6);
else
    fprintf('[H_x;H_z]: no 4-cycles and no 6-cycles -> girth >= 8\n');
end
clear H_stack G G0 g A1 dc n_tri n_star
assert(girth_n4 == 0, 'The construction contains 4-cycles; check the shifts.');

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

W_cw = c*p;
D_cw = b*p;

%% ============ Storage ============
all_results = zeros(2, length(pr));
cnt_all     = zeros(2, length(pr), 6);   % [bp_logical osd_logical osd_rescued synfail osd_invoked decoded]
frames_all  = zeros(2, length(pr));
sc = parallel.pool.Constant(RandStream('Threefry', 'Seed', 0));   % frame j uses substream j

for Bust_req = 0:1
    max_err_used = max_err;
    log_err_int  = zeros(1, length(pr));

    for i = length(pr):-1:1
        ckpt     = sprintf('ckpt_Bust%d_pr%.3f_%s.mat', Bust_req, pr(i), tag);
        ckpt_tmp = [ckpt '.tmp'];

        % ---------- init or resume ----------
        n_done = 0;  n_target = max_err(i);
        log_err = 0; cnt_bp_logical = 0; cnt_osd_logical = 0; cnt_osd_rescued = 0;
        cnt_synfail = 0; cnt_osd_invoked = 0; cnt_decoded = 0;
        finished = false;
        if exist(ckpt, 'file')
            S_ck = load(ckpt);
            n_done = S_ck.n_done;  n_target = S_ck.n_target;  finished = S_ck.finished;
            log_err = S_ck.log_err; cnt_bp_logical = S_ck.cnt_bp_logical;
            cnt_osd_logical = S_ck.cnt_osd_logical; cnt_osd_rescued = S_ck.cnt_osd_rescued;
            cnt_synfail = S_ck.cnt_synfail; cnt_osd_invoked = S_ck.cnt_osd_invoked;
            cnt_decoded = S_ck.cnt_decoded;
            fprintf('Resuming Bust_req=%d pr=%.3f from checkpoint: %d / %d frames, log_err=%d\n', ...
                    Bust_req, pr(i), n_done, n_target, log_err);
        end

        fprintf('Bust_req=%d, pr=%.3f | at: %s\n', Bust_req, pr(i), datestr(now, 'yyyy-mm-dd HH:MM:SS'));
        t_task = tic;  n_start = n_done;

        while ~finished
            if n_done >= n_target
                if log_err > 0 || n_target >= max_err_cap
                    finished = true;
                else
                    fprintf('  pr=%.3f: log_err = 0 after %d frames -> extending to %d frames | at: %s\n', ...
                        pr(i), n_done, min(n_target*10, max_err_cap), datestr(now, 'yyyy-mm-dd HH:MM:SS'));
                    n_target = min(n_target * 10, max_err_cap);
                end
            else
                j_first = n_done + 1;
                j_last  = min(n_done + chunk_size, n_target);
                ck_log = 0; ck_bpl = 0; ck_osl = 0; ck_osr = 0; ck_syn = 0; ck_inv = 0; ck_dec = 0;

                parfor j = j_first:j_last
                    warning off
                    stream = sc.Value;
                    stream.Substream = j;
                    RandStream.setGlobalStream(stream);

                    %% depolarizing errors: state v -> bits [floor(v/2), mod(v,2)]
                    Err    = randsrc(1, N, [0 1 2 3; 1-pr(i) pr(i)/3 pr(i)/3 pr(i)/3]);
                    e_true = [floor(Err/2), mod(Err, 2)];

                    %% 2-D burst
                    if Bust_req == 1
                        col_start  = randi([1, W_cw - p + 1]);
                        page_start = randi([1, D_cw - p + 1]);
                        vals  = generate_2d_burst_mesh(pr(i), meu, p) - 1;
                        bitsX = floor(vals/2);
                        bitsZ = mod(vals, 2);
                        burstX = zeros(1, W_cw, D_cw);
                        burstZ = zeros(1, W_cw, D_cw);
                        burstX(1, col_start:col_start+p-1, page_start:page_start+p-1) = bitsX;
                        burstZ(1, col_start:col_start+p-1, page_start:page_start+p-1) = bitsZ;
                        Burst  = [flatten_H_sc(burstX, p), flatten_H_sc(burstZ, p)];
                        e_true = mod(Burst + e_true, 2);
                    end

                    %% syndrome
                    Syn_x = mod(H_x * e_true(1:N)', 2)';
                    Syn_z = mod(H_z * e_true(N+1:2*N)', 2)';
                    if ~any(Syn_x) && ~any(Syn_z)
                        continue
                    end
                    S = [Syn_x Syn_z];

                    %% QBLNMS + OSD
                    [E, ~, stage] = Soft_Dec_combine_BLNMS_OSD(H_css, pr(i), S, max_iter, blk_size, ...
                                    alpha_start, alpha_end, beta_start, beta_end, ...
                                    H_quat, RowNeigh, osd_w, osd_lambda);

                    ck_dec = ck_dec + 1;
                    if stage >= 1, ck_inv = ck_inv + 1; end

                    %% logical error check
                    stab = mod(e_true + [E(N+1:2*N) E(1:N)], 2);
                    if any(mod(H_css * stab', 2))
                        ck_log = ck_log + 1;  ck_syn = ck_syn + 1;
                    else
                        y_vec = [stab(N+1:2*N) stab(1:N)];
                        resid = mod(y_vec + y_vec(piv) * Rref, 2);
                        if any(resid)
                            ck_log = ck_log + 1;
                            if stage == 0, ck_bpl = ck_bpl + 1;
                            else,          ck_osl = ck_osl + 1; end
                        elseif stage == 2
                            ck_osr = ck_osr + 1;
                        end
                    end
                end % parfor

                log_err = log_err + ck_log;  cnt_bp_logical = cnt_bp_logical + ck_bpl;
                cnt_osd_logical = cnt_osd_logical + ck_osl;  cnt_osd_rescued = cnt_osd_rescued + ck_osr;
                cnt_synfail = cnt_synfail + ck_syn;  cnt_osd_invoked = cnt_osd_invoked + ck_inv;
                cnt_decoded = cnt_decoded + ck_dec;
                n_done = j_last;

                % progress / ETA
                el  = toc(t_task);
                fps = (n_done - n_start) / max(el, eps);
                fprintf(['  [Bust=%d pr=%.3f] %d/%d (%.1f%%) | log_err=%d BPfail=%d OSDcorr=%d OSDfail=%d BPwrong=%d' ...
                         ' | %.2f fr/s | elapsed %s | ETA %s\n'], Bust_req, pr(i), n_done, n_target, ...
                         100*n_done/n_target, log_err, cnt_osd_invoked, cnt_osd_rescued, ...
                         cnt_osd_logical, cnt_bp_logical, fps, fmt_dur(el), fmt_dur((n_target-n_done)/fps));
            end

            % checkpoint (write .tmp, then rename)
            save(ckpt_tmp, 'n_done', 'n_target', 'finished', 'log_err', 'cnt_bp_logical', ...
                 'cnt_osd_logical', 'cnt_osd_rescued', 'cnt_synfail', 'cnt_osd_invoked', 'cnt_decoded');
            movefile(ckpt_tmp, ckpt, 'f');
        end

        % ---------- task finished ----------
        max_err_used(i) = n_done;
        log_err_int(i)  = log_err / n_done;
        cnt_all(Bust_req+1, i, :) = [cnt_bp_logical, cnt_osd_logical, cnt_osd_rescued, ...
                                     cnt_synfail, cnt_osd_invoked, cnt_decoded];
        frames_all(Bust_req+1, i) = n_done;
        all_results(Bust_req+1, :) = log_err_int;

        fprintf('Bust_req=%d, pr=%.3f done: log_err=%d / %d frames, log_err_int(%d)=%.6e | at: %s\n', ...
                Bust_req, pr(i), log_err, n_done, i, log_err_int(i), datestr(now, 'yyyy-mm-dd HH:MM:SS'));
        fprintf(['  BREAKDOWN Bust_req=%d pr=%.3f: frames=%d decoded=%d | BP failed (OSD invoked)=%d | ' ...
                 'OSD corrected=%d | OSD failed (logical)=%d | OSD syndrome fail=%d | BP converged-wrong=%d | log_err=%d\n'], ...
                Bust_req, pr(i), n_done, cnt_decoded, cnt_osd_invoked, cnt_osd_rescued, ...
                cnt_osd_logical, cnt_synfail, cnt_bp_logical, log_err);
        fprintf('  BP success (no OSD needed)=%d (%.3f%%), BP failure=%d (%.3f%%); OSD success=%d, OSD failure=%d\n', ...
                cnt_decoded-cnt_osd_invoked, 100*(cnt_decoded-cnt_osd_invoked)/max(cnt_decoded,1), ...
                cnt_osd_invoked, 100*cnt_osd_invoked/max(cnt_decoded,1), cnt_osd_rescued, cnt_osd_logical+cnt_synfail);

        save(sprintf('log_err_int_Bust%d_%s.mat', Bust_req, tag), ...
             'log_err_int', 'i', 'Bust_req', 'pr', 'max_err', 'max_err_used', 'cnt_all', 'frames_all');
    end % pr loop
end % Bust_req loop

%% ============ Plot ============
figure;
legend_labels = { ...
    sprintf('QC-QLDPC, girth 8 (p=%d) with random errors (QBLNMS + OSD-%d)', p, osd_w), ...
    sprintf('QC-QLDPC, girth 8 (p=%d) with random and %dx%d 2D burst error (QBLNMS + OSD-%d)', p, p, p, osd_w)};
line_styles = {'-o', '--s'};
colors = [0 0 1; 1 0 0];
hold on;
for k = 1:2
    nz = all_results(k,:) > 0;
    loglog(pr(nz), all_results(k,nz), line_styles{k}, 'Color', colors(k,:), ...
        'LineWidth', 1.5, 'DisplayName', legend_labels{k});
end
hold off;
set(gca, 'XScale', 'log', 'YScale', 'log');
grid on; legend('show', 'Location', 'best');
title('Logical error rate vs. Depolarizing noise probability');
xlabel('Depolarizing noise probability p_d'); ylabel('Logical error rate (LER)');

save(sprintf('res_qc_%s.mat', tag), 'all_results', 'cnt_all', 'frames_all', 'pr');
savefig(gcf, sprintf('qc_%s.fig', tag));
exportgraphics(gcf, sprintf('qc_%s.png', tag), 'Resolution', 300);
close(gcf);

fprintf('\n===== OSD summary: [Bust pr frames BPfail OSDcorrected OSDfailed BPconvergedWrong] =====\n');
for B = 1:2
    for ii = 1:length(pr)
        cc = squeeze(cnt_all(B, ii, :));
        if frames_all(B, ii) > 0
            fprintf('Bust=%d pr=%.3f frames=%d BPfail=%d OSDcorr=%d OSDfail=%d BPwrong=%d\n', ...
                B-1, pr(ii), frames_all(B, ii), cc(5), cc(3), cc(2), cc(1));
        end
    end
end
fprintf('Simulation finished at: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
diary off;

%% ====================================================================
%%        Code construction, girth-8 shifts (p | h, w = h/p)
%% ====================================================================
function [H, H_parent, H_x, H_z, a_vals, b_vals] = construct_H_qc_comp_two_g8(p, c, b, h, w1xp, w2xp)
% Parent tensor of c x b x h blocks (each p x p x p) along i, j, k.
% Shifts, with k = p*K + r (K = floor(k/p), r = mod(k,p)):
%   a(i,j,k) = mod(eta(k) + K*(phi(i) + psi(j)), p),   b(i,j,k) = mod(K*phi(i), p)
%   phi(i) = 4^i,  psi(j) = 4^j,  eta(k) = zeta_{K+1}(r) with
%   zeta_1(r) = r, zeta_2(r) = mod(2r,p), zeta_3(r) = mod(3r+1,p), zeta_4(r) = mod(4r+2,p)
% (p = 29, h = 116 = 4p, so K in {0,1,2,3}).
% H_x = first w1xp k-blocks, H_z = next w2xp k-blocks; H = [H_x 0; 0 H_z].
% (w1xp = w1*p, w2xp = w2*p in the paper's notation: single k-blocks here, layers of p blocks there.)
    if mod(h, p) ~= 0
        error('The construction requires p | h (got h=%d, p=%d).', h, p);
    end
    if (c-1)*(h/p - 1) >= p || (b-1)*(h/p - 1) >= p
        error('Need (c-1)(h/p-1) < p and (b-1)(h/p-1) < p.');
    end
    if w1xp + w2xp > h
        error('Need w1xp + w2xp <= h.');
    end

    if h/p > 4
        error('The zeta maps are defined for K = 0..3 only (h <= 4p).');
    end

    % self-check against the worked example in the paper (p = 29, c = 2, b = 3, h = 116)
    if p == 29 && c == 2 && b == 3 && h == 116
        A_tab = {[2 5 17; 5 8 20], [4 10 5; 10 16 11], [6 15 22; 15 24 2]};
        B_tab = {[1 1 1; 4 4 4],   [2 2 2; 8 8 8],     [3 3 3; 12 12 12]};
        for K = 1:3
            for ii = 0:1
                for jj = 0:2
                    assert(A_tab{K}(ii+1,jj+1) == mod(K*(mod(4^ii,p) + mod(4^jj,p)), p), 'A_K mismatch.');
                    assert(B_tab{K}(ii+1,jj+1) == mod(K*mod(4^ii,p), p), 'B_K mismatch.');
                    % shifts must equal zeta + A_K and B_K for every r
                    for r = 0:p-1
                        assert(a_shift(ii,jj,p*K+r,p) == mod(zeta_map(K+1,r,p) + A_tab{K}(ii+1,jj+1), p), 'a-shift mismatch.');
                    end
                    assert(b_shift(ii,jj,p*K,p) == B_tab{K}(ii+1,jj+1), 'b-shift mismatch.');
                end
            end
        end
        assert(a_shift(1,2,60,p) == 18 && b_shift(1,2,60,p) == 8, 'Shift example (k=60) failed.');
        for K = 1:4      % each zeta is a bijection of Z_p
            assert(numel(unique(arrayfun(@(r) zeta_map(K,r,p), 0:p-1))) == p, 'zeta not a bijection.');
        end
    end

    n = c*p*b*p;  kq = n - (w1xp + w2xp)*p;
    fprintf('construct_H_qc_comp_two_g8: p=%d, c=%d, b=%d, h=%d, w1xp=%d, w2xp=%d\n', p, c, b, h, w1xp, w2xp);
    fprintf('  n = %d, k = %d, rate = k/n = %.6f\n', n, kq, kq/n);

    I_3d = zeros(p, p, p);
    for i1 = 1:p
        for i2 = 1:p
            for i3 = 1:p
                if (i1 + i2 == p+1) && (i2 == i3), I_3d(i1,i2,i3) = 1; end
            end
        end
    end

    H_parent = zeros(h*p, c*p, b*p);
    a_vals = zeros(h, c, b);  b_vals = zeros(h, c, b);
    for rc = 0:h-1
        for cc = 0:c-1
            for pc = 0:b-1
                iu = cc;  ju = pc;  ku = h - (rc+1);       % matlab2user_idx
                aval = a_shift(iu, ju, ku, p);
                bval = b_shift(iu, ju, ku, p);
                a_vals(rc+1, cc+1, pc+1) = aval;
                b_vals(rc+1, cc+1, pc+1) = bval;
                blk = circshift(circshift(I_3d, [0, aval, 0]), [0, 0, bval]);
                H_parent(rc*p+(1:p), cc*p+(1:p), pc*p+(1:p)) = blk;
            end
        end
    end

    H_x = H_parent(1:w1xp*p, :, :);
    H_z = H_parent(w1xp*p+1:(w1xp+w2xp)*p, :, :);

    n_col = c*p;  n_page = b*p;
    H = zeros((w1xp+w2xp)*p, 2*n_col, n_page);
    H(1:w1xp*p,             1:n_col,         :) = H_x;
    H(w1xp*p+1:(w1xp+w2xp)*p,   n_col+1:2*n_col, :) = H_z;
end

function z = zeta_map(layer, r, p)
% zeta_1..zeta_4 : Z_p -> Z_p  (layer = K+1)
    switch layer
        case 1, z = r;
        case 2, z = mod(2*r, p);
        case 3, z = mod(3*r + 1, p);
        case 4, z = mod(4*r + 2, p);
        otherwise, error('layer must be 1..4');
    end
end

function val = a_shift(i, j, k, p)
    K = floor(k/p);  r = mod(k, p);
    phi = mod(4^i, p);  psi = mod(4^j, p);
    val = mod(zeta_map(K+1, r, p) + K*(phi + psi), p);
end

function val = b_shift(i, j, k, p) %#ok<INUSL>
    K = floor(k/p);
    val = mod(K*mod(4^i, p), p);
end

%% ============ Helpers ============
function s = fmt_dur(sec)
    if ~isfinite(sec) || sec < 0, s = '--'; return; end
    sec = round(sec);
    d = floor(sec/86400); hh = floor(mod(sec,86400)/3600); mm = floor(mod(sec,3600)/60); ss = mod(sec,60);
    if d > 0,      s = sprintf('%dd %02dh %02dm', d, hh, mm);
    elseif hh > 0, s = sprintf('%dh %02dm %02ds', hh, mm, ss);
    else,          s = sprintf('%dm %02ds', mm, ss);
    end
end

function [A, piv] = gf2_rref(A)
    A = logical(mod(A,2)); [m,n] = size(A); piv = []; r = 1;
    for col = 1:n
        k = find(A(r:m,col),1); if isempty(k), continue; end
        k = k + r - 1;
        A([r k],:) = A([k r],:);
        rows = find(A(:,col)); rows(rows==r) = [];
        A(rows,:) = xor(A(rows,:), A(r,:));
        piv(end+1) = col; r = r + 1; %#ok<AGROW>
        if r > m, break; end
    end
    A = A(1:r-1,:);
end

%% ============ 2-D causal Markov mesh burst ============
function burst_states = generate_2d_burst_mesh(p_err, eta, p)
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
    dist = (1 - eta) * marg;  dist(s) = dist(s) + eta;
end

function dist = two_parent_dist(marg, eta, s_up, s_left)
    dist = (1 - eta) * marg;
    dist(s_up) = dist(s_up) + eta/2;  dist(s_left) = dist(s_left) + eta/2;
end

%% ============ QBLNMS + OSD wrapper ============
function [Err_b, flag, stage] = Soft_Dec_combine_BLNMS_OSD(H_css, p, S, max_itr, blk_size, ...
                                alpha_start, alpha_end, beta_start, beta_end, ...
                                H_quat, RowNeigh, osd_w, osd_lambda)
% stage: 0 = BP converged, 1 = OSD ran but failed, 2 = OSD succeeded
    [Err_b, flag, Q, ell] = Soft_Dec_combine_BLNMS_dyn(H_css, p, S, max_itr, blk_size, ...
                                alpha_start, alpha_end, beta_start, beta_end, H_quat, RowNeigh);
    stage = 0;
    if flag, return; end
    stage = 1;
    [Err_b_osd, osd_ok] = osd4_decode(H_css, S, Err_b, Q, ell, osd_w, osd_lambda);
    if osd_ok, Err_b = Err_b_osd; flag = true; stage = 2; end
end

function [Err_b, flag, Q, ell] = Soft_Dec_combine_BLNMS_dyn(H_css, p, S, max_itr, blk_size, ...
                                                  alpha_start, alpha_end, beta_start, beta_end, ...
                                                  H_quat, RowNeigh)
    flag = false;
    [R, C_full] = size(H_css);
    C = C_full / 2;
    H = H_quat;

    gamma = log(p / (3 - 3 * p));
    Lb    = [0, gamma, gamma, gamma];
    llr_v = max_exp(0, gamma) - max_exp(gamma, gamma);

    neu = ones(R, C) * llr_v;
    neu(H == 0) = inf;
    meu = zeros(R, C, 4);
    Lambda = zeros(C, 4);

    Err_b    = zeros(1, 2 * C);
    Q        = zeros(C, 4);
    ell      = zeros(1, C);
    Err_prev = zeros(1, C);
    num_blocks = ceil(R / blk_size);

    for w = 1:max_itr
        block_perm = randperm(num_blocks);
        for bb = 1:num_blocks
            blk        = block_perm(bb);
            block_rows = (blk - 1) * blk_size + 1 : min(blk * blk_size, R);
            nb         = length(block_rows);

            unsat = 0;
            for idx = 1:nb
                i = block_rows(idx);
                Neigh_Chk = RowNeigh{i};
                if isempty(Neigh_Chk), continue; end
                neu_signs = zeros(1, length(Neigh_Chk));
                for j = 1:length(Neigh_Chk)
                    vn = Neigh_Chk(j);
                    ex = Lb + Lambda(vn, :) - squeeze(meu(i, vn, :))';
                    neu_signs(j) = sign(vtc(ex, H(i, vn)));
                end
                if (-1)^(S(i)) * prod(neu_signs) < 0, unsat = unsat + 1; end
            end
            sat_ratio = unsat / nb;
            alpha = alpha_end + (alpha_start - alpha_end) * sat_ratio;
            beta  = beta_end  - (beta_end   - beta_start) * sat_ratio;

            Lambda_snap  = Lambda;
            delta_Lambda = zeros(C, 4);
            new_meu_blk  = meu(block_rows, :, :);

            for idx = 1:nb
                i = block_rows(idx);
                Neigh_Chk = RowNeigh{i};
                for j = 1:length(Neigh_Chk)
                    vn = Neigh_Chk(j);
                    ex = Lb + Lambda_snap(vn, :) - squeeze(meu(i, vn, :))';
                    neu(i, vn) = vtc(ex, H(i, vn));
                end
            end

            for idx = 1:nb
                i = block_rows(idx);
                Neigh_Chk = RowNeigh{i};
                nc = length(Neigh_Chk);
                neu_chk = neu(i, Neigh_Chk);
                for j = 1:nc
                    vn = Neigh_Chk(j);
                    abs_neu = abs(neu_chk);  abs_neu(j) = inf;
                    min1 = min(abs_neu);
                    abs_neu(find(abs_neu == min1, 1)) = inf;
                    min2 = min(abs_neu);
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
                    old_meu  = squeeze(meu(i, vn, :))';
                    meu_damp = beta * new_meu + (1 - beta) * old_meu;
                    new_meu_blk(idx, vn, :) = meu_damp;
                    delta_Lambda(vn, :) = delta_Lambda(vn, :) - old_meu + meu_damp;
                end
            end
            Lambda = Lambda + delta_Lambda;
            meu(block_rows, :, :) = new_meu_blk;
        end

        [~, Err] = max(Lb + Lambda, [], 2);
        Err = Err.';
        Err_b = double([(Err == 2) | (Err == 4), (Err == 3) | (Err == 4)]);   % [X | Z]

        same       = (Err == Err_prev);
        ell(same)  = ell(same) + 1;
        ell(~same) = 0;
        Err_prev   = Err;
        Q          = Lambda + Lb;

        Til_S = mod(H_css * [Err_b(C + 1:2*C), Err_b(1:C)]', 2);
        if all(S(:) == Til_S(:))
            flag = true;
            break;
        end
    end
end

function val = vtc(ex, Hval)
    if Hval == 1
        val = max_exp(ex(1), ex(2)) - max_exp(ex(3), ex(4));
    elseif Hval == 2
        val = max_exp(ex(1), ex(3)) - max_exp(ex(2), ex(4));
    else
        val = max_exp(ex(1), ex(4)) - max_exp(ex(2), ex(3));
    end
end

function A = max_exp(a, b)
    A = max(a, b) + log(1 + exp(-abs(a - b)));
end

%% ============ OSD ============
function [Err_b_out, success] = osd4_decode(H_css, S, Err_b_bp, Q, ell, w, lambda)
    [R, C2] = size(H_css);
    C = C2 / 2;
    S = S(:);

    Qp = exp(Q - max(Q, [], 2));
    Qp = Qp ./ sum(Qp, 2);
    phiX = max(Qp(:,2) + Qp(:,4), Qp(:,1) + Qp(:,3));
    phiZ = max(Qp(:,3) + Qp(:,4), Qp(:,1) + Qp(:,2));
    relKey = [ell(:), phiX(:); ell(:), phiZ(:)];
    [~, order] = sortrows(relKey, [1 2]);

    M      = [H_css(:, C+1:2*C), H_css(:, 1:C)];
    Mperm  = mod(M(:, order), 2);
    Eperm0 = Err_b_bp(order);

    Aug = [Mperm, mod(S, 2)];
    rnk = 0;  pivotCols = [];
    for col = 1:2*C
        prow = find(Aug(rnk+1:R, col), 1);
        if isempty(prow), continue; end
        prow = prow + rnk;
        rnk = rnk + 1;
        Aug([rnk prow], :) = Aug([prow rnk], :);
        rows2clear = find(Aug(:, col));
        rows2clear(rows2clear == rnk) = [];
        Aug(rows2clear, :) = mod(Aug(rows2clear, :) + Aug(rnk, :), 2);
        pivotCols(end+1) = col; %#ok<AGROW>
        if rnk == R, break; end
    end
    if isempty(pivotCols)
        success = false; Err_b_out = Err_b_bp; return;
    end

    freeCols = setdiff(1:2*C, pivotCols);
    zp = Aug(1:rnk, end);
    A  = Aug(1:rnk, freeCols);
    xfree_base = Eperm0(freeCols);

    xpivot_base = mod(zp' + mod(xfree_base * A', 2), 2);
    best = zeros(1, 2*C);
    best(pivotCols) = xpivot_base;
    best(freeCols)  = xfree_base;
    bestW = qubit_weight(best(invperm(order)), C);   % weight in original bit order

    nFree = numel(freeCols);
    searchIdx = 1:nFree;
    if ~isempty(lambda) && lambda < nFree, searchIdx = 1:lambda; end

    for kk = 1:w
        if nchoosek(numel(searchIdx), kk) > 2e6
            warning('osd4_decode: skipping order-%d search (too large); set lambda.', kk);
            continue;
        end
        combs = nchoosek(searchIdx, kk);
        for ci = 1:size(combs, 1)
            xfree = xfree_base;
            xfree(combs(ci, :)) = 1 - xfree(combs(ci, :));
            cand = zeros(1, 2*C);
            cand(pivotCols) = mod(zp' + mod(xfree * A', 2), 2);
            cand(freeCols)  = xfree;
            wgt = qubit_weight(cand(invperm(order)), C);
            if wgt < bestW, bestW = wgt; best = cand; end
        end
    end

    Err_b_out = zeros(1, 2*C);
    Err_b_out(order) = best;
    success = all(S == mod(H_css * [Err_b_out(C+1:2*C), Err_b_out(1:C)]', 2));
end

function ip = invperm(order)
    ip = zeros(size(order));  ip(order) = 1:numel(order);
end

function wgt = qubit_weight(bitvec, C)
    wgt = sum(bitvec(1:C) | bitvec(C+1:2*C));
end