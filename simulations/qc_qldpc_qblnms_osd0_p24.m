%% QC-QLDPC (p=24, n=5184): QBLNMS + OSD-0 under random and random + 2-D burst errors
% Reports the logical error rate and the BP/OSD statistics of every evaluated point.
% Requires construct_H_qc_comp_two.m and flatten_H_sc.m on the MATLAB path.

clc
clear all
warning off

diary('cwo_p24_osd0.txt');
diary on;

fprintf('Simulation started at: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));

%% ============ Code / construction parameters ============
p  = 24;
c = 3;      % blocks along the horizontal axis
b = 3;      % blocks along the depth axis
h = 144;    % blocks along the vertical axis
% Note: w1xp and w2xp count single p x p x p tensor blocks along k (p rows each) in H_x and H_z.
% In the paper, w1 and w2 count block layers of p such blocks, so w1xp = w1*p and w2xp = w2*p.
w1xp = 72;   % k-blocks of H_x  (w1 = w1xp/p in the paper)
w2xp = 72;   % k-blocks of H_z  (w2 = w2xp/p in the paper)

%% ============ Decoder parameters ============
max_iter = 100;
blk_size    = p;                                  % rows per layer
alpha_start = 1.0;  alpha_end = 0.625;
beta_start  = 0.7;   beta_end  = 0.98;

%% ============ OSD parameters ============
osd_w      = 0;    % OSD order (0 = OSD-0)
osd_lambda = [];   % optional cap on the free-set search size (empty = no cap)

%% ============ Error-model / sweep parameters ============
max_err = [1e4, 1e4, 1e3, 1e3, 1e3, 1e3, 1e2, 1e2, 1e2, 1e2];
max_err_cap = 1e6;   % upper limit of the automatic 10x frame escalation
pr      = [0.01:0.01:0.1];
meu     = 0.5;

%% ============ Build the parity-check structure ============
[H, H_parent, Hx_ten, Hz_ten, a_vals, b_vals] = construct_H_qc_comp_two(p, c, b, h, w1xp, w2xp);
H_flat = flatten_H_sc(H, p);
H_css  = H_flat;

assert(mod(size(H_css,2), 2) == 0, 'H_css column count must be even.');
C = size(H_css,2) / 2;
assert(C == c*b*p^2, 'Expected C = c*b*p^2 = %d, got %d.', c*b*p^2, C);
N = C;

R  = size(H_css, 1);
Rx = w1xp*p;
H_x = H_css(1:Rx, 1:C);
H_z = H_css(Rx+1:R, C+1:2*C);

%% ============ Constant decoder inputs (built once) ============
H_quat = H_css(:, 1:C) + 2 * H_css(:, C+1:2*C);
RowNeigh = cell(R, 1);
for ii = 1:R
    RowNeigh{ii} = find(H_quat(ii, :));
end

%% ============ GF(2) row reduction of H_css (used for the logical-error test) ============
fprintf('Computing GF(2) row reduction of H_css ...\n');
t_rref = tic;
[Rref, piv] = gf2_rref(full(H_css));
Rref = double(Rref);
fprintf('GF(2) rref done: rank = %d, %.1f s\n', size(Rref,1), toc(t_rref));

%% ============ Burst-error codeword-tensor geometry ============
W_cw = c*p; 
D_cw = b*p;

%% ============ Storage for results ============
all_results = zeros(2, length(pr));
cnt_all     = zeros(2, length(pr), 6);   % [bp_logical osd_logical osd_rescued synfail osd_invoked decoded]
frames_all  = zeros(2, length(pr));      % frames run per (Bust_req, pr)
result_idx = 0;
tag = sprintf('p%d_c%d_b%d_h%d_w%d_blnms_osd%d', p, c, b, h, w1xp, osd_w);

for Bust_req = 0:1
    max_err_used = max_err;   % frames actually run per pr
    result_idx = result_idx + 1;
    log_err_int = zeros(1, length(pr));

    for i = length(pr):-1:1
        fprintf('Bust_req=%d, pr=%.3f | at: %s\n', Bust_req, pr(i), datestr(now, 'yyyy-mm-dd HH:MM:SS'));
        log_err = 0;
        cnt_bp_logical = 0; cnt_osd_logical = 0; cnt_osd_rescued = 0; cnt_synfail = 0;
        cnt_osd_invoked = 0; cnt_decoded = 0; 

        % frame j uses substream j (reproducible); frames are escalated 10x while log_err == 0
        sc = parallel.pool.Constant(RandStream('Threefry', 'Seed', 0));
        n_done   = 0;
        n_target = max_err(i);
        while true
        parfor j = n_done+1:n_target
            warning off

            stream = sc.Value;
            stream.Substream = j;
            RandStream.setGlobalStream(stream);

            error = zeros(1, 2*N);

            %% Generate depolarizing errors
            Err = randsrc(1, N, [0 1 2 3; 1-pr(i) pr(i)/3 pr(i)/3 pr(i)/3]);
            for l = 1:N
                error([l, N+l]) = dec2bin(Err(l), 2) - '0';
            end

            %% 2D burst error (only if Bust_req==1)
            if Bust_req == 1
                col_start  = randi([1, W_cw - p + 1]);
                page_start = randi([1, D_cw - p + 1]);

                burst_states = generate_2d_burst_mesh(pr(i), meu, p);
                vals = burst_states - 1;

                bitsX = zeros(p, p);
                bitsZ = zeros(p, p);
                for a = 1:p
                    for b = 1:p
                        bb = dec2bin(vals(a,b), 2) - '0';
                        bitsX(a,b) = bb(1);
                        bitsZ(a,b) = bb(2);
                    end
                end

                burstX_tensor = zeros(1, W_cw, D_cw);
                burstZ_tensor = zeros(1, W_cw, D_cw);
                burstX_tensor(1, col_start:col_start+p-1, page_start:page_start+p-1) = bitsX;
                burstZ_tensor(1, col_start:col_start+p-1, page_start:page_start+p-1) = bitsZ;

                Burst = [flatten_H_sc(burstX_tensor, p), flatten_H_sc(burstZ_tensor, p)];
                error = mod(Burst + error, 2);
            end

            %% Syndrome computation
            Syn_x = mod(H_x * error(1:N)', 2)';
            Syn_z = mod(H_z * error(1+N:2*N)', 2)';
            if sum(Syn_x) == 0 && sum(Syn_z) == 0
                continue
            end

            %% Decoding: block-layered dynamic NMS (base) + OSD post-processing
            S = [Syn_x Syn_z];
            [E, flag, stage] = Soft_Dec_combine_BLNMS_OSD(H_css, pr(i), S, max_iter, blk_size, ...
                            alpha_start, alpha_end, beta_start, beta_end, ...
                            H_quat, RowNeigh, osd_w, osd_lambda); % BLNMS + OSD-w

            cnt_decoded = cnt_decoded + 1;
            if stage >= 1, cnt_osd_invoked = cnt_osd_invoked + 1; end

            Err_z = E(N+1:2*N);
            Err_x = E(1:N);

            %% Logical error check
            error_E = [Err_z Err_x];
            stab = mod(error + error_E, 2);
            XXs = mod(H_css * stab', 2);
            
            if ~isempty(find(XXs, 1))
                log_err = log_err + 1;  cnt_synfail = cnt_synfail + 1;
            else
                y_vec = [stab(N+1:2*N) stab(1:N)];
                resid = mod(y_vec + y_vec(piv) * Rref, 2);
                if any(resid)
                    log_err = log_err + 1;
                    if stage == 0, cnt_bp_logical = cnt_bp_logical + 1;
                    else,          cnt_osd_logical = cnt_osd_logical + 1; end
                elseif stage == 2
                    cnt_osd_rescued = cnt_osd_rescued + 1;
                end
            end
        end % parfor

            n_done = n_target;
            if log_err > 0 || n_target >= max_err_cap
                break;
            end
            n_target = min(n_target * 10, max_err_cap);
            fprintf('  pr=%.3f: log_err = 0 after %d frames -> extending to %d frames | at: %s\n', ...
                    pr(i), n_done, n_target, datestr(now, 'yyyy-mm-dd HH:MM:SS'));
        end
        max_err_used(i) = n_done;

        log_err_int(i) = log_err / max_err_used(i);

        %% Store the counters of this (Bust_req, pr)
        cnt_all(Bust_req+1, i, :) = [cnt_bp_logical, cnt_osd_logical, cnt_osd_rescued, ...
                                     cnt_synfail, cnt_osd_invoked, cnt_decoded];
        frames_all(Bust_req+1, i) = max_err_used(i);

        %% Print and save after every pr point
        fprintf('Bust_req=%d, pr=%.3f done: log_err=%d / %d frames, log_err_int(%d)=%.6e\n | at: %s\n', ...
                Bust_req, pr(i), log_err, max_err_used(i), i, log_err_int(i), datestr(now, 'yyyy-mm-dd HH:MM:SS'));
        fprintf('log_err_int (Bust_req=%d) so far = %s\n', ...
                Bust_req, mat2str(log_err_int(1:i), 6));
        % where the logical errors come from
        fprintf(['  BREAKDOWN Bust_req=%d pr=%.3f: frames=%d decoded=%d | BP failed (OSD invoked)=%d | ' ...
                 'OSD corrected=%d | OSD failed (logical)=%d | OSD syndrome fail=%d | BP converged-wrong=%d | log_err=%d\n'], ...
                Bust_req, pr(i), max_err_used(i), cnt_decoded, cnt_osd_invoked, ...
                cnt_osd_rescued, cnt_osd_logical, cnt_synfail, cnt_bp_logical, log_err);
        save(sprintf('log_err_int_Bust%d_%s.mat', Bust_req, tag), ...
             'log_err_int', 'log_err', 'i', 'Bust_req', 'pr', 'max_err', 'max_err_used', ...
             'cnt_all', 'frames_all');

        all_results(result_idx, :) = log_err_int;
        fprintf('  OSD invoked on %d of %d frames (%.3f%%); decoder ran on %d frames (non-zero syndrome), OSD share of those = %.3f%%\n', ...
            cnt_osd_invoked, max_err_used(i), 100*cnt_osd_invoked/max_err_used(i), ...
            cnt_decoded, 100*cnt_osd_invoked/max(cnt_decoded,1));
    end % pr loop
end % Bust_req loop

%% ============ Plot results ============
figure;
legend_labels = { ...
    sprintf('QC-QLDPC (p=%d) with random errors (QBLNMS + OSD-%d (p-layer) decoder)', p, osd_w), ...
    sprintf('QC-QLDPC (p=%d) with random and %dx%d 2D burst error (QBLNMS + OSD-%d (p-layer) decoder)', p, p, p, osd_w), ...
    };
line_styles = {'-o', '--s'};
colors = [
    0.0000 0.0000 1.000;
    1.0000 0.0000 0.0000;
];

hold on;
for k = 1:2
    loglog(pr, all_results(k,:), line_styles{k}, ...
        'Color', colors(k,:), ...
        'LineWidth', 1.5, ...
        'DisplayName', legend_labels{k});
end
hold off;
set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;
legend('show', 'Location', 'best');
title('Logical error rate vs. Depolarizing noise probability');
xlabel('Depolarizing noise probability p_d');
ylabel('Logical error rate (LER)');

save(sprintf('res_qc_%s.mat', tag), 'all_results', 'cnt_all', 'frames_all', 'pr');
savefig(gcf, sprintf('qc_%s.fig', tag));
exportgraphics(gcf, sprintf('qc_%s.png', tag), 'Resolution', 300);
close(gcf);

% summary table of the OSD statistics
fprintf('\n===== OSD summary: [Bust pr frames BPfail OSDcorrected OSDfailed BPconvergedWrong] =====\n');
for B = 1:2
    for ii = 1:length(pr)
        cc = squeeze(cnt_all(B, ii, :));
        if cc(6) > 0 || frames_all(B, ii) > 0
            fprintf('Bust=%d pr=%.3f frames=%d BPfail=%d OSDcorr=%d OSDfail=%d BPwrong=%d\n', ...
                B-1, pr(ii), frames_all(B, ii), cc(5), cc(3), cc(2), cc(1));
        end
    end
end

fprintf('Simulation finished at: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));

diary off;

%% ============ GF(2) row reduction ============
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
    marg = [1 - p_err, p_err/3, p_err/3, p_err/3]; % P(I),P(X),P(Y),P(Z)

    burst_states = zeros(p, p);

    for i = 1:p
        for j = 1:p
            if i == 1 && j == 1
                dist = marg;
            elseif i == 1
                left = burst_states(i, j-1);
                dist = one_parent_dist(marg, eta, left);
            elseif j == 1
                up = burst_states(i-1, j);
                dist = one_parent_dist(marg, eta, up);
            else
                up   = burst_states(i-1, j);
                left = burst_states(i, j-1);
                dist = two_parent_dist(marg, eta, up, left);
            end
            burst_states(i, j) = sample_from_dist(dist);
        end
    end
end

function dist = one_parent_dist(marg, eta, parent_state)
    dist = (1 - eta) * marg;
    dist(parent_state) = dist(parent_state) + eta;
end

function dist = two_parent_dist(marg, eta, up_state, left_state)
    dist = (1 - eta) * marg;
    dist(up_state)   = dist(up_state)   + eta/2;
    dist(left_state) = dist(left_state) + eta/2;
end

function s = sample_from_dist(dist)
    s = find(rand <= cumsum(dist), 1, 'first');
end

%% ============ QBLNMS + OSD wrapper ============
function [Err_b, flag, stage] = Soft_Dec_combine_BLNMS_OSD(H_css, p, S, max_itr, blk_size, ...
                                alpha_start, alpha_end, beta_start, beta_end, ...
                                H_quat, RowNeigh, osd_w, osd_lambda)
% Runs the syndrome-driven block-layered NMS decoder first. If it
% converges, that result is returned directly and OSD is skipped.
% Otherwise OSD post-processing (osd4_decode) is applied; its result
% is adopted only if it reproduces the syndrome S.
    [Err_b, flag, Q, ell] = Soft_Dec_combine_BLNMS_dyn(H_css, p, S, max_itr, blk_size, ...
                                alpha_start, alpha_end, beta_start, beta_end, ...
                                H_quat, RowNeigh);
    stage = 0;                          % 0 = BP converged, OSD not run
    if flag, return; end
    stage = 1;                          % 1 = OSD ran, syndrome still unmet
    [Err_b_osd, osd_ok] = osd4_decode(H_css, S, Err_b, Q, ell, osd_w, osd_lambda);
    if osd_ok, Err_b = Err_b_osd; flag = true; stage = 2; end  % 2 = OSD syndrome-consistent
end

%% Block-layered normalized quaternary min-sum decoder
% with syndrome-driven per-block alpha/beta
function [Err_b, flag, Q, ell] = Soft_Dec_combine_BLNMS_dyn(H_css, p, S, max_itr, blk_size, ...
                                                  alpha_start, alpha_end, ...
                                                  beta_start,  beta_end,  ...
                                                  H_quat, RowNeigh)
%   Q   : C x 4 final posterior soft vector per qubit, Lb + Lambda,
%         component order [I,X,Z,Y]
%   ell : 1 x C hard-decision persistence count

    % defaults
    if nargin < 5  || isempty(blk_size),     blk_size    = 1;     end
    if nargin < 6  || isempty(alpha_start),  alpha_start = 1.0;   end
    if nargin < 7  || isempty(alpha_end),    alpha_end   = 0.625; end
    if nargin < 8  || isempty(beta_start),   beta_start  = 0.7;   end
    if nargin < 9  || isempty(beta_end),     beta_end    = 0.98;  end

    flag = false;
    [R, C_full] = size(H_css);
    C = C_full / 2;

    if nargin >= 10 && ~isempty(H_quat)
        H = H_quat;
    else
        H = H_css(:, 1:C) + 2 * H_css(:, C+1:2*C);
    end

    if nargin >= 11 && ~isempty(RowNeigh)
        useRowNeigh = true;
    else
        useRowNeigh = false;
        RowNeigh = cell(R, 1);
        for ii = 1:R
            RowNeigh{ii} = find(H(ii, :));
        end
    end

    % Channel prior
    gamma = log(p / (3 - 3 * p));
    Lb    = [0, gamma, gamma, gamma];
    llr_v = max_exp(0, gamma) - max_exp(gamma, gamma);

    neu = ones(R, C) * llr_v;
    neu(H == 0) = inf;
    meu = zeros(R, C, 4);
    Lambda = zeros(C, 4);

    % bookkeeping for OSD
    Err_b    = zeros(1, 2 * C);
    Q        = zeros(C, 4);
    ell      = zeros(1, C);
    Err_prev = zeros(1, C);

    num_blocks = ceil(R / blk_size);

    for w = 1:max_itr
        block_perm = randperm(num_blocks);

        for bb = 1:num_blocks
            b          = block_perm(bb);
            row_start  = (b - 1) * blk_size + 1;
            row_end    = min(b * blk_size, R);
            block_rows = row_start:row_end;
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
                    if H(i, vn) == 1
                        val = max_exp(ex(1), ex(2)) - max_exp(ex(3), ex(4));
                    elseif H(i, vn) == 2
                        val = max_exp(ex(1), ex(3)) - max_exp(ex(2), ex(4));
                    elseif H(i, vn) == 3
                        val = max_exp(ex(1), ex(4)) - max_exp(ex(2), ex(3));
                    end
                    neu_signs(j) = sign(val);
                end
                check_sign = (-1)^(S(i)) * prod(neu_signs);
                if check_sign < 0
                    unsat = unsat + 1;
                end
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
                nc = length(Neigh_Chk);
                for j = 1:nc
                    vn = Neigh_Chk(j);
                    ex = Lb + Lambda_snap(vn, :) - squeeze(meu(i, vn, :))';
                    if H(i, vn) == 1
                        neu(i, vn) = max_exp(ex(1), ex(2)) - max_exp(ex(3), ex(4));
                    elseif H(i, vn) == 2
                        neu(i, vn) = max_exp(ex(1), ex(3)) - max_exp(ex(2), ex(4));
                    elseif H(i,vn) == 3
                        neu(i, vn) = max_exp(ex(1), ex(4)) - max_exp(ex(2), ex(3));
                    end
                end
            end

            for idx = 1:nb
                i = block_rows(idx);
                Neigh_Chk = RowNeigh{i};
                nc = length(Neigh_Chk);
                neu_chk = neu(i, Neigh_Chk);

                for j = 1:nc
                    vn = Neigh_Chk(j);

                    abs_neu        = abs(neu_chk);
                    abs_neu(j)     = inf;
                    min1           = min(abs_neu);
                    idx_m          = find(abs_neu == min1, 1);
                    abs_neu(idx_m) = inf;
                    min2           = min(abs_neu);

                    sign_prod = (-1)^(S(i)) * prod(sign(neu_chk([1:j-1, j+1:end])));

                    if min1 == 0
                        x = sign_prod * 1;
                    else
                        if abs(neu_chk(j)) == min1
                            x = sign_prod * min2;
                        else
                            x = sign_prod * min1;
                        end
                    end
                    x = alpha * x;

                    if H(i, vn) == 1
                        new_meu = [0,  0, -x, -x];
                    elseif H(i, vn) == 2
                        new_meu = [0, -x,  0, -x];
                    elseif H(i,vn) == 3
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

        Err   = zeros(1, C);
        Err_b = zeros(1, 2 * C);
        for i = 1:C
            [~, Err(i)] = max(Lb + Lambda(i, :));
            if Err(i) == 1
                Err_b([i, C + i]) = [0, 0];
            elseif Err(i) == 2
                Err_b([i, C + i]) = [1, 0];
            elseif Err(i) == 3
                Err_b([i, C + i]) = [0, 1];
            else
                Err_b([i, C + i]) = [1, 1];
            end
        end

        % persistence counts and soft vectors for OSD
        same       = (Err == Err_prev);
        ell(same)  = ell(same) + 1;
        ell(~same) = 0;
        Err_prev   = Err;
        Q          = Lambda + Lb;   % C x 4, order [I,X,Z,Y]

        Til_S = mod(H_css * [Err_b(C + 1:2*C), Err_b(1:C)]', 2);
        if all(S == Til_S')
            flag = true;
            Err  = Err - 1;
            break;
        end
    end
end

function A = max_exp(a, b)
    A = max(a, b) + log(1 + exp(-abs(a - b)));
end


%% ============ OSD ============
function [Err_b_out, success] = osd4_decode(H_css, S, Err_b_bp, Q, ell, w, lambda)
% OSD4-w post-processing for the quaternary BP decoder above.
%   H_css    : R x 2C check matrix
%   S        : R x 1 syndrome
%   Err_b_bp : 1 x 2C BP hard decision, [X(1:C), Z(1:C)]
%   Q        : C x 4 last soft vector per qubit, order [I,X,Z,Y]
%   ell      : 1 x C hard-decision persistence counts
%   w        : OSD order
%   lambda   : optional cap on the free-set search size

    [R, C2] = size(H_css);
    C = C2 / 2;
    S = S(:);

    %% --- Soft reliabilities, in [I,X,Z,Y] order ---
    Qp = zeros(C, 4);
    for i = 1:C
        m = max(Q(i, :));
        e = exp(Q(i, :) - m);
        Qp(i, :) = e / sum(e);
    end
    phiX = max(Qp(:,2) + Qp(:,4), Qp(:,1) + Qp(:,3));   % confidence: X present vs not
    phiZ = max(Qp(:,3) + Qp(:,4), Qp(:,1) + Qp(:,2));   % confidence: Z present vs not

    %% --- Reliability order, ascending: least reliable first ---
    relKey = zeros(2*C, 2);
    relKey(1:C,     1) = ell(:);   relKey(1:C,     2) = phiX(:);   % X-bits
    relKey(C+1:2*C, 1) = ell(:);   relKey(C+1:2*C, 2) = phiZ(:);   % Z-bits
    [~, order] = sortrows(relKey, [1 2]);

    %% --- M such that mod(M*Err_b',2) == S ---
    M      = [H_css(:, C+1:2*C), H_css(:, 1:C)];
    Mperm  = mod(M(:, order), 2);
    Eperm0 = Err_b_bp(order);

    %% --- GF(2) Gaussian elimination ---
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
        pivotCols(end+1) = col; 
        if rank == R, break; end
    end

    if isempty(pivotCols)
        success = false; Err_b_out = Err_b_bp; return;
    end

    freeCols = setdiff(1:2*C, pivotCols);
    zp = Aug(1:rank, end);
    A  = Aug(1:rank, freeCols);

    xfree_base = Eperm0(freeCols);

    %% --- OSD-0 solution ---
    xpivot_base = mod(zp' + mod(xfree_base * A', 2), 2);
    best = zeros(1, 2*C);
    best(pivotCols) = xpivot_base;
    best(freeCols)  = xfree_base;
    bestW = qubit_weight(best, C);

    %% --- OSD-w: exhaustive weight-<=w flips over the free set ---
    nFree = numel(freeCols);
    searchIdx = 1:nFree;
    if ~isempty(lambda) && lambda < nFree
        searchIdx = 1:lambda;
    end

    for k = 1:w
        nS = numel(searchIdx);
        if nchoosek(nS, k) > 2e6
            warning('osd4_decode: skipping order-%d search (%d choose %d too large); consider setting ''lambda''.', ...
                     k, nS, k);
            continue;
        end
        combs = nchoosek(searchIdx, k);
        for c = 1:size(combs, 1)
            xfree = xfree_base;
            xfree(combs(c, :)) = 1 - xfree(combs(c, :));
            xpivot = mod(zp' + mod(xfree * A', 2), 2);
            cand = zeros(1, 2*C);
            cand(pivotCols) = xpivot;
            cand(freeCols)  = xfree;
            wgt = qubit_weight(cand, C);
            if wgt < bestW
                bestW = wgt;
                best  = cand;
            end
        end
    end

    Err_b_out = zeros(1, 2*C);
    Err_b_out(order) = best;   % undo the reliability permutation

    Til_S = mod(H_css * [Err_b_out(C+1:2*C), Err_b_out(1:C)]', 2);
    success = all(S == Til_S);
end


function wgt = qubit_weight(bitvec, C)
    % Pauli weight: a qubit counts once if its X-bit OR Z-bit is set.
    Xp = bitvec(1:C);
    Zp = bitvec(C+1:2*C);
    wgt = sum(Xp | Zp);
end