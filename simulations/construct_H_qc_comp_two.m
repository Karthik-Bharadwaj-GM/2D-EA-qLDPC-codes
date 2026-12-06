function [H, H_parent, H_x, H_z, a_vals, b_vals] = construct_H_qc_comp_two(p, c, b, h, w1xp, w2xp)
% CONSTRUCT_H_QC_COMP_TWO  Parity-check tensor of the QC quantum LDPC code.
%
%   The parent tensor stacks c x b x h blocks (each p x p x p) along the
%   i, j, k axes (i = right, j = depth, k = up). H_x takes the first w1xp
%   k-blocks and H_z the next w2xp k-blocks (p rows per k-block), and
%
%       H = [H_x  0 ;
%            0   H_z].
%
%   w1xp and w2xp count single k-blocks (p rows each). In the paper, w1 and w2 count
%   block layers of p such blocks, so w1xp = w1*p and w2xp = w2*p.
%
%   Inputs
%     p        block size
%     c, b, h  number of blocks along i, j, k (h blocks give h*p rows)
%     w1xp, w2xp   number of k-blocks of H_x and H_z
%
%   Constraints: (c-1)*(h/p - 1) < p and (b-1)*(h/p - 1) < p.
%
%   Outputs
%     H              block-diagonal tensor, (w1xp+w2xp)*p x 2*c*p x b*p
%     H_parent       parent tensor, h*p x c*p x b*p
%     H_x, H_z       (w1xp*p) x (c*p) x (b*p) and (w2xp*p) x (c*p) x (b*p)
%     a_vals, b_vals shift values over the block grid, size h x c x b

    if nargin < 6
        error('construct_H_qc_comp_two:missingArgs', 'p, c, b, h, w1xp and w2xp must be specified.');
    end
    if p < 1 || c < 1 || b < 1 || h < 1
        error('construct_H_qc_comp_two:invalidDims', 'p, c, b, h must each be >= 1.');
    end
    if (c-1)*(h/p - 1) >= p
        error('construct_H_qc_comp_two:invalidC', ...
            '(c-1)*(h/p-1) must be < p (got %.6f, p=%d).', (c-1)*(h/p-1), p);
    end
    if (b-1)*(h/p - 1) >= p
        error('construct_H_qc_comp_two:invalidB', ...
            '(b-1)*(h/p-1) must be < p (got %.6f, p=%d).', (b-1)*(h/p-1), p);
    end

    n    = c*p*b*p;
    k    = n - (w1xp + w2xp)*p;
    rate = k / n;
    fprintf('construct_H_qc_comp_two: p=%d, c=%d, b=%d, h=%d, w1xp=%d, w2xp=%d\n', p, c, b, h, w1xp, w2xp);
    fprintf('  n = %d, k = %d, rate = k/n = %.6f\n', n, k, rate);

    [H_parent, a_vals, b_vals] = build_parent_tensor(p, c, b, h, @a_shift, @b_shift);

    H_x = extract_block_layers(H_parent, p, 0,  w1xp);
    H_z = extract_block_layers(H_parent, p, w1xp, w2xp);

    % assemble H = [H_x 0; 0 H_z]
    n_blk_x = w1xp * p;
    n_blk_z = w2xp * p;
    n_col   = c * p;
    n_page  = b * p;

    H = zeros(n_blk_x + n_blk_z, 2 * n_col, n_page);
    H(1:n_blk_x,                   1:n_col,         :) = H_x;
    H(n_blk_x+1:n_blk_x+n_blk_z,   n_col+1:2*n_col, :) = H_z;
end

%% Parent tensor of c x b x h blocks along i, j, k
function [H_parent, a_vals, b_vals] = build_parent_tensor(p, c, b, h, a_func, b_func)
    I_3d = zeros(p, p, p);
    for i1 = 1:p
        for i2 = 1:p
            for i3 = 1:p
                if (i1 + i2 == p+1) && (i2 == i3)
                    I_3d(i1, i2, i3) = 1;
                end
            end
        end
    end

    H_parent = zeros(h*p, c*p, b*p);
    a_vals   = zeros(h, c, b);
    b_vals   = zeros(h, c, b);

    for rc = 0:h-1
        for cc = 0:c-1
            for pc = 0:b-1
                [iu, ju, ku] = matlab2user_idx(rc+1, cc+1, pc+1, h);

                aval = a_func(iu, ju, ku, p);
                bval = b_func(iu, ju, ku, p);
                a_vals(rc+1, cc+1, pc+1) = aval;
                b_vals(rc+1, cc+1, pc+1) = bval;

                block = Q(P(I_3d, aval), bval);
                H_parent(rc*p+(1:p), cc*p+(1:p), pc*p+(1:p)) = block;
            end
        end
    end
end

%% `count` consecutive k-blocks (0-indexed start), p rows each
function Blk = extract_block_layers(H_parent, p, start_block, count)
    Blk = H_parent(start_block*p + 1 : (start_block+count)*p, :, :);
end

%% Index conversion: MATLAB (row, col, page) -> user (i, j, k)
function [i, j, k] = matlab2user_idx(row, col, page, N_up)
    i = col - 1;
    j = page - 1;
    k = N_up - row;
end

%% Shift equations
function val = a_shift(i, j, k, p)
    val = mod(k + floor(k/p)*(i+j), p);
end

function val = b_shift(i, j, k, p)
    val = mod(floor(k/p)*i, p);
end

function T = P(I_3d, a)
    T = circshift(I_3d, [0, a, 0]);
end

function T = Q(I_3d, b)
    T = circshift(I_3d, [0, 0, b]);
end
