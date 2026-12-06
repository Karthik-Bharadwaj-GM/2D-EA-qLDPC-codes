function H_flat = flatten_H_sc(H, p)
    % FLATTEN_H_TENSOR Flattens a 3D block tensor into a 2D matrix:
    % block-column-major (width p), then depth-layer order within each
    % block column.
    %
    % Syntax:
    %   H_flat = flatten_H_tensor(H, p)
    %
    % Input:
    %   H - 3D tensor (rows x width x depth)
    %   p - block width used for block-column partitioning
    %
    % Output:
    %   H_flat - flattened 2D array

    depth = size(H, 3);
    width = size(H, 2);
    num_blockcols = width / p;

    H_flat = zeros(size(H,1), width*depth);
    col = 0;
    for bc = 1:num_blockcols
        col_idx = (bc-1)*p + (1:p);
        for lay = 1:depth
            H_flat(:, col+1:col+p) = H(:, col_idx, lay);
            col = col + p;
        end
    end
end