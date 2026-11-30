function Q = generate_semi_unitary_matrix(d_k, r)
    % 生成随机矩阵 d_k x r
    A = randn(d_k, r);
    
    % 进行 QR 分解
    [Q, R] = qr(A); % This case default assume d_k >> r so could let A_k be semi-orthogonal
    
    % 如果需要列的长度为 1，可以标准化每一列
    for i = 1:r
        if norm(Q(:,i)) ~= 0
            Q(:,i) = Q(:,i) / norm(Q(:,i));
        end
    end
    Q = Q(:,1:r);
end