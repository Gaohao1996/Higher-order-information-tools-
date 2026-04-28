function DTC = dual_total_correlation(X, Hfun, logbase)
% DTC(X) = sum_i H(X^{-i}) - (d-1)H(X)
% X^{-i}: all variables except i

[N, d] = size(X);
if d < 2
    DTC = 0;
    return;
end

H_joint = Hfun(X, logbase);

H_loo_sum = 0; % leave-one-out joint entropies
for i = 1:d
    idx = true(1, d);
    idx(i) = false;
    H_loo_sum = H_loo_sum + Hfun(X(:, idx), logbase);
end

DTC = H_loo_sum - (d - 1) * H_joint;
end

