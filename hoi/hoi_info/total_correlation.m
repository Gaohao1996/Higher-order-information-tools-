function TC = total_correlation(X, Hfun, logbase)
% TC(X) = sum_i H(X_i) - H(X)

[N, d] = size(X);
if d < 2
    TC = 0;
    return;
end

H_joint = Hfun(X, logbase);

H_marg_sum = 0;
for i = 1:d
    H_marg_sum = H_marg_sum + Hfun(X(:, i), logbase);
end

TC = H_marg_sum - H_joint;
end
