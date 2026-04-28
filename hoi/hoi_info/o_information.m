function Omega = o_information(X, Hfun, logbase)
% O-information Omega(X) = TC(X) - DTC(X)
% X: [N x d] samples, columns are variables
% Hfun: function handle, Hfun(Y, logbase) -> entropy of columns in Y
% logbase: 2 for bits, exp(1) for nats (default: 2)

if nargin < 2 || isempty(Hfun)
    Hfun = @entropy_gc; % default: Gaussian-copula entropy (provided below)
end
if nargin < 3 || isempty(logbase)
    logbase = 2;
end

TC  = total_correlation(X, Hfun, logbase);
DTC = dual_total_correlation(X, Hfun, logbase);
Omega = TC - DTC;
end


