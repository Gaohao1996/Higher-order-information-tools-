function S = s_information(X, Hfun, logbase)
% S-information S(X) = TC(X) + DTC(X)


if nargin < 2 || isempty(Hfun)
    Hfun = @entropy_gc;
end
if nargin < 3 || isempty(logbase)
    logbase = 2;
end

TC  = total_correlation(X, Hfun, logbase);
DTC = dual_total_correlation(X, Hfun, logbase);
S = TC + DTC;
end

