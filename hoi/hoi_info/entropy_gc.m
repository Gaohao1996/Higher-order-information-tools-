function H = entropy_gc(x, biascorrect, demeaned, logbase)
% Gaussian (copula-normalized) entropy estimator
% x: [N x d]
% returns differential entropy of x
% biascorrect is recommended (true)
% demeanded is recomended (flase)
% logbase:2(bits); exp(1) (nats)
if nargin < 2 || isempty(biascorrect)
    biascorrect = true;
end
if nargin < 3 || isempty(demeaned)
    demeaned = false;
end
if nargin < 4 || isempty(logbase)
    logbase = 2;  % bits
end

if isvector(x)
    x = x(:);
end

Ntrl = size(x,1);
Nvar = size(x,2);

if ~demeaned
    x = bsxfun(@minus, x, mean(x,1));
end

% covariance
C = (x' * x) / (Ntrl - 1);
C = (C + C') / 2;  % safety

chC = chol(C);

% entropy core term
H = sum(log(diag(chC)));

% bias correction (same as mi_gg)
if biascorrect
    ln2 = log(2);
    psiterms = psi((Ntrl - (1:Nvar))/2) / 2;
    dterm = (ln2 - log(Ntrl-1)) / 2;
    H = H - Nvar*dterm - sum(psiterms);
end

% convert to bits / nats
H = H / log(logbase);
end
