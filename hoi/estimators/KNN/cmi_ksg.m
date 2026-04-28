function I = cmi_ksg(X, Y, Z, opts)
%CMI_KSG  kNN conditional mutual information estimator I(X;Y|Z).
%
%   I = cmi_ksg(X, Y, Z, opts)
%
% Inputs
%   X: [N x dx]
%   Y: [N x dy]
%   Z: [N x dz] (can be [] for unconditional -> calls MI)
%   opts.k (default 4)
%   opts.zscore (default false)
%   opts.eps (default 1e-15)
%   opts.metric (default 'chebychev')
%
% Output
%   I: scalar (nats). Convert to bits: I / log(2)
%
% Reference form (Frenzel & Pompe / KSG-style):
%   I = psi(k) - <psi(n_xz+1) + psi(n_yz+1) - psi(n_z+1)>.
% with neighborhood radius from k-th neighbor in joint (x,y,z).

    if nargin < 3 || isempty(Z)
        Z = [];
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end

    if ~isfield(opts,'k'),        opts.k = 4; end
    if ~isfield(opts,'zscore'),   opts.zscore = false; end
    if ~isfield(opts,'eps'),      opts.eps = 1e-15; end
    if ~isfield(opts,'metric'),   opts.metric = 'chebychev'; end

    if isempty(Z)
        I = mi_ksg(X, Y, opts);
        return;
    end

    N = size(X,1);
    assert(size(Y,1)==N && size(Z,1)==N, 'X,Y,Z must have same N rows.');

    if opts.zscore
        X = zscore(X);
        Y = zscore(Y);
        Z = zscore(Z);
    end

    XYZ = [X Y Z];
    XZ  = [X Z];
    YZ  = [Y Z];

    % Distance to k-th neighbor in joint space (Chebyshev)
    [~, D] = knnsearch(XYZ, XYZ, 'K', opts.k+1, 'Distance', opts.metric);
    eps_joint = D(:, end) - opts.eps;

    % Count neighbors in subspaces within eps_joint (exclude self)
    nxz = local_count_within_radius(XZ, eps_joint, opts.metric) - 1;
    nyz = local_count_within_radius(YZ, eps_joint, opts.metric) - 1;
    nz  = local_count_within_radius(Z,  eps_joint, opts.metric) - 1;

    k = opts.k;

    % CMI estimator (nats)
    I = psi(k) - mean( psi(nxz+1) + psi(nyz+1) - psi(nz+1) );
end


function c = local_count_within_radius(A, r, metric)
    N = size(A,1);
    c = zeros(N,1);
    for i = 1:N
        idx = rangesearch(A, A(i,:), r(i), 'Distance', metric);
        c(i) = numel(idx{1});
    end
end

