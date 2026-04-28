function I = mi_ksg(X, Y, opts)
%MI_KSG  KSG kNN mutual information estimator I(X;Y) for continuous variables.
%
%   I = mi_ksg(X, Y, opts)
%
% Inputs
%   X: [N x dx]
%   Y: [N x dy]
%   opts.k (default 4) : number of neighbors
%   opts.zscore (default false): zscore each column of X,Y
%   opts.eps (default 1e-15): small subtraction from radius to implement open ball
%   opts.metric (default 'chebychev'): distance metric, MUST be 'chebychev' for standard KSG
%
% Output
%   I: scalar (nats). Convert to bits: I / log(2)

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

    N = size(X,1);
    assert(size(Y,1)==N, 'X and Y must have same number of rows (samples).');

    if opts.zscore
        X = zscore(X);
        Y = zscore(Y);
    end

    XY = [X Y];

    % Distance to k-th neighbor in joint space (Chebyshev)
    % Use K+1 because the nearest neighbor is the point itself at distance 0.
    [~, D] = knnsearch(XY, XY, 'K', opts.k+1, 'Distance', opts.metric);
    eps_joint = D(:, end) - opts.eps;   % open ball radius

    % Count neighbors within eps in marginals (exclude self)
    nx = local_count_within_radius(X, eps_joint, opts.metric) - 1;
    ny = local_count_within_radius(Y, eps_joint, opts.metric) - 1;

    k = opts.k;

    % KSG estimator (nats)
    I = psi(k) + psi(N) - mean(psi(nx+1) + psi(ny+1));
end


function c = local_count_within_radius(A, r, metric)
% Count points within radius r(i) around each row i in A, using given metric.
    N = size(A,1);
    % rangesearch accepts per-query radius as cell output; loop is simplest & stable.
    c = zeros(N,1);
    for i = 1:N
        idx = rangesearch(A, A(i,:), r(i), 'Distance', metric);
        c(i) = numel(idx{1});
    end
end

