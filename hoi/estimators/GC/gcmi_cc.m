function I = gcmi_cc(x, y, biascorrect, demeaned,cov)
% GCMI_CC Gaussian-Copula Mutual Information between two continuous variables.
%   I = gcmi_cc(x,y) returns the MI between two (possibly multidimensional)
%   continuous variables, x and y, estimated via a Gaussian copula.
%   If x and/or y are multivariate rows must correspond to samples, columns
%   to dimensions/variables. (Samples first axis) 
%   This provides a lower bound to the true MI value.

% if isstruct(x) && isfield(x,'data') && isfield(x,'kind') && ischar(x.kind)
%     if any(strcmpi(x.kind, {'phase','linear'}))
%         x = expandVar(x);
%     end
% end
% if isstruct(y) && isfield(y,'data') && isfield(y,'kind') && ischar(x.kind)
%     if any(strcmpi(y.kind, {'phase','linear'}))
%         y = expandVar(y);
%     end
% end

if isstruct(x) && isfield(x,'data') && isfield(x,'kind')
    x = expandVar(x);
end
if isstruct(y) && isfield(y,'data') && isfield(y,'kind')
    y = expandVar(y);
end


% ensure samples first axis for vectors
if isvector(x)
    x = x(:);
end
if isvector(y)
    y = y(:);
end
if ndims(x)~=2 || ndims(y)~=2
    error('gcmi_cc: input arrays should be 2d')
end
Ntrl = size(x,1);
Nvarx = size(x,2);
Nvary = size(y,2);

if size(y,1) ~= Ntrl
    error('gcmi_cc: number of trials do not match')
end

% check for repeated values
for xi=1:Nvarx
    if length(unique(x(:,xi)))./Ntrl < 0.9
        warning('Input x has more than 10% repeated values.')
        break
    end
end
for yi=1:Nvary
    if length(unique(y(:,yi)))./Ntrl < 0.9
        warning('Input y has more than 10% repeated values.')
        break
    end
end

% copula normalisation
cx = copnorm(x);
cy = copnorm(y);

% default option values
if nargin<3
    biascorrect = true; % (biascorrect = true) necessary for TE based CMI calculation (samples are less and embedding dimension is also large)
end
if nargin<4
    demeaned = false; % (demeaned = false)demeaned is recommended as the mean of GC is not always 0 especially in the scenario of TE calculation
end
if nargin<5
    cov = true; 
    % cov = true when the covariance matrix is ill conditioned, choose cov = false to use shrinkage covariance  
    % (covariance matrix is not positive define matrix)
end

% parametric Gaussian MI
I = mi_gg(cx,cy,biascorrect,demeaned,cov);

