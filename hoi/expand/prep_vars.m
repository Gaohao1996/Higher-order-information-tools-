% function X = prep_vars(X, spec)
% % X:    [N x d] 输入
% % spec: struct，控制是否相位、以及是否做copnorm等
% %
% % spec.type: 'linear' | 'phase'
% % spec.copnorm: true/false  (可选)
% % spec.demean: true/false   (可选)
% 
%     if nargin < 2 || ~isfield(spec,'type'); spec.type = 'linear'; end
% 
%     switch lower(spec.type)
%         case 'phase'
%             X = [cos(X), sin(X)];
%         case 'linear'
%             % do nothing
%         otherwise
%             error('prep_vars: unknown spec.type');
%     end
% 
%     if isfield(spec,'demean') && spec.demean
%         X = X - mean(X,1);
%     end
% 
%     if isfield(spec,'copnorm') && spec.copnorm
%         X = copnorm(X);
%     end
% end

function Xo = prep_vars(X, spec)
% X: [N x d] 任意矩阵（可以是原始、也可以是嵌入后）
% spec.mode: 'linear' | 'phase' | 'phase_amp' (预留)
    if nargin < 2 || isempty(spec)
        spec = struct('mode','linear');
    end
    if ~isfield(spec,'mode') || isempty(spec.mode)
        spec.mode = 'linear';
    end

    switch lower(spec.mode)
        case 'linear'
            Xo = X;

        case 'phase'
            Xo = [cos(X), sin(X)];

        case 'phase_amp'
            % 预留：相位+幅度联合（例：返回 [amp, cos, sin]）
            % 你未来只要在这里定义 amp 的提取方式即可
            % 这里先给一个简单占位：如果 spec.amp 已传入则拼接
            if isfield(spec,'amp') && ~isempty(spec.amp)
                Xo = [spec.amp, cos(X), sin(X)];
            else
                error('prep_vars: phase_amp requires spec.amp');
            end

        otherwise
            error('prep_vars: unknown spec.mode=%s', spec.mode);
    end
end