function v = mkVar(name, data, kind)
% mkVar 统一变量对象
% name: string
% data: [N x d] 原始数据（相位时 d=1，连续变量可 d>=1）
% kind: 'linear' | 'phase'
    if nargin < 3, kind = 'linear'; end
    v = struct();
    v.name = name;
    v.kind = lower(kind);
    v.data = data;        % 原始表示
end

