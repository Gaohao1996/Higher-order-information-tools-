function X = expandVar(v)
% expandVar 把变量展开成估计器可用的连续矩阵
% linear: 原样
% phase : [cos(phi), sin(phi)]
    switch v.kind
        case 'linear'
            X = v.data;
        case 'phase'
            X = [cos(v.data), sin(v.data)];
        otherwise
            error('expandVar: unknown kind %s', v.kind);
    end
end


