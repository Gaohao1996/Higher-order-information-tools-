function Omega = o_info_vars(vList, Hgc, doCopnorm)
% vList: cell array of Var
    if nargin < 3, doCopnorm = true; end
    n = numel(vList);
    if n < 3, error('Oinfo_vars needs at least 3 variables'); end

    % 展开每个块
    Xcell = cell(1,n);
    for i = 1:n
        Xcell{i} = expandVar(vList{i});
        if doCopnorm
            Xcell{i} = copnorm(Xcell{i});
        end
    end

    % H(all)
    Xall = cat(2, Xcell{:});
    Hall = Hgc(Xall);

    % sum H(Vi)
    sumHi = 0;
    for i = 1:n
        sumHi = sumHi + Hgc(Xcell{i});
    end

    % sum H(all except i)
    sumH_minus_i = 0;
    for i = 1:n
        Xm = [];
        for j = 1:n
            if j ~= i
                Xm = [Xm, Xcell{j}];
            end
        end
        sumH_minus_i = sumH_minus_i + Hgc(Xm);
    end

    Omega = (n-2)*Hall + sumHi - sumH_minus_i;
end


