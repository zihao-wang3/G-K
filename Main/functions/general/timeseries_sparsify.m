function x_new = timeseries_sparsify(x, spar_dim, interval)
size_x = size(x);
dim = length(size_x);
% 检查dim是否在合法范围内
if spar_dim < 1 || spar_dim > length(size_x)
    error('阿弥诺斯，你稀疏了个什么（恼）');
end

switch dim
    case 2
        index = 1:interval:size_x(spar_dim);
        size_x_new = size_x; size_x_new(spar_dim) = ceil(size_x(spar_dim)/interval);
        switch spar_dim
            case 1
                x_new = x(index,:);
            case 2
                x_new = x(:,index);
        end
    otherwise
        % n维的情形可能存在问题，以后再改
        % 计算新的维度大小
        new_dims = size_x;
        new_dims(spar_dim) = ceil(size_x(spar_dim) / interval);

        % 初始化新的数组
        x_new = zeros(new_dims);

        % 计算步长
        step = 1:interval:size_x(dim);

        % 复制数据到新的数组
        indices = cell(1, length(size_x)); % 初始化索引数组
        for i = 1:length(indices)
            indices{i} = 1:size_x(i);
        end
        indices{dim} = step; % 设置指定维度的索引

        % 使用ndgrid来生成所有维度的索引
        [indices{:}] = ndgrid(indices{:});

        % 复制数据
        x_new = x(indices{:});

end


end
%  ......................我佛慈悲......................
%                        _oo0oo_
%                       o8888888o
%                       88" . "88
%                       (| -_- |)
%                       0\  =  /0
%                     ___/`---'\___
%                   .' \\|     |// '.
%                  / \\|||  :  |||// \
%                 / _||||| -卍-|||||- \
%                |   | \\\  -  /// |   |
%                | \_|  ''\---/''  |_/ |
%                \  .-\__  '-'  ___/-. /
%              ___'. .'  /--.--\  `. .'___
%           ."" '<  `.___\_<|>_/___.' >' "".
%          | | :  `- \`.;`\ _ /`;.`/ - ` : | |
%          \  \ `_.   \_ __\ /__ _/   .-` /  /
%      =====`-.____`.___ \_____/___.-`___.-'=====
%                        `=---='
%
% ..................佛祖开光，永无BUG...................