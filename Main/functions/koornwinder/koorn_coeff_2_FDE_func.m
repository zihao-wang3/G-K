function x = koorn_coeff_2_FDE_func(t,y,dim,N,varargin)
%此函数将提供的Koornwinder约化后得到的系数恢复为L^2空间中的一段函数
%输入为一小段历史时间t，约化后系数y（为(dim*N) * 1矩阵）或约化后系数组y（为(dim*N) * size(y,2) 矩阵），维数dim，约化阶数N，
%输出为函数列（为dim * length(tau)矩阵）函数阵（dim*length(tau)*size(y,2)高维数组）
%241111更新：可以选择函数工作模式，即可以选择：
% 1、计算K多项式并积分，2、读取全部K多项式并积分。

%使用方法基本为：
%koorn_coeff_2_FDE_func(t,y,dim,N)
%koorn_coeff_2_FDE_func(t,y,dim,N,'unassigned')
%koorn_coeff_2_FDE_func(t,y,dim,N,'assigned_all',koorn_poly_all)

switch nargin
    case 4
        Mode = 'unassigned';
    case 5
        switch varargin{1}
            case 'unassigned'
                Mode = 'unassigned';
            case 'assigned_all'
                error('阿弥诺斯，使用assigned_all模式，你得提供Koornwinder多项式')
            otherwise
                error('阿弥诺斯，未知模式')
        end
    case 6
        switch varargin{1}
            case 'unassigned'
                error('阿弥诺斯，使用unassigned模式，不必提供额外参数')
            case 'assigned_all'
                Mode = 'assigned_all';
            otherwise
                error('阿弥诺斯，未知模式')
        end
    otherwise
        error('阿弥诺斯，参数过多或过少');
end

tau = t(end) - t(1);
x = zeros(dim,length(t),size(y,2));

switch Mode
    case 'unassigned'
        koorn_poly_all = zeros(N,length(t));
        for n = 0:N-1
            koorn_poly_all(n+1,:) = rescaled_koornwinder(tau,n,t);
        end
        for k = 1:size(y,2)
            yk_reshaped = reshape(y(:,k),dim,N);
            x(:,:,k) = yk_reshaped*koorn_poly_all(1:N,:);
        end
    case 'assigned_all'
        koorn_poly_all = varargin{2};
        for k = 1:size(y,2)
            yk_reshaped = reshape(y(:,k),dim,N);
            x(:,:,k) = yk_reshaped*koorn_poly_all(1:N,:);
        end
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