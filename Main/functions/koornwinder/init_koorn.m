function [koorn_poly_all,vec_koorn] = init_koorn(dim,N,t,varargin)
% INIT_KOORN 该函数初始化Galerkin-Koornwinder约化所需的向量和数值
% 需要输入维数dim，Koornwinder约化阶数N，时间向量t
% 该函数输出Koornwinder多项式以及其在1和-1处的值
% koorn_poly_all为 N*length(t) 矩阵
% vec_koorn为 dim * N*dim * 2 高维数组，第一页为1处的值，第二页为-1处的值
% 用法：[koorn_poly_all,vec_koorn] = init_koorn(dim,N,t)

% 20250419更新：针对多时滞情景编写了初始化功能，可假定存在k个固定时滞
% vec_koorn变量有所改变，输出的vec_koorn每页表示尺度化Koornwinder多项式在tau_i处的值
% vec_koorn为 dim * N*dim * k+1 高维数组，每页如下所示:
% Page     1     2     3    ...    1+k     1+k+1    ...    1+k+l
% Delay    0   tau_1 tau_2  ...   tau_k   tau_1(t)  ...   tau_l(t)
% 用法：[koorn_poly_all,vec_koorn] = init_koorn(dim,N,t,[tau_1,...,tau_k])

switch nargin
    case 3
        Mode = 'single';
    case 4
        Mode = 'multiple';
    otherwise
        error('最多只有四个变量，第四个变量以向量形式填写你的所有时滞')
end

switch Mode
    case 'single'
        tau = t(end) - t(1);
        koorn_poly_all = zeros(N,length(t));
        parfor n = 0:N-1
            koorn_poly_all(n+1,:) = rescaled_koornwinder(tau,n,t);
        end

        vec_koorn = zeros(dim,N*dim,2);
        parfor n = 1:N*dim
            vec_koorn(:,n,1) = vec_koornwinder(dim,n,1);
        end
        parfor n = 1:N*dim
            vec_koorn(:,n,2) = vec_koornwinder(dim,n,-1);
        end

    case 'multiple'
        tau_max = t(end) - t(1);
        relative_tau = 1/tau_max .* varargin{1};
        tau_num = length(relative_tau);
        koorn_poly_all = zeros(N,length(t));
        parfor n = 0:N-1
            koorn_poly_all(n+1,:) = rescaled_koornwinder(tau_max,n,t);
        end

        vec_koorn = zeros(dim,N*dim,tau_num + 1);
        for n = 1:N*dim
            vec_koorn(:,n,1) = vec_koornwinder(dim,n,1);
            for k = 1:tau_num
                vec_koorn(:,n,k+1) = vec_koornwinder(dim,n,1-2*relative_tau(k));
            end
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
