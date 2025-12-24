function g_out = vec_field_2_koorn_vec_field_tv(N,dim,fhandle,y,t,tau_max,tau_fixed,tau_varying,parameters,varargin)
%   本函数将原始方程的向量场变为Koornwinder多项式的向量场（不含导数算子嗷）
%   多时滞、可时变
%   N为Koornwinder多项式约化阶数
%   dim为原始向量场维数
%   f(t,x(t),parameters,x(t-tau_1),...,x(t-tau_k),x(t-tau_1(t)),...,x(t-tau_l(t)))为原始向量场
%   换言之，有k个固定时滞以及l个时变时滞
%   y为自变量
%   t为当前时间
%   parameters为可选参数，一般认为是原始向量场中的参数
%   可以选择函数工作模式，即可以选择：
%   1、函数内计算K多项式两点的值，2、读取预先计算好的K多项式两点值。

%使用方法基本为：
%   vec_field_2_koorn_vec_field(N,dim,fhandle,y,t,tau,parameters)
%   vec_field_2_koorn_vec_field(N,dim,fhandle,y,t,tau,parameters,'unassigned')
%   vec_field_2_koorn_vec_field(N,dim,fhandle,y,t,tau,parameters,'assigned_all',vec_koorn)

%   注意：由于编程方面的问题，当固定时滞和时变时滞有任一种大于一个时，就应当将自变量写成矩阵的形式
%   fhandle( t, x(t), parameters, [x(t-tau_1),...,x(t-tau_k)], [x(t-tau_1(t)),...,x(t-tau_l(t))] )
switch nargin
    case 9
        Mode = 'unassigned';
    case 10
        switch varargin{1}
            case 'unassigned'
                Mode = 'unassigned';
            case 'assigned_all'
                error('阿弥诺斯，使用assigned_all模式，你得提供Koornwinder多项式')
            otherwise
                error('阿弥诺斯，未知模式')
        end
    case 11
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

fixed_num = length(tau_fixed);
varying_num = length(tau_varying);
x_fixed = zeros(dim,fixed_num);
x_varying = zeros(dim,varying_num);
switch Mode
    case 'unassigned'
        Koorn_now = zeros(dim,N*dim);
        Koorn_fixed = zeros(dim,N*dim,fixed_num);
        Koorn_varying = zeros(dim,N*dim,varying_num);
        g_out = zeros(N*dim,1);
        for j = 1:N*dim
            Koorn_now(:,j) = vec_koornwinder(dim,j,1);
            if fixed_num == 1
                Koorn_fixed(:,j) = vec_koornwinder(dim,j,1-2*tau_fixed/tau_max);
            else
                for k = 1:fixed_num
                    Koorn_fixed(:,j,k) = vec_koornwinder(dim,j,1-2*tau_fixed(k)/tau_max);
                end
            end
            if varying_num == 1
                tau_varying_now = tau_varying(t);
                Koorn_varying(:,j) = vec_koornwinder(dim,j,1-2*tau_varying_now/tau_max);
            else
                for l = 1:varying_num
                    tau_varying_now = tau_varying(t);
                    Koorn_varying(:,j,l) = vec_koornwinder(dim,j,1-2*tau_varying_now(l)/tau_max);
                end
            end
        end
        for j = 1:N*dim
            x_now = Koorn_now*y;
            if fixed_num == 1
                x_fixed = Koorn_fixed*y;
            else
                for k = 1:fixed_num
                    x_fixed(:,k) = Koorn_fixed(:,:,k)*y;
                end
            end
            if varying_num == 1
                x_varying = Koorn_varying*y;
            else
                for l = 1:varying_num
                    x_varying(:,l) = Koorn_varying(:,:,l)*y;
                end
            end
            tmp = 1/K_norm(jq(dim,j))^2*fhandle(t,x_now,parameters,x_fixed,x_varying);
            g_out(j,1) = tmp(jr(dim,j));
        end
    case 'assigned_all' %这一功能暂未实现，主要障碍在于时变时滞，此情形代码暂时和unassigned完全一致
        Koorn_now = zeros(dim,N*dim);
        Koorn_fixed = zeros(dim,N*dim,fixed_num);
        Koorn_varying = zeros(dim,N*dim,varying_num);
        g_out = zeros(N*dim,1);
        for j = 1:N*dim
            Koorn_now(:,j) = vec_koornwinder(dim,j,1);
            if fixed_num == 1
                Koorn_fixed(:,j) = vec_koornwinder(dim,j,1-2*tau_fixed/tau_max);
            else
                for k = 1:fixed_num
                    Koorn_fixed(:,j,k) = vec_koornwinder(dim,j,1-2*tau_fixed(k)/tau_max);
                end
            end
            if varying_num == 1
                Koorn_varying(:,j) = vec_koornwinder(dim,j,1-2*tau_varying(t)/tau_max);
            else
                for l = 1:varying_num
                    tau_varying_now = tau_varying(t);
                    Koorn_varying(:,j,l) = vec_koornwinder(dim,j,1-2*tau_varying_now(l)/tau_max);
                end
            end
        end
        for j = 1:N*dim
            x_now = Koorn_now*y;
            if fixed_num == 1
                x_fixed = Koorn_fixed*y;
            else
                for k = 1:fixed_num
                    x_fixed(:,k) = Koorn_fixed(:,:,k)*y;
                end
            end
            if varying_num == 1
                x_varying = Koorn_varying*y;
            else
                for l = 1:varying_num
                    x_varying(:,l) = Koorn_varying(:,:,l)*y;
                end
            end
            tmp = 1/K_norm(jq(dim,j))^2*fhandle(t,x_now,parameters,x_fixed,x_varying);
            g_out(j,1) = tmp(jr(dim,j));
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