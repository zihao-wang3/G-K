function g_out = vec_field_2_koorn_vec_field(N,dim,fhandle,y,t,tau,parameters,varargin)
%   本函数将原始方程的向量场变为Koornwinder多项式的向量场（不含导数算子嗷）
%   单时滞、非时变
%   N为Koornwinder多项式约化阶数
%   dim为原始向量场维数
%   fhandle(t,x(t),x(t-tau),int(x(s),t-tau,t),parameters)为原始向量场
%   y为自变量
%   t为时间
%   parameters为可选参数，一般认为是原始向量场中的参数
%241009更新：可以选择函数工作模式，即可以选择：
% 1、函数内计算K多项式两点的值，2、读取预先计算好的K多项式两点值。

%使用方法基本为：
%vec_field_2_koorn_vec_field(N,dim,fhandle,y,t,tau,parameters)
%vec_field_2_koorn_vec_field(N,dim,fhandle,y,t,tau,parameters,'unassigned')
%vec_field_2_koorn_vec_field(N,dim,fhandle,y,t,tau,parameters,'assigned_all',vec_koorn)
switch nargin
    case 7
        Mode = 'unassigned';
    case 8
        switch varargin{1}
            case 'unassigned'
                Mode = 'unassigned';
            case 'assigned_all'
                error('阿弥诺斯，使用assigned_all模式，你得提供Koornwinder多项式')
            otherwise
                error('阿弥诺斯，未知模式')
        end
    case 9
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

switch Mode
    case 'unassigned'
        g_out = zeros(N*dim,1);
        Koorn_1 = zeros(dim,N*dim);
        Koorn_2 = zeros(dim,N*dim);
        Koorn_3 = zeros(dim,N*dim);
        for j = 1:N*dim
            Koorn_1(:,j) = vec_koornwinder(dim,j,1);
            Koorn_2(:,j) = vec_koornwinder(dim,j,-1);
            Koorn_3(:,j) = (2*(jq(dim,j)==0)-1)*vec_koornwinder(dim,j,1);
        end
        for j = 1:N*dim
            a = Koorn_1*y;
            b = Koorn_2*y;
            c = tau*Koorn_3*y;
            tmp = 1/K_norm(jq(dim,j))^2*fhandle(t,a,b,c,parameters);
            g_out(j,1) = tmp(jr(dim,j));
        end
    case 'assigned_all'
        vec_koorn = varargin{2};
        g_out = zeros(N*dim,1);
        Koorn_1 = zeros(dim,N*dim);
        Koorn_2 = zeros(dim,N*dim);
        Koorn_3 = zeros(dim,N*dim);
        for j = 1:N*dim
            Koorn_1(:,j) = vec_koorn(:,j,1);
            Koorn_2(:,j) = vec_koorn(:,j,2);
            Koorn_3(:,j) = (2*(jq(dim,j)==0)-1)*vec_koorn(:,j,1);
        end
        for j = 1:N*dim
            a = Koorn_1*y;
            b = Koorn_2*y;
            c = tau*Koorn_3*y;
            tmp = 1/K_norm(jq(dim,j))^2*fhandle(t,a,b,c,parameters);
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