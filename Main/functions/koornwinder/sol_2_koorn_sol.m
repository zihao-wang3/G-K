function y = sol_2_koorn_sol(tau,dim,N,x,t,starting_time,varargin)
%此函数将[-tau,T]上等间隔分布的n维时间序列转化成对应的Koornwinder多项式
%241009更新：跟随函数in_pr_koorn，可以选择函数工作模式，即可以选择：
% 1、计算K多项式并积分，2、读取全部K多项式并积分。

%使用方法基本为：
%sol_2_koorn_sol(tau,dim,N,x,t,starting_time)
%sol_2_koorn_sol(tau,dim,N,x,t,starting_time,'unassigned')
%sol_2_koorn_sol(tau,dim,N,x,t,starting_time,'assigned_all',koorn_poly_all)

switch nargin
    case 6
        Mode = 'unassigned';
    case 7
        switch varargin{1}
            case 'unassigned'
                Mode = 'unassigned';
            case 'assigned_all'
                error('阿弥诺斯，使用assigned_all模式，你得提供Koornwinder多项式')
            otherwise
                error('阿弥诺斯，未知模式')
        end
    case 8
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

        h = t(2)-t(1);
        history_num = round(tau/h);
        if starting_time - tau < t(1)
            error('阿弥诺斯，所需初值早于初始时刻，程序必中道崩殂');
        else
            index_starting_time = round((starting_time - t(1))/h) + 1;
            y = zeros(N*dim,length(t)-index_starting_time+1);
            for n = 1:N*dim
                nq=jq(dim,n);nr=jr(dim,n);
                for k = index_starting_time + 1 :length(t)
                    y(n,k-index_starting_time+1)=in_pr_koorn(t(k-history_num:k),x(nr,k-history_num:k),nq)/K_norm(nq)^2;
                end
            end
        end


    case 'assigned_all'
        koorn_poly_all = varargin{2};
        h = t(2)-t(1);
        history_num = round(tau/h);
        if starting_time - tau < t(1)
            error('阿弥诺斯，所需初值早于初始时刻，程序必中道崩殂');
        else
            index_starting_time = round((starting_time - t(1))/h) + 1;
            y = zeros(N*dim,length(t)-index_starting_time+1);
            for n = 1:N*dim
                nq=jq(dim,n);nr=jr(dim,n);
                for k = index_starting_time + 1 :length(t)
                    y(n,k-index_starting_time+1)=in_pr_koorn(t(k-history_num:k),x(nr,k-history_num:k),nq,'assigned',koorn_poly_all(nq+1,:))/K_norm(nq)^2;
                end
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