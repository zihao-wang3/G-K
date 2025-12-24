function y = vec_re_koorn_approx(t,x,dim,N,varargin)
%此函数计算用前N个tau尺度化Koornwinder多项式（即K_0,...,K_N-1）逼近[-tau,0]上的函数x所得到的系数
%输入为时间向量t，对应函数值向量x，多项式个数N
%输出为系数向量
%241009更新：跟随函数in_pr_koorn，可以选择函数工作模式，即可以选择：
% 1、计算K多项式并积分，2、读取全部K多项式并积分。

%使用方法基本为：
%vec_re_koorn_approx(t,x,dim,N)
%vec_re_koorn_approx(t,x,dim,N,'unassigned')
%vec_re_koorn_approx(t,x,dim,N,'assigned_all',koorn_poly_all)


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
switch Mode
    case 'unassigned'
        y=zeros(N*dim,1);
        for n=1:N*dim
            nq=jq(dim,n);nr=jr(dim,n);
            y(n)=in_pr_koorn(t,x(nr,:),nq)/K_norm(nq)^2;
        end
    case 'assigned_all'
        koorn_poly_all = varargin{2};
        y=zeros(N*dim,1);
        for n=1:N*dim
            nq=jq(dim,n);nr=jr(dim,n);
            y(n)=in_pr_koorn(t,x(nr,:),nq,'assigned',koorn_poly_all(nq+1,:))/K_norm(nq)^2;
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