function [p,int_part,vertex_part] = in_pr_koorn(t,x,n,varargin)
%此函数将[-tau,0]上的函数与第n个tau尺度化Koornwinder多项式作内积
%输入为时间向量t，对应函数值向量x，K多项式序数n，（可选）工作模式，（可选）K多项式
%输出为内积值，积分部分，点部分

%使用方法基本为：
%in_pr_koorn(t,x,n)
%in_pr_koorn(t,x,n,'unassigned')
%in_pr_koorn(t,x,n,'assigned',koorn_poly)
%in_pr_koorn(t,x,n,'assigned_all',koorn_poly_all)

% tau=t(end)-t(1);
% re_koo=rescaled_koornwinder(tau,n,t);
% p=0;
% for k=1:length(t)-1
%     p=p+(t(k+1)-t(k))*re_koo(k)*x(k);
% end
% p=1/tau*p;
% p=p+x(end);


%240926更新：现在长度为tau的函数即可
%241006更新：新增两个输出：a,b分别表示积分部分和末尾部分对内积的贡献
%241009更新：可以选择函数工作模式，即可以选择：1、计算K多项式并积分，
% 2、读取K多项式并积分，3、读取全部K多项式并选择一个积分。2最快，3其次，1最慢。

% --- Set default values

switch nargin
    case 3
        Mode = 'unassigned';
    case 4
        switch varargin{1}
            case 'unassigned'
                Mode = 'unassigned';
            case 'assigned'
                error('阿弥诺斯，使用assigned模式，你得提供Koornwinder多项式')
            case 'assigned_all'
                error('阿弥诺斯，使用assigned_all模式，你得提供Koornwinder多项式')
            otherwise
                error('阿弥诺斯，未知模式')
        end
    case 5
        switch varargin{1}
            case 'unassigned'
                error('阿弥诺斯，使用unassigned模式，不必提供额外参数')
            case 'assigned'
                Mode = 'assigned';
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
        t = t - t(end)*ones(1,length(t));
        tau=t(end)-t(1);
        re_koo=rescaled_koornwinder(tau,n,t);
        p=0;
        for k=1:length(t)-1
            p=p+(t(k+1)-t(k))*re_koo(k)*x(k);
        end
        p=1/tau*p;
        int_part = p;
        vertex_part = x(end);
        p=p+x(end);
    case 'assigned'
        if length(x) ~= length(varargin{2})
            error('阿弥诺斯，你这个koornwinder多项式和被积函数对不上吧');
        else
            t = t - t(end)*ones(1,length(t));
            tau=t(end)-t(1);
            re_koo=varargin{2};
            p=0;
            for k=1:length(t)-1
                p=p+(t(k+1)-t(k))*re_koo(k)*x(k);
            end
            p=1/tau*p;
            int_part = p;
            vertex_part = x(end);
            p=p+x(end);
        end
    case 'assigned_all'
        if length(x) ~= size(varargin{2},2)
            error('阿弥诺斯，你这个koornwinder多项式和被积函数对不上吧');
        else
            t = t - t(end)*ones(1,length(t));
            tau=t(end)-t(1);
            re_koo=varargin{2};
            p=0;
            for k=1:length(t)-1
                p=p+(t(k+1)-t(k))*re_koo(n+1,k)*x(k);
            end
            p=1/tau*p;
            int_part = p;
            vertex_part = x(end);
            p=p+x(end);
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