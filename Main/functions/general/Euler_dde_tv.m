function [t,u,final_state] = Euler_dde_tv(u0,T,W,tau_max,tau_fixed,tau_varying_handle,fhandle,ghandle)
% EULER_DDE 是为了用Euler法求解时变时滞SDDE，但一般认为噪声不加在时滞项上
% 此处要求时间向量T是等距的
% 对一般dde求解：dx=f(t,x(t),x(t-tau),x(t-tau(t)))dt+g(t,x(t))dW(t)
% W为m行列向量，u为n行列向量
dim = size(u0,1);
h = T(2)-T(1);
history_num = round(tau_max/h);
process_num = length(T);

% 初始化
u_all = zeros(dim,history_num+process_num);

u_all(:,1:history_num+1) = u0;

for i = 1:process_num-1
    fixed_delay_index = round(tau_fixed/h);
    delay_term = u_all(:,i+history_num-fixed_delay_index);
    varying_delay_index = round(tau_varying_handle(T(i))/h);
    delay_term_2 = u_all(:,i+history_num-varying_delay_index);
    u_all(:,i+1+history_num) = u_all(:,i+history_num) + fhandle( T(i), u_all(:,i+history_num) , delay_term, delay_term_2  ) * h +...
        ghandle( T(i), u_all(:,i+history_num)  ) * ( W(:,i+1) - W(:,i) );
end

t=T;
u=u_all(:,history_num+1:process_num+history_num);
final_state = u_all(:,end-history_num:end);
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