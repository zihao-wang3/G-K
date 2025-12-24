% 本代码是在假设时滞并非步长的整数倍时，用θ方法逼近的。但由于浮点数精度问题的存在，
% 导致在时滞实际确实为步长的整数倍（例如100倍）时，ceil函数的使用使得结果可能会出现101，
% 使得在分段计算函数时会出错（如t=0处的初值可能为100个点，但t=100处的初值可能就是101个点了，造成错误。）
% 该问题尚未解决。
function [t,u,final_state] = Euler_dde_theta(u0,T,W,tau,fhandle,ghandle)
% EULER_DDE 是为了用Euler法求解SDDE，但一般认为噪声不加在时滞项上
% 此处要求时间向量T是等距的
% 对一般dde求解：dx=f(t,x(t),x(t-tau))dt+g(t,x(t))dW(t)
% W为m行列向量，u为n行列向量


epsilon = 1e-7; %仅为了ceil等函数的修正
dim = size(u0,1);
h = T(2)-T(1);
history_num = ceil(tau/h-epsilon); delta = history_num-tau/h; 
process_num = length(T);

% 初始化
u_all = zeros(dim,history_num+process_num);

% 时滞和步长存在关系tau=(m-delta)h，其中delta属于0到1的数
% 举例：tau = 1.01, h = 0.1, 则m = 11, delta = 0.9
% 几何意义就是：------x_-11-----------------------x_tau---x_-10-------------------------------x_-9------
% 这样如何获得x_tau的值就可以用x_tau = delta*x_-10 + (1-delta)*x_-11来表示
% 当然这一步大概没什么道理，也许需要假设路径可微才有好的效果，但对于SDDE来说，轨迹一般不可微，所以这一步只是为增加程序的兼容性
u_all(:,1:history_num+1) = u0;

for i = 1:process_num-1
    delay_term = delta*u_all(:,i+1)+(1-delta)*u_all(:,i);
    u_all(:,i+1+history_num) = u_all(:,i+history_num) + fhandle( T(i), u_all(:,i+history_num) , delay_term  ) * h +...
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