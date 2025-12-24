function [t,x] = v_RKM(u0,T,W,tau,fhandle,ghandle,v,varargin)
% EULER_DDE 是为了用【显式v-stage Runge-Kutta Maruyama法】求解SDDE，dt项和dwt项上均可有时滞
% 此处要求时间向量T是等距的
% 对一般dde求解：dx=f(t,x(t),x(t-tau))dt+g(t,x(t),x(t-tau))dW(t)
% 我们对噪声的形式进行额外说明：由于dW(t)的形式为m*1维向量，故此W的形式应当为M*length(T)维矩阵，使用三维矩阵是没必要的
% varargin是用来输入Runge-Kutta参数的。如果不输入内容的话，程序将提供默认方法：

step=T(2)-T(1); %步长
total_L=T(end)-T(1); %所给总时间序列的时间总长
min_his_index=ceil(tau/step);delta=min_his_index-tau/step; %时滞和步长存在关系tau=(m-delta)h，其中delta属于0到1的数
% 举例：tau = 1.01, h = 0.1, 则m = 11, delta = 0.9
% 几何意义就是：------x_-11-----------------------x_tau---x_-10-------------------------------x_-9------
% 这样如何获得x_tau的值就可以用x_tau = delta*x_-10 + (1-delta)*x_11来表示
% 当然这一步大概没什么道理，也许需要假设路径可微才有好的效果，但对于SDDE来说，轨迹一般不可微，所以这一步只是为增加程序的兼容性

t_tmp=0:step:total_L;
t_real=zeros(length(t_tmp)+min_his_index,1); 
for n=1:length(t_real) %实际时间节点
    t_real(n)=step*(length(t_tmp)-length(t_real)+n-1);
end
for n=1:min_his_index+1 %设定初值,u0应为函数句柄
    x_tmp(:,n)=u0(t_real(n)); %cos(pi*t(n));
end
for n=1:min_his_index
    v(:,n)=delta*x_tmp(:,n+1)+(1-delta)*x_tmp(:,n);
end
x_tmp(:,min_his_index+2)=x_tmp(:,1+min_his_index)+fhandle(x_tmp(:,1+min_his_index),v(:,1),t_real(1+min_his_index))*step+ghandle(x_tmp(:,1+min_his_index),t_real(1+min_his_index))*(W(:,:,2)-W(:,:,1));
v(:,1+min_his_index)=delta*x_tmp(:,2+min_his_index)+(1-delta)*x_tmp(:,1+min_his_index);
for n=2+min_his_index:length(t_tmp)+min_his_index-1
    x_tmp(:,n+1)=x_tmp(:,n)+fhandle(x_tmp(:,n),v(:,n-min_his_index),t_real(n))*step+ghandle(x_tmp(:,n),t_real(n))*(W(:,:,n-min_his_index+1)-W(:,:,n-min_his_index));
    v(:,n)=delta*x_tmp(:,n+1)+(1-delta)*x_tmp(:,n);
    % if mod(n,10000)==0
    %     fprintf('complete=%f%% \n',100*n/(length(t_tmp)+m-1));
    % end
end
t=T;
x=x_tmp(:,min_his_index+1:length(t_tmp)+min_his_index);
end



function out = K(x_n,delta_t,i)
if i == 1 % base case
    out = x_n;
else
    out = x_n;
    for j = 1:i-1
        out = out + step*a(i,j)*fhandle()






end
function out = K_tilde()
