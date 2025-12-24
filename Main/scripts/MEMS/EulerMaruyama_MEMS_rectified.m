function [t,u,final_state,pull_in_ind]=EulerMaruyama_MEMS_rectified(u0,T,W,fhandle,ghandle)
% 该函数用Euler-Maruyama方法求SDE数值解，输入参数分别为初值向量u0，时间向量T，随机过程样本W，相空间维数d，噪声维数m，系统句柄f和噪声句柄g
% 所以说使用该函数之前应该自己生成一个随机过程。至于为什么这么做呢...是因为同一条样本好验证各类方法的稳定性
d = size(u0,1);
m = size(W,1);
process_num = length(T);
u = zeros(d,process_num);
u(:,1) = u0;
for n = 1:process_num-1
    dt = T(n+1) - T(n);
    dW = W(:,n+1) - W(:,n);
    u(:,n+1) = u(:,n) + fhandle(T(n),u(:,n)) * dt + ghandle(T(n),u(:,n)) * dW;
    if abs(sum(u(1:2:end,n+1)))>= sum(K_norm(0:d/2-1).^(-2)) - 1e-6
        break
    end
end
if abs(sum(u(1:2:end,n+1)) - 1) < 0.5
    pull_in_pt = 1;
else
    pull_in_pt = -1;
end

indicator = n+1;
if indicator < length(T)
    pull_in_ind = 1;
    for k = 1:round(size(u0,1)/2)
        u(2*k - 1,indicator:end) = pull_in_pt/(K_norm(k-1))^2*ones(1,length(T)-indicator+1);
        u(2*k,indicator:end) = zeros(1,length(T)-indicator+1);
    end
else
    pull_in_ind = 0;
end
t=T;
final_state = u(:,end);
end