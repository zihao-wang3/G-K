clear all; close all;
a_dde=0;b_dde=0;c_dde=0; %设定参数
N=10; %设定逼近阶数
dim=1; %设定原始方程维数
t=-5.5:0.001:0; tau=t(end)-t(1); %设定时滞
A=generate_gammaN(1,N,tau,a_dde,b_dde,c_dde); %生成逼近矩阵
x_0=t*0+1;
y_0=vec_re_koorn_approx(t,x_0,dim,N); %设定初值
tspan=[0 100000];
[t1,y] = ode45(@(t,y) Nearly_Brownian(t,y,N,A,tau), tspan, y_0); %求解GK-ODE
x = gk_sol_to_origin(dim,y); %GK-ODE的解返回DDE的解
plot(t1,x,'k')
grid on