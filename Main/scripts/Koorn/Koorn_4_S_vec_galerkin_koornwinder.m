clear all; close all;
N=3; %设定逼近阶数
dim=4; m=4; %设定原始方程维数
h=0.01;
t=-1:h:0; tau=t(end)-t(1);%设定时滞
alpha1 = 0.3; 
lambda1 = 0.1; lambda2 = 0.3;
gamma1 = 0.3; gamma2 = 0.3; 
k = 0.05; %参数

tmax=100;
tspan=[0 tmax];
T=0:h:tmax; %生成时间节点
F_ori=zeros(dim,length(T));
F_ori(2,:)=lambda1.*bmotion(T);
F_ori(4,:)=lambda2.*bmotion(T); %生成对应节点的外激励力，现在是布朗运动
W(2,1,:) = F_ori(2,:)';
W(4,1,:) = F_ori(4,:)';
F=zeros(dim*N,length(T));
for i=0:N-1
    for j=1:dim
        F(i*dim+j,:)=1/K_norm(i)^2*F_ori(j,:);
    end
end


for alpha2 = -0:0.01:0.3
    L=[0,1,0,0 ; -k-1,-alpha1,k,0 ; 0,0,0,1 ; k,0,-k-1,-alpha2];
    B=[0,0,0,0;gamma1,0,0,0;0,0,0,0;0,0,gamma2,0];
    C=[0,0,0,0;0,0,0,0;0,0,0,0;0,0,0,0];
    GN = generate_gammaN(dim,N,tau,L,B,C);
    x_0=[t*0+0;t*0+2;t*0+0;t*0+2];
    y_0=vec_re_koorn_approx(t,x_0,dim,N); %设定初值


    [t1,y] = ode45(@(t,y) GN*y+func_vdp(dim,N,alpha1,alpha2,y), tspan, y_0); %求解GK-ODE
    [t2,y2] = EulerMaruyama(y_0,T,F,dim*N,m, @(T,y,F) GN*y+func_vdp(dim,N,alpha1,alpha2,y) ,@(T,y) eye(dim*N));
    x1 = gk_sol_to_origin(dim,y');
    x2 = gk_sol_to_origin(dim,y2);

    [ttmp,utmp] = Euler_dde2(@(a0) [0;2;0;2],T,W,tau,@(a1,a2,a3)L*a1+B*a2+[0;-a1(1)^2*a1(2);0;-a1(3)^2*a1(4)],@(a5,a6) 1);


    subplot(3,3,1)
    plot(t1,x1(1,:),'b',t2,x2(1,:),'r',t2,utmp(1,:),'k') , axis([0 tmax -2 2])
    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_1$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(3,3,2)
    plot(t1,x1(2,:),'b',t2,x2(2,:),'r',t2,utmp(2,:),'k') , axis([0 tmax -2 2]) ,title(sprintf('alpha1 = %f, alpha2 = %f,', alpha1, alpha2));
    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_2$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(3,3,3)
    plot(x1(1,:),x1(2,:),'b',x2(1,:),x2(2,:),'r',utmp(1,:),utmp(2,:),'k') , axis([-1 2 -1 2])
    xlabel ('$x_1$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_2$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(3,3,4)
    plot(t1,x1(3,:),'b',t2,x2(3,:),'r',t2,utmp(3,:),'k') , axis([0 tmax -2 2])
    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_3$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(3,3,5)
    plot(t1,x1(4,:),'b',t2,x2(4,:),'r',t2,utmp(4,:),'k') , axis([0 tmax -2 2])
    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_4$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(3,3,6)
    plot(x1(3,:),x1(4,:),'b',x2(3,:),x2(4,:),'r',utmp(3,:),utmp(4,:),'k') , axis([-1 2 -1 2])
    xlabel ('$x_3$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_4$','fontsize',13,'Interpreter','latex');
    grid on
    x_den(1,:) = utmp(3,500:end);
    x_den(2,:) = utmp(4,500:end);
    subplot(3,3,7)
    ksdensity(x_den');
    drawnow
end
% a=1.5; b=1; c=1; d=1; s1=10; s2=14; %设定参数
% N=5; %设定逼近阶数
% dim=2; %设定原始方程维数
% t=-2.5:0.001:0; tau=t(end)-t(1); %设定时滞
% syms u v
% eqns = [(b-u)/s1==a*u^2/v, (c-v)/s2==d*u^3];
% [u,v] = vpasolve(eqns,[u v],[0,100]);
% x_bar=double(u(3));
% y_bar=double(v(3)); %求解平衡点
% [L,B,C] = fun_gen_KF_MAT_linear(a,b,c,d,s1,s2,tau,x_bar,y_bar);
% GammaN=generate_gammaN(dim,N,tau,L,B,C); %生成GK逼近的线性部分矩阵
% x_0=[t*0+0.2-x_bar;t*0+0.5-y_bar]; 
% y_0=vec_re_koorn_approx(t,x_0,dim,N); %设定初值
% tspan=[0 250];
% [t1,y] = ode45(@(t,y) KF_cloud_rain(a,b,c,d,s1,s2,tau,dim,N,GammaN,x_bar,y_bar,y), tspan, y_0); %求解GK-ODE
% x = gk_sol_to_origin(dim,y); %GK-ODE的解返回DDE的解
% x(1,:)=x(1,:)+x_bar;
% x(2,:)=x(2,:)+y_bar; %添加平衡点
% subplot(1,2,1)
% plot(t1,x(1,:),'k')
% grid on
% subplot(1,2,2)
% plot(t1,x(2,:),'k')
% grid on
% plot(x(1,:),x(2,:),'k')
% grid on