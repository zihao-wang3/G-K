clear all; close all;
N=6; %设定逼近阶数
dim=4; %设定原始方程维数
t=-1:0.0001:0; tau=t(end)-t(1);%设定时滞
alpha1 = 0.3; 
%alpha2变化;
lambda1 = 0.05; lambda2 = 0.05;
gamma1 = 0.3; gamma2 = 0.3; 
k = 0.05; %参数

alpha2_inf = -0.7;
alpha2_sup = 0.7;
step = 0.01;
alpha2_total = alpha2_inf:step:alpha2_sup;
num_tmp = 1;
num_total = (alpha2_sup-alpha2_inf)/step;
eig_GN = zeros(N*dim,num_total+1);
eig_delay = zeros(4,num_total+1);
syms x;

for alpha2 = alpha2_inf:step:alpha2_sup
    L=[0,1,0,0 ; -k-1,-alpha1,k,0 ; 0,0,0,1 ; k,0,-k-1,-alpha2];
    B=[0,0,0,0;gamma1,0,0,0;0,0,0,0;0,0,gamma2,0];
    C=[0,0,0,0;0,0,0,0;0,0,0,0;0,0,0,0];
    GN = generate_gammaN(dim,N,tau,L,B,C);
    poly_tmp=poly(GN);
    r=roots(poly_tmp);
    eig_GN(:,num_tmp) = r;
    eig_tmp = fsolve(@(x) [x(1)^2-x(2)^2+alpha2*x(1)+1-gamma*exp(-x(1)*tau)*cos(x(2)*tau);2*x(1)*x(2)+alpha2*x(2)+gamma*exp(-x(1)*tau)*sin(x(2)*tau)],[2;2]);
    eig_delay(1:2,num_tmp) = double(eig_tmp);
    eig_tmp = fsolve(@(x) [x(1)^2-x(2)^2+alpha2*x(1)+1-gamma*exp(-x(1)*tau)*cos(x(2)*tau);2*x(1)*x(2)+alpha2*x(2)+gamma*exp(-x(1)*tau)*sin(x(2)*tau)],[2;-2]);
    eig_delay(3:4,num_tmp) = double(eig_tmp);
    num_tmp = num_tmp + 1;
end
plot(real(eig_GN(N*dim-1:N*dim,:)),imag(eig_GN(N*dim-1:N*dim,:)),'k+');
hold on
plot(eig_delay(1,:),eig_delay(2,:),'rO');
hold on
plot(eig_delay(3,:),eig_delay(4,:),'rO');
