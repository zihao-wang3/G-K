clear all; close all;
N=3; %设定逼近阶数
dim=4; m=4; %设定原始方程维数
h=0.01;
t=-1:h:0; tau=t(end)-t(1);%设定时滞
alpha1 = 0.3; 
lambda1 = 0.01; lambda2 = 0.03;
gamma1 = 0.3; gamma2 = 0.3; 
k = 0.05; %参数

alpha2_inf = -0.5;
alpha2_sup = -0.5; %可变参数取值范围
step = 0.01;
alpha2_total = alpha2_inf:step:alpha2_sup;
num_tmp = 1;
num_total = floor((alpha2_sup-alpha2_inf)/step);
eig_GN = zeros(N*dim,num_total+1);
eig_delay = zeros(4,num_total+1);
re_tmp = zeros(N*dim,1); %中间变量初始化
im_tmp = zeros(N*dim,1); %中间变量初始化
trans_mat = zeros(N*dim,1);
syms x;

tmax=250;
tspan=[0 tmax];
T=0:h:tmax; %生成时间节点
F_ori=zeros(dim,length(T));
F_ori(2,:)=lambda1.*bmotion(T);
F_ori(4,:)=lambda2.*bmotion(T); %生成对应节点的外激励力，现在是布朗运动
F=zeros(dim*N,length(T));
for i=0:N-1
    for j=1:dim
        F(i*dim+j,:)=1/K_norm(i)^2*F_ori(j,:);
    end
end

startColor = [1, 0, 0]; % RGB(255, 0, 0) %渐变色函数，线性插值
endColor = [0, 0, 1];   % RGB(0, 0, 255)
numColors = num_total+1;
transitionRatio = linspace(0, 1, numColors);
gradientColors = zeros(numel(transitionRatio), 3);
for i = 1:numel(transitionRatio)
    gradientColors(i, :) = startColor .* (1 - transitionRatio(i)) + endColor .* transitionRatio(i);
end  %渐变色函数结束，可以换成别的

num_index = 1;

figure(2)
line([0,0],[-2,2]);
hold on

for alpha2 = alpha2_inf:step:alpha2_sup
    L=[0,1,0,0 ; -k-1,-alpha1,k,0 ; 0,0,0,1 ; k,0,-k-1,-alpha2];
    B=[0,0,0,0;gamma1,0,0,0;0,0,0,0;0,0,gamma2,0];
    C=[0,0,0,0;0,0,0,0;0,0,0,0;0,0,0,0];
    GN = generate_gammaN(dim,N,tau,L,B,C);

    x_0=[t*0+0;t*0+2;t*0+0;t*0+2];
    y_0=vec_re_koorn_approx(t,x_0,dim,N); %设定初值

    char_single_index = 0; char_pair_index = 0;


    [eig_vec,eig_value,char_num_order] = lexigo_eig_real(GN);  %求特征向量和对应特征值

    trans_mat = eig_vec;
    GN_new = trans_mat\GN*trans_mat;

    trans_mat = eig_vec;
    GN_new = trans_mat\GN*trans_mat;

    for i = 1:N*dim %矩阵化为实标准形，并把该为0的元素归0
        for j = 1:N*dim
            if abs(GN_new(i,j))<=1e-10
                GN_new(i,j) = 0;
            end
        end
    end
    
    trunc_index = 20;  %截断指标，保留前多少个特征值/特征对
    if trunc_index <= length(char_num_order)
        trunc_dimen = sum(char_num_order(1:trunc_index));
    else
        trunc_dimen = N*dim;
    end

    y_0_new = (trans_mat\y_0')'; %初值坐标变换
    for i=trunc_dimen+1:1:N*dim  %初值截断
        y_0_new(i) = 0;
    end

    F_new = trans_mat\F; %噪声坐标变换
    for i=trunc_dimen+1:1:N*dim  %噪声截断
        F_new(i,:) = zeros(1,length(F_new(i,:)));
    end

    [t2,y2_new] = EulerMaruyama(y_0_new,T,F_new,dim*N,m, @(T,y,F) GN_new*y+trans_mat\func_vdp(dim,N,alpha1,alpha2,trans_mat*y) ,@(T,y) eye(dim*N));
    y2 = trans_mat*y2_new;
    x2 = gk_sol_to_origin(dim,y2);


    figure(1)
    subplot(2,3,1)
    plot(t2,x2(1,:),'r') , %axis([0 tmax -2 2])
    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_1$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(2,3,2)
    plot(t2,x2(2,:),'r') , %axis([0 tmax -2 2]) 
    title(sprintf('alpha1 = %f, alpha2 = %f,', alpha1, alpha2));
    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_2$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(2,3,3)
    plot(x2(1,:),x2(2,:),'r') , %axis([-1 2 -1 2])
    xlabel ('$x_1$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_2$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(2,3,4)
    plot(t2,x2(3,:),'r') , %axis([0 tmax -2 2])
    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_3$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(2,3,5)
    plot(t2,x2(4,:),'r') , %axis([0 tmax -2 2])
    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_4$','fontsize',13,'Interpreter','latex');
    grid on
    subplot(2,3,6)

    plot(x2(3,:),x2(4,:),'r') , %axis([-1 2 -1 2])
    xlabel ('$x_3$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_4$','fontsize',13,'Interpreter','latex');
    grid on
    % drawnow
    %[P,J]=jordan(GN);
    figure(2)
    plot(real(diag(eig_value)),imag(diag(eig_value)),'.','color',gradientColors(num_index, :))
    hold on

    num_index = num_index + 1;

end

