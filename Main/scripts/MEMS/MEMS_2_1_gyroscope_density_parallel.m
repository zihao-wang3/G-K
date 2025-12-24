clear; close; clc;
run('init_MEMS_parameters.m');
%% 其余暂定参数

L_S = [0,1;-1,-ksi];
tau_1_tilde = 0.1;
g_1_tilde = 0.0;
g_2_tilde = 0.0;
intensity = 0;
B = [0,0;g_1_tilde,g_2_tilde];


%% 时间区间的确定与噪声的生成
dim = 2;
m = 2;
N_koorn = 4;
step = 0.001;
tmax = 100;
t = -tau_1_tilde:step:0;
T = 0:step:tmax;
stoch_process = bmotion(T);
W = zeros(2,length(T));
W(2,:)=intensity.*stoch_process;
W_koorn = noise_2_koorn_noise(N_koorn,dim,W);

%% Koornwinder初始化
[koorn_poly_all,vec_koorn] = init_koorn(dim,N_koorn,t);

%% 计算

noise_indicator = 1;
x_0_1_min = -0.2; x_0_1_max = 0.2;
x_0_2_min = -0.2; x_0_2_max = 0.2;
h_iter = 0.2;


ind_1_max = length(x_0_1_min:h_iter:x_0_1_max);
ind_2_max = length(x_0_2_min:h_iter:x_0_2_max);
iter_num_all = ind_1_max*ind_2_max;


% u_origin_all = zeros(dim,length(T),iter_num_all);
% u_koorn_2_origin_all = zeros(dim,length(T),iter_num_all);
% u_koorn_all = zeros(dim*N_koorn,length(T),iter_num_all);


t1_cell = cell(1,iter_num_all); u_origin_cell = cell(1,iter_num_all); x0_cell = cell(1,iter_num_all);
t2_cell = cell(1,iter_num_all); u_koorn_cell = cell(1,iter_num_all); x0_koorn_cell = cell(1,iter_num_all);
u_koorn_2_origin_cell = cell(1,iter_num_all);
sparsify_ratio = 1000; sparsify_length = length(1:sparsify_ratio:length(T));
u_origin_all = zeros(dim,sparsify_length,iter_num_all);
u_koorn_2_origin_all = zeros(dim,sparsify_length,iter_num_all);
u_koorn_all = zeros(dim*N_koorn,sparsify_length,iter_num_all);



parfor i = 1:iter_num_all
    [ind_1,ind_2] = recover_ind(i,ind_1_max,ind_2_max);
    x0_cell{i} = [0.*t+ (x_0_1_min + (ind_1 - 1) * h_iter); 0.*t + (x_0_2_min + (ind_2 - 1) * h_iter)];
    x0_koorn_cell{i} = vec_re_koorn_approx(t,x0_cell{i},dim,N_koorn,'assigned_all',koorn_poly_all);
end

for lsass = 1:20
    T = (lsass-1)*tmax:step:lsass*tmax;
    disp(['迭代循环数：',sprintf('%d', lsass),'/','20']);
    parfor_progress(iter_num_all); % Initialize
    parfor i = 1:iter_num_all
        tic;
        stoch_process = bmotion(T);
        W = zeros(dim,length(T));
        W(2,:)=intensity.*stoch_process;
        W_koorn = noise_2_koorn_noise(N_koorn,dim,W);

        L_S=[0,1;-1,-ksi];
        % B=[0,0,0,0;gamma1,0,0,0;0,0,0,0;0,0,gamma2,0];
        C=[0,0;0,0];
        GN = generate_gammaN(dim,N_koorn,tau_1_tilde,L_S,B,C);

        [t1_cell{i},u_origin_cell{i},x0_cell{i}] = Euler_dde_MEMS_rectified(x0_cell{i},T,W,tau_1_tilde,@(a1,a2,a3)L_S*a2+B*a3+[0;-gamma*a2(1)^3]+gyroscope_excitation_period(E,beta,Omega,rho,a2,a1),@(a5,a6) 1);
        [t2_cell{i},u_koorn_cell{i},x0_koorn_cell{i}] = EulerMaruyama_MEMS_rectified(x0_koorn_cell{i},T,W_koorn, @(T,y) GN*y+vec_field_2_koorn_vec_field(N_koorn,dim,@(t,a,b,c,p) (gyroscope_nonlinear(p(1),a)+gyroscope_excitation_period(p(2),p(3),p(4),p(5),a,t)),y,T,tau_1_tilde,[gamma,E,beta,Omega,rho],'assigned_all',vec_koorn) ,@(T,y) eye(dim*N_koorn));
        %对一般dde求解：dx=f(x(t),x(t-tau))dt+g(x(t))dW(t)
        u_koorn_2_origin_cell{i} = gk_sol_to_origin(dim,u_koorn_cell{i});

        parfor_progress; % Count

    end
    parfor_progress(0); % Clean up

    for i = 1:iter_num_all
        u_origin_all(:,:,i) = timeseries_sparsify(u_origin_cell{i}, 2, sparsify_ratio);
        u_koorn_2_origin_all(:,:,i) = timeseries_sparsify(u_koorn_2_origin_cell{i}, 2, sparsify_ratio);
        u_koorn_all(:,:,i) = timeseries_sparsify(u_koorn_cell{i}, 2, sparsify_ratio);
    end
    % 密度画图
    u_origin_all_being_plotted = zeros(dim,iter_num_all);
    u_koorn_2_origin_all_being_plotted = zeros(dim,iter_num_all);
    
    for k = 1:1:sparsify_length
        u_origin_all_being_plotted(:,:) = u_origin_all(:,k,:);
        u_koorn_2_origin_all_being_plotted(:,:) = u_koorn_2_origin_all(:,k,:);
        figure(3)
        subplot(1,2,1)
        ksdensity(u_origin_all_being_plotted');
        subplot(1,2,2)
        ksdensity(u_koorn_2_origin_all_being_plotted');
        % xlim([-0.5, 0.5]);
        % ylim([-0.5, 0.5]);
        % zlim([0, 15]);

        drawnow
    end
    figure(4)
    hold on
    plot((lsass-1)*tmax:sparsify_ratio*step:lsass*tmax,u_origin_all(1,:,1),'r')
    plot((lsass-1)*tmax:sparsify_ratio*step:lsass*tmax,u_koorn_2_origin_all(1,:,1),'b')


end

% 文件存储
% for i = 1:iter_num_all
%     u_origin_all(:,:,i) = u_origin_all_cell{i};
%     u_koorn_2_origin_all(:,:,i) = u_koorn_2_origin_all_cell{i};
%     u_koorn_all(:,:,i) =  u_koorn_all_cell{i};
% end
% currentTime = datestr(now, 'yyyymmddHHMMSS');
% filenamePrefix = 'MEMS_data';
% filename = strcat('E:\',filenamePrefix, '_', currentTime,'.mat');
% save(filename,"u_origin_all","u_koorn_2_origin_all","u_koorn_all");

%% 常用函数
function dX = gyroscope_linear(ksi,X)
dX = [0,1;-1,-ksi]*X;
end

function dX = gyroscope_linear_delay(g_1_tilde,g_2_tilde,X)
dX = [0,0;g_1_tilde,g_2_tilde]*X;
end

function dX = gyroscope_nonlinear(gamma,X)
dX = [0;-gamma*X(1)^3];
end

function dX = gyroscope_excitation_period(E,beta,Omega,rho,X,tau)
dX = [0;E*beta*cos(Omega*tau)+E*rho*(1+beta*cos(Omega*tau))^2/(1-X(1))^2-E*rho*(1-beta*cos(Omega*tau))^2/(1+X(1))^2];
end

function dX = gyroscope_excitation_stoch(tspan,ksi,X,tau)
dX = [0;ksi_tilde(tspan,ksi,tau)];
end

function f = ksi_tilde(tspan,ksi,tau)
f = interp1(tspan,ksi,tau,"linear");
end

function [ind_1,ind_2] = recover_ind(num,ind_1_max,ind_2_max)
ind_2 = rem(num,ind_2_max) + 1;
ind_1 = round((num-ind_2)/ind_2_max) + 1;
end