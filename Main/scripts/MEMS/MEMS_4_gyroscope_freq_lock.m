clear; close; clc;
run('init_MEMS_parameters.m');
%% 其余暂定参数
L_S = [0,1;-1,-ksi];
tau_1_tilde = 0.1;
g_1_tilde = -0.01;
g_2_tilde = -0.01;
intensity = 0;

%% 时间区间的确定与噪声的生成
dim = 2;
m = 2;
N_koorn = 4;
step = 0.001;
tmax = 1000;
tspan = 0:step:tmax;
t = -tau_1_tilde:step:0;
T = 0:step:tmax;
LengthT = length(T);
T_full = -tau_1_tilde:step:tmax;
W(2,:) = intensity.*bmotion(tspan);
W_koorn = noise_2_koorn_noise(N_koorn,dim,W);

%% Koornwinder初始化
[koorn_poly_all,vec_koorn] = init_koorn(dim,N_koorn,t);
%% 计算
noise_indicator = 1;

x0_1 = 0;
x0_2 = 0;
x_0=[t*0+x0_1;t*0+x0_2];

V_A_min = 10;
V_A_max = 400;
h_V_A = 10;
ind_max = length(V_A_min:h_V_A:V_A_max);
Freq_V_A = cell(1,ind_max);
Freq_V_A_koorn = cell(1,ind_max);

t_origin_cell = cell(1,ind_max); u_origin_cell = cell(1,ind_max);
t_koorn_cell = cell(1,ind_max); u_koorn_cell = cell(1,ind_max);
u_koorn_2_origin_cell = cell(1,ind_max);

parfor_progress(ind_max); % Initialize




parfor k = 1:ind_max
    tic;
    V_A = V_A_min + (k-1)*h_V_A;
    beta = V_A/V_D;

    L_S=[0,1;-1,-ksi];
    B = [0,0;g_1_tilde,g_2_tilde];
    C=[0,0;0,0];
    GN = generate_gammaN(dim,N_koorn,tau_1_tilde,L_S,B,C);

    y_0=vec_re_koorn_approx(t,x_0,dim,N_koorn,'assigned_all',koorn_poly_all); %设定初值
    x_0_koorn_2_origin = koorn_coeff_2_FDE_func(t,y_0,dim,N_koorn,'assigned_all',koorn_poly_all);
    [t_origin_cell{k},u_origin_cell{k}] = Euler_dde_MEMS_rectified(x_0,tspan,W,tau_1_tilde,@(a1,a2,a3)L_S*a2+B*a3+[0;-gamma*a2(1)^3]+gyroscope_excitation_period(E,beta,Omega,rho,a2,a1),@(a5,a6) 1);
    [t_koorn_cell{k},u_koorn_cell{k}] = EulerMaruyama_MEMS_rectified(y_0,T,W_koorn, @(T,y) GN*y+vec_field_2_koorn_vec_field(N_koorn,dim,@(t,a,b,c,p) (gyroscope_nonlinear(p(1),a)+gyroscope_excitation_period(p(2),p(3),p(4),p(5),a,t)),y,T,tau_1_tilde,[gamma,E,beta,Omega,rho],'assigned_all',vec_koorn) ,@(T,y) eye(dim*N_koorn));
    u_koorn_2_origin_cell{k} = gk_sol_to_origin(dim,u_koorn_cell{k});

    % u_fft = u_origin_cell{k}(1,end-round(10/step):end);
    % u_koorn_fft = u_koorn_2_origin(1,end-round(10/step):end);
    Freq_V_A{1,k} = 2*pi/period_by_peak(u_origin_cell{k}(1,end-round(50/step):end),50);
    Freq_V_A_koorn{1,k} = 2*pi/period_by_peak(u_koorn_2_origin_cell{k}(1,end-round(50/step):end),50);

    %填补约化解和原始解的初始值
    % u_origin_full = [x_0 , u_origin(:,2:end)];
    % u_koorn_2_origin_full = [x_0_koorn_2_origin, u_koorn_2_origin(:,2:end)];
    % lsass = sol_2_koorn_sol(tau_1_tilde,dim,N_koorn,u_origin_full,T_full,0,'assigned_all',koorn_poly_all);


    %时间序列稀疏化
    % interval = 500;
    % t_origin = timeseries_sparsify(t_origin, 2, interval);
    % u_origin = timeseries_sparsify(u_origin, 2, interval);
    % t_koorn = timeseries_sparsify(t_koorn, 2, interval);
    % u_koorn_2_origin = timeseries_sparsify(u_koorn_2_origin, 2, interval);
    % u_koorn = timeseries_sparsify(u_koorn, 2, interval);
    % lsass = timeseries_sparsify(lsass, 2, interval);
    % lsassobj = KoornTimeSeries(t_koorn,lsass,dim,N_koorn);
    parfor_progress; % Count


    % figure(2)
    % for current_dim = 1:dim
    %     subplot(dim+1,max(N_koorn,dim+1),current_dim)
    %     plot(t_origin,u_origin(current_dim,:),'k',t_koorn,u_koorn_2_origin(current_dim,:),'r') , axis([0 tmax -2 2]);
    %     hold on;
    %     plot(t_origin, u_origin(current_dim,:), 'kx', 'MarkerIndices', 1:20/step:length(t_origin)) , axis([0 tmax -2 2]);
    %     plot(t_koorn, u_koorn_2_origin(current_dim,:), 'ro', 'MarkerIndices', 1+0.5/step:20/step:length(t_koorn)) , axis([0 tmax -2 2]);
    %     hold off;
    %     xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel (['$X_{',num2str(current_dim),'}$'],'fontsize',13,'Interpreter','latex');
    %     grid on
    % end
    % subplot(dim+1,max(N_koorn,dim+1),dim+1)
    % plot(u_origin(1,:),u_origin(2,:),'k',u_koorn_2_origin(1,:),u_koorn_2_origin(2,:),'r') , axis([-1 2 -1 2]);
    % xlabel ('$X_1$','fontsize',13,'Interpreter','latex') ; ylabel ('$X_2$','fontsize',13,'Interpreter','latex');
    % grid on
    % for draw_num = 1:N_koorn
    %     for current_dim = 1:dim
    %         subplot(dim+1,max(N_koorn,dim+1),current_dim*max(N_koorn,dim+1)+draw_num)
    %         plot(t_koorn(1:end),u_koorn(current_dim+(draw_num-1)*dim,1:end),'b')
    %         xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel (['$y_{',num2str(current_dim+(draw_num-1)*dim),'}$'],'fontsize',13,'Interpreter','latex');
    %         grid on
    %     end
    % end
    % drawnow

    % figure(3)
    % plot_K(lsassobj)

end
parfor_progress(0); % Clean up
for k = 1:ind_max
    freq_V_A(1,k) = Freq_V_A{1,k};
    freq_V_A(2,k) = Freq_V_A_koorn{1,k};
end

currentTime = datestr(now, 'yyyymmddHHMMSS');
filenamePrefix = 'MEMS_data';
filename = strcat('E:\',filenamePrefix,num2str(1), '_', currentTime,'.mat');
save(filename,"freq_V_A");

figure(1)
plot(V_A_min:h_V_A:V_A_max,freq_V_A(1,:),'r',V_A_min:h_V_A:V_A_max,freq_V_A(2,:),'b');
hold on



%% 方程函数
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
%% 功能函数

function [u,pull_in_time] = pull_in_rectify(u)
%陀螺仪存在吸合现象，为此对解进行修正
real_pit = find(u(1,:)>1,1);
if isempty(real_pit)
    pull_in_time = length(u);
else
    pull_in_time = real_pit;
end
u(1,pull_in_time) = min(u(1,pull_in_time),1);
u(1,pull_in_time+1:length(u)) = ones(1,length(u)-pull_in_time);
u(2,pull_in_time+1:length(u)) = zeros(1,length(u)-pull_in_time);
end

function y = amplitude(x)
minx = min(x);
maxx = max(x);
y = 1/2*(maxx-minx);
end