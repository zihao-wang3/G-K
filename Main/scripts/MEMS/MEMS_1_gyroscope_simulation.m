clear; close; clc;
%% 原始参数
m_p = 0.697 * 1e-6; %proof mass, mg
m_i = 0.131 * 1e-6; %driving and sensing outer frame, mg
K = 333; %equivalent linear stiffness, N/m
Gamma = 8.974*10e10; %equivalent nonlinear stiffness, N/m^3
ita = 8.85 * 1e-12; %dielectric constant, pF
h = 80 * 1e-6; %structural thickness, μm
x_0 = 30 * 1e-6; %separation of the combs, μm
y_0 = x_0;
d = 4 * 1e-6; %finger spacing, μm
w = 12 * 1e-6; %width of the fingers, μm
L_b = 80 * 1e-6; %length of the fingers, μm
L = 50 * 1e-6; %overlap length of the fingers, μm
N = 200; %number of fingers on single side of the comb
Q = 116.95; %quality factor
V_D = 30; %DC voltage, V
V_A = 10; %amplitude of AC voltage, V
omega_z = 50; %angular velocity being measured, rad/s
%%  间接参数与补充参数
A = w*h;
alpha_1 = N*ita*A/2;
alpha_2 = ita*N/2*( h/d + 1/pi*log(((w/d+1)^2-1)*(2*d/w+1)^(1+w/d)) );

M = m_p + 2*m_i;
% K = 4*k_o + 2*k_i;
% Gamma = 4*alpha_o + 2*alpha_i;
% (m_p+2*m_i)*omega_z^2 << 4*k_o + 2*k_i;
% dy/dt << dx/dt
% x = X*x_0;
% y = Y*y_0;
% tau = omega_0*t;
omega_0 = sqrt(K/M);
gamma = Gamma*x_0^2/(omega_0^2*M);
% ksi = c/(omega_0*M);
ksi = 1/Q;
beta = V_A/V_D;
E = 4*alpha_2*V_D^2/(x_0*omega_0^2*M);
rho = alpha_1/(4*alpha_2*x_0^2);
% Omega_z = 2*m_p*omega_z/(M*omega_0);
Omega = 1.1;
omega = Omega*omega_0;
% g_1_tilde = g_1/(M*omega_0^2);
% g_2_tilde = g_1/(M*omega_0);
% ksi_tilde(tau) = ksi(tau/omega_0)/(M*omega_0^2*x_0);
% tau_1_tilde = omega_0*tau_1;
%% 其余暂定参数
L_S = [0,1;-1,-ksi];
tau_1_tilde = 0.1;
g_1_tilde = -0.01;
g_2_tilde = -0.01;
intensity = 0;
B = [0,0;g_1_tilde,g_2_tilde];

%% 时间区间的确定与噪声的生成
dim = 2;
m = 2;
N_koorn = 8;
step = 0.001;
tmax = 10;
tspan = 0:step:tmax;
t = -tau_1_tilde:step:0;
T = 0:step:tmax;
T_full = -tau_1_tilde:step:tmax;
stoch_process = bmotion(tspan);
stoch_process_deri = 1/step*diff(stoch_process);
stoch_process_deri = [stoch_process_deri , stoch_process_deri(end)];
W(2,:)=intensity.*stoch_process;
W_koorn = noise_2_koorn_noise(N_koorn,dim,W);



%% 噪声演示
% figure(1)
% subplot(2,4,1)
% plot(tspan,stoch_process);
% subplot(2,4,5)
% plot(tspan,stoch_process_deri);
% subplot(2,4,2)
% plot(tspan,out);
% subplot(2,4,6)
% plot(tspan,out_deri);
% subplot(2,4,3)
% plot(tspan,periodic_excit);
% subplot(2,4,7)
% plot(tspan,periodic_excit_deri);
% subplot(2,4,4)
% plot(tspan,music_excit);
% subplot(2,4,8)
% plot(tspan,music_excit_deri);
% drawnow

%% Koornwinder初始化
[koorn_poly_all,vec_koorn] = init_koorn(dim,N_koorn,t);
%% 计算
noise_indicator = 1;



for x0_1 = 0.1:0.05:0.1

    switch noise_indicator
        case 1
            W(2,:)=intensity.*stoch_process;
        case 2
            W(2,:)=intensity.*out;
        case 3
            W(2,:)=periodic_excit;
        case 4
            W(2,:)=music_excit;
        otherwise
            error('哈比下，选个噪声啊');
    end

    W(2,:) = W(2,:);
    W_koorn = noise_2_koorn_noise(N_koorn,dim,W);

    L_S=[0,1;-1,-ksi];
    % B=[0,0,0,0;gamma1,0,0,0;0,0,0,0;0,0,gamma2,0];
    C=[0,0;0,0];
    GN = generate_gammaN(dim,N_koorn,tau_1_tilde,L_S,B,C);
    % x0_1 = 0.1; 
    x0_2 = 0.1;
    x_0=[t*0+x0_1;t*0+x0_2];
    y_0=vec_re_koorn_approx(t,x_0,dim,N_koorn,'assigned_all',koorn_poly_all); %设定初值
    x_0_koorn_2_origin = koorn_coeff_2_FDE_func(t,y_0,dim,N_koorn,'assigned_all',koorn_poly_all);
    [t_origin,u_origin] = Euler_dde_MEMS_rectified(x_0,tspan,W,tau_1_tilde,@(a1,a2,a3)L_S*a2+B*a3+[0;-gamma*a2(1)^3]+gyroscope_excitation_period(E,beta,Omega,rho,a2,a1),@(a5,a6) 1);
    [t_koorn,u_koorn] = EulerMaruyama_MEMS_rectified(y_0,T,W_koorn, @(T,y) GN*y+vec_field_2_koorn_vec_field(N_koorn,dim,@(t,a,b,c,p) (gyroscope_nonlinear(p(1),a)+gyroscope_excitation_period(p(2),p(3),p(4),p(5),a,t)),y,T,tau_1_tilde,[gamma,E,beta,Omega,rho],'assigned_all',vec_koorn) ,@(T,y) eye(dim*N_koorn));
    %对一般dde求解：dx=f(x(t),x(t-tau))dt+g(x(t))dW(t)
    u_koorn_2_origin = gk_sol_to_origin(dim,u_koorn);
    
    %陀螺仪存在吸合现象，为此对解进行修正
    % [u_origin,test1] = pull_in_rectify(u_origin);
    % [u_koorn_2_origin,test2] = pull_in_rectify(u_koorn_2_origin);
    % u_koorn_obj = KoornTimeSeries(t_koorn,u_koorn,dim,N_koorn);
    % u_origin_obj = TimeSeries(t_origin,u_origin,dim);
    % u_koorn_2_origin_obj= TimeSeries(t_koorn,u_koorn_2_origin,dim);

    %填补约化解和原始解的初始值
    u_origin_full = [x_0 , u_origin(:,2:end)];
    u_koorn_2_origin_full = [x_0_koorn_2_origin, u_koorn_2_origin(:,2:end)];
    lsass = sol_2_koorn_sol(tau_1_tilde,dim,N_koorn,u_origin_full,T_full,0,'assigned_all',koorn_poly_all);


    %时间序列稀疏化
    interval = 500;
    t_origin_spar = timeseries_sparsify(t_origin, 2, interval);
    u_origin_spar = timeseries_sparsify(u_origin, 2, interval);
    t_koorn_sapr = timeseries_sparsify(t_koorn, 2, interval);
    u_koorn_2_origin_spar = timeseries_sparsify(u_koorn_2_origin, 2, interval);
    u_koorn_spar = timeseries_sparsify(u_koorn, 2, interval);
    lsass_spar = timeseries_sparsify(lsass, 2, interval);
    lsassobj = KoornTimeSeries(t_koorn_sapr,lsass_spar,dim,N_koorn);





    figure(2)
    for current_dim = 1:dim
        subplot(dim+1,max(N_koorn,dim+1),current_dim)
        plot(t_origin_spar,u_origin_spar(current_dim,:),'k',t_koorn_sapr,u_koorn_2_origin_spar(current_dim,:),'r') , axis([0 tmax -2 2]);
        hold on;
        plot(t_origin_spar, u_origin_spar(current_dim,:), 'kx', 'MarkerIndices', 1:20/step:length(t_origin_spar)) , axis([0 tmax -2 2]);
        plot(t_koorn_sapr, u_koorn_2_origin_spar(current_dim,:), 'ro', 'MarkerIndices', 1+0.5/step:20/step:length(t_koorn_sapr)) , axis([0 tmax -2 2]);
        hold off;
        xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel (['$X_{',num2str(current_dim),'}$'],'fontsize',13,'Interpreter','latex');
        grid on
    end
    subplot(dim+1,max(N_koorn,dim+1),dim+1)
    plot(u_origin_spar(1,:),u_origin_spar(2,:),'k',u_koorn_2_origin_spar(1,:),u_koorn_2_origin_spar(2,:),'r') , axis([-1 2 -1 2]);
    xlabel ('$X_1$','fontsize',13,'Interpreter','latex') ; ylabel ('$X_2$','fontsize',13,'Interpreter','latex');
    grid on
    for draw_num = 1:N_koorn
        for current_dim = 1:dim
            subplot(dim+1,max(N_koorn,dim+1),current_dim*max(N_koorn,dim+1)+draw_num)
            plot(t_koorn_sapr(1:end),u_koorn_spar(current_dim+(draw_num-1)*dim,1:end),'b')
            xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel (['$y_{',num2str(current_dim+(draw_num-1)*dim),'}$'],'fontsize',13,'Interpreter','latex');
            grid on
        end
    end
    drawnow

    figure(3)
    plot_K(lsassobj)
    
    

end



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
