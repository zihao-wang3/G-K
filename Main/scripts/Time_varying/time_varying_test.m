clear; close;
% dx(t) = ( a*x(t) + b*x(t-tau(t)) - epsilon*alpha*x(t)^3 +
% epsilon*A_0*cos(omega_0*t)*x(t) )dt + sqrt(epsilon)*x(t)*dW(t)
% 不妨令 tau(t) = sin(Omega*t)


%% 原始参数
a = -1;
b = -4;
epsilon = 0.1;
alpha = 1;
A_0 = 1;
omega_0 = 0.00818;
Omega = 40;
%% 时间区间的确定与噪声的生成
dim = 1;
m = 1;
N_koorn = 8;
step = 0.001;
tmax = 30;
tau_fixed = 0.4;
tau_base = 2;
tau_varying_amp = 2;
tau_max = tau_base + tau_varying_amp;
tau_varying = @(t) tau_base + tau_varying_amp*sin(Omega*t);
tspan = 0:step:tmax;
t = -tau_max:step:0;
T = 0:step:tmax;
T_full = -tau_max:step:tmax;
stoch_process = bmotion(tspan);
stoch_process_deri = 1/step*diff(stoch_process);
stoch_process_deri = [stoch_process_deri , stoch_process_deri(end)];
W= sqrt(epsilon).*stoch_process;
% W_koorn = noise_2_koorn_noise(N_koorn,dim,W);
%% Koornwinder初始化
[koorn_poly_all,vec_koorn] = init_koorn(dim,N_koorn,t);

%%求解
L_S=0;
B = 0;
C=0;
GN = generate_gammaN(dim,N_koorn,tau_max,L_S,B,C);
x0 = 0.1;

x_0=t*0+x0;
y_0=vec_re_koorn_approx(t,x_0,dim,N_koorn,'assigned_all',koorn_poly_all); %设定初值
x_0_koorn_2_origin = koorn_coeff_2_FDE_func(t,y_0,dim,N_koorn,'assigned_all',koorn_poly_all);
[t_origin,u_origin] = Euler_dde_tv(x_0,tspan,W,tau_max,tau_fixed,@(a) tau_varying(a),@(a1,a2,a3,a4)a*a2+b*a4 -epsilon*alpha*a2^3+epsilon*A_0*cos(omega_0*a1)*a2,@(a5,a6) a6);
[t_koorn,u_koorn] = EulerMaruyama(y_0,T,W, @(t,y) GN*y+vec_field_2_koorn_vec_field_tv(N_koorn,dim,@(t,a1,p,a2,a3) (a*a1+b*a3  - epsilon*alpha*a1^3 + epsilon*A_0*cos(omega_0*t)*a1) ,y,t,tau_max,tau_fixed,@(a) tau_varying(a),[]) ,@(a5,a6) vec_field_2_koorn_vec_field(N_koorn,dim,@(tt,aa,bb,cc,pp) aa,a6,a5,tau_max,[]));
%对一般dde求解：dx=f(x(t),x(t-tau))dt+g(x(t))dW(t)
u_koorn_2_origin = gk_sol_to_origin(dim,u_koorn);

plot(t_origin,u_origin,'r',t_koorn,u_koorn_2_origin,'b')
drawnow
hold on

function dX = gyroscope_nonlinear(gamma,X)
dX = [0;-gamma*X(1)^3];
end

function dX = gyroscope_excitation_period(E,beta,Omega,rho,X,tau)
dX = [0;E*beta*cos(Omega*tau)+E*rho*(1+beta*cos(Omega*tau))^2/(1-X(1))^2-E*rho*(1-beta*cos(Omega*tau))^2/(1+X(1))^2];
end

function f = ksi_tilde(tspan,ksi,tau)
f = interp1(tspan,ksi,tau,"linear");
end
