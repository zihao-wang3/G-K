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
omega = 0.995*omega_0;
Omega = omega/omega_0;
% g_1_tilde = g_1/(M*omega_0^2);
% g_2_tilde = g_1/(M*omega_0);
% ksi_tilde(tau) = ksi(tau/omega_0)/(M*omega_0^2*x_0);
% tau_1_tilde = omega_0*tau_1;
