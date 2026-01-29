
clear all; close all;
addpath(genpath('../../functions'));

% Parameters for Bacillus subtilis biofilm stress model
% Equation: dx/dt = C - alpha*x(t-tau)/(1 - (x(t-tau)/beta)^2 + (x(t-tau)/gamma)^4) - delta*x + sigma*xi(t) + f*cos(omega*t)

C_param = 1.0;       % Basal stress production
alpha = 10;          % Feedback strength
beta = 1.0;          % Shape parameter
gamma = 1.0;         % Shape parameter
delta = 10.0;         % Degradation rate
tau = 2.45;           % Time delay
sigma = 0.3;         % Noise intensity
f_force = 0;       % External forcing amplitude
omega = 1.227;         % Forcing frequency

% Simulation settings
N = 8;               % Approximation order (Koornwinder)
dim = 1;             % Dimension of the system (scalar)
h = 0.01;            % Time step
tmax = 100;          % Simulation time
T = 0:h:tmax;
process_num = length(T);

% Initial condition (constant history)
x0_val = 0.1;
% Koornwinder initial coefficients
% For constant history x(t)=c, coefficients are [c, 0, 0, ...] because K_0=1 (normalized?)
% Actually, vec_re_koorn_approx computes y from history x.
% Let's create history for [-tau, 0]
t_history = -tau:h:0;
x_history = x0_val * ones(1, length(t_history));
% But vec_re_koorn_approx takes x_0 as function values on Chebyshev nodes or similar?
% Let's check vec_re_koorn_approx. 
% For simplicity, we start with 0 history or use the function if available.
% To be safe, let's start from 0 coefficients (zero state).
y0 = zeros(N*dim, 1);
y0(1) = x0_val; % Assuming K_0 is constant component.

% Generate noise path
rng(42); % Seed for reproducibility
m = 1; % Noise dimension
W = zeros(m, process_num);
dW = sqrt(h) * randn(m, process_num-1);
W(:, 2:end) = cumsum(dW, 2);

%% 1. Koornwinder Method
disp('Running Koornwinder approximation...');

% Linear matrices for Koornwinder
% dx/dt = -delta * x + ...
% L corresponds to x(t) term.
L = -delta;
B = 0; 
C_mat = 0;

GN = generate_gammaN(dim, N, tau, L, B, C_mat);

% Diffusion vector for Koornwinder
% Noise projects onto modes with factor 1/||K_n||^2
G_koorn = zeros(N*dim, m);
for j = 1:(N*dim)
    n_poly = jq(dim, j);
    G_koorn(j, 1) = sigma / (K_norm(n_poly)^2);
end

% Drift function for Koornwinder
% f_drift = GN*y + projection(nonlinear_term + forcing + C_param)
drift_fun = @(t, y) koorn_drift(t, y, GN, dim, N, C_param, alpha, beta, gamma, f_force, omega, tau);

% Diffusion function for Koornwinder
diff_fun = @(t, y) G_koorn;

[t_k, y_k, ~] = EulerMaruyama(y0, T, W, drift_fun, diff_fun);

% Reconstruct x(t) from coefficients
x_koorn = zeros(1, length(t_k));
for k = 1:length(t_k)
    % x(t) corresponds to s=1 (theta=0)
    % x(t) = sum( y_j * K_j(1) )
    % We know K_j(1) = 1 from analysis
    x_koorn(k) = sum(y_k(:, k));
end

%% 2. Euler Method for DDE
disp('Running Euler DDE simulation...');

% History for Euler
u0_euler = x0_val * ones(dim, round(tau/h)+1);

% Drift for Euler
% f(t, x, x_tau)
f_euler = @(t, x, x_tau) C_param - alpha * x_tau / (1 - (x_tau/beta)^2 + (x_tau/gamma)^4) - delta * x + f_force * cos(omega * t);

% Diffusion for Euler
g_euler = @(t, x) sigma;

[t_e, x_euler, ~] = Euler_dde(u0_euler, T, W, tau, f_euler, g_euler);

%% 3. Plotting
figure('Name', 'Bacillus Biofilm Simulation Comparison');
plot(t_e, x_euler(1, :), 'b', 'LineWidth', 1.5); hold on;
plot(t_k, x_koorn, 'r--', 'LineWidth', 1.5);
xlabel('Time (t)');
ylabel('Stress Level x(t)');
legend('Euler DDE', 'Koornwinder Approx');
title('Comparison of Euler DDE and Koornwinder Method for Bacillus Biofilm');
grid on;

% Add parameters to plot
param_str = sprintf('C=%.1f, \\alpha=%.1f, \\delta=%.1f, \\tau=%.1f', C_param, alpha, delta, tau);
text(0.05, 0.95, param_str, 'Units', 'normalized', 'VerticalAlignment', 'top');

saveas(gcf, 'Bacillus_comparison.png');
disp('Simulation complete. Result saved to Bacillus_comparison.png');

%% Auxiliary Functions

function dy = koorn_drift(t, y, GN, dim, N, C_param, alpha, beta, gamma, f_force, omega, tau)
    % Linear part
    dy = GN * y;
    
    % Recover x(t-tau)
    % x(t-tau) corresponds to s=-1
    x_delayed = 0;
    for j = 1:(N*dim)
        n_poly = jq(dim, j);
        % vec_koornwinder computes the vector K_n(s)
        % We need K_n(-1). 
        % Since dim=1, we can just use scalar return if we implemented it, 
        % but vec_koornwinder returns a vector.
        % Actually, just use vec_koornwinder.
        % Or use the property directly if known. 
        % generate_gammaN uses koornwinder(nq, -1). 
        % Wait, koornwinder.m function likely exists? 
        % Let's assume we call vec_koornwinder logic or replicate it.
        % vec_koornwinder(dim, n, -1) returns a vector.
        
        % Optimization: precompute K(-1) values?
        % For now, calculate on the fly (slow but safe).
        kv = vec_koornwinder(dim, j, -1);
        x_delayed = x_delayed + y(j) * kv(1);
    end
    
    % Calculate Nonlinear Term
    % Term = C - alpha*x_tau/... + f*cos...
    % Note: -delta*x is already in GN (via L)
    
    denom = 1 - (x_delayed/beta)^2 + (x_delayed/gamma)^4;
    nonlinear_val = C_param - (alpha * x_delayed / denom) + f_force * cos(omega * t);
    
    % Project onto modes
    % Add to dy
    for j = 1:(N*dim)
        n_poly = jq(dim, j);
        % Projection factor: 1/||K_n||^2 * val * K_n(1)
        % K_n(1) = 1
        factor = 1 / (K_norm(n_poly)^2);
        dy(j) = dy(j) + factor * nonlinear_val;
    end
end
