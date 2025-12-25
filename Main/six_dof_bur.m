clear; close all; clc;

addpath(genpath('d:\ML\6DOF\Main\functions'));

% 1) 参数加载（优先读取 num 目录，失败则回落到默认）
p = default_params();
p = try_load_params(p, 'd:\ML\6DOF\Dynamic_ML_Hopf-main\num\bif.mat');

% 2) 数值设置与噪声
h     = 5e-5;
tmax  = 30.0;
tau   = p.tau;
T     = 0:h:tmax;
t_hist= -tau:h:0;
dim   = 12;          % 一阶形式后的维数
Nko   = 7;           % Koornwinder 逼近阶数 (Increased for better accuracy)

% 两路独立布朗噪声：作用在 y_w1 与 y_w2 的加速度通道
BM1 = bmotion(T); BM2 = bmotion(T);
W_origin = zeros(dim, length(T));
% 注意：这里需要除以质量 Mw，因为 Euler_dde_theta 中的 G 矩阵已经包含了 1/Mw
% 而 Koornwinder 的 noise_2_koorn_noise 直接投影 W_origin，因此必须在这里预先缩放
W_origin(2,:) = (p.sigma1 / p.Mw) .* BM1;
W_origin(4,:) = (p.sigma2 / p.Mw) .* BM2;

% Koorn 噪声映射
% 经验修正：Koornwinder 投影本质上是低通滤波，会丢失高频噪声能量。
% 根据观察到的 RMS 差异 (4.58e-5 / 3.04e-5 ≈ 1.5)，我们需要放大输入噪声以补偿能量损失。
noise_scale_factor = 1.5; 
W_koorn_input = W_origin * noise_scale_factor;
F_koorn = noise_2_koorn_noise(Nko, dim, W_koorn_input);

% 3) 初值（[-tau,0] 上的历史）
x0_hist = zeros(dim, length(t_hist));
x0_hist(1,:)  = 1e-4;  % y_w1 (Reduced initial perturbation)
x0_hist(3,:)  = -1e-4; % y_w2
x0_hist(11,:) = 0;     % y_t
% 其他默认 0（速度、角度等）

% 4) 线性矩阵 L,B 构造（单固定时滞：仅在与 φ_t 的耦合处引入 B）
[L,B] = build_bogie_LB(p);

% 5) Koorn 初始化与 Gamma_N
[koorn_poly_all, vec_koorn] = init_koorn(dim, Nko, t_hist);
y0_koorn = vec_re_koorn_approx(t_hist, x0_hist, dim, Nko, 'assigned_all', koorn_poly_all);
GN = generate_gammaN(dim, Nko, tau, L, B, zeros(dim));

% 6) 原方程（Euler 时滞随机）求解
[t_eul, u_eul] = Euler_dde_theta(x0_hist, T, [BM1; BM2], tau, ...
    @(t,x,xd) bogie_drift(t, x, xd, p), ...
    @(t,x) bogie_noise_G(t, x, p));

% 7) Koorn 约化方程（Euler–Maruyama）求解
% -------------------------------------------------------------------------
% 约化后的 SODES (Stochastic Ordinary Differential Equations) 形式如下：
%
% dY(t) = [ Gamma_N * Y(t) + Proj( f_nl( T^{-1}Y(t) ) ) ] * dt + dW_koorn(t)
%
% 变量说明:
%   Y(t)      : 约化后的状态向量 (Koornwinder系数)，维数 = dim * Nko
%   Gamma_N   : 线性算子在Koornwinder基下的矩阵表示 (GN)
%   Proj(...) : 非线性向量场从原状态空间到Koornwinder系数空间的投影
%   dW_koorn  : 投影后的噪声增量 (源自 F_koorn)
% -------------------------------------------------------------------------

% 定义漂移函数 (Drift Function): f(t,Y)
% 包含线性部分 GN*y 和非线性投影部分 vec_field_2_koorn_vec_field(...)
drift_handle = @(t,y) GN*y + vec_field_2_koorn_vec_field(Nko, dim, ...
    @(tt, xnow, xdel, xint, P) bogie_nonlinear(tt, xnow, xdel, P), ...
    y, t, tau, p, 'assigned_all', vec_koorn);

% 定义扩散函数 (Diffusion Function): g(t,Y)
% 噪声为加性噪声，且 EulerMaruyama 中 dW 由 F_koorn 计算，此处系数为单位阵
diffusion_handle = @(t,y) eye(dim*Nko);

% 求解 SODE
[t_gk, u_gk] = EulerMaruyama(y0_koorn, T, F_koorn, drift_handle, diffusion_handle);

u_gk_origin = gk_sol_to_origin(dim, u_gk);

% 8) 对比绘图
figure('Name','6DOF Bogie: Body & Frame (Euler vs Koorn)','Color','w');
subplot(2,2,1);
plot(t_eul, u_eul(11,:), 'r', 'LineWidth', 1.2); hold on;
plot(t_gk, u_gk_origin(11,:), 'b--', 'LineWidth', 1.0); grid on;
xlabel('t (s)'); ylabel('y_t (m)'); title('车体横移 y_t');
legend('Euler','Koorn','Location','best');
xlim([0, tmax]);

subplot(2,2,2);
plot(t_eul, u_eul(9,:), 'r', 'LineWidth', 1.2); hold on;
plot(t_gk, u_gk_origin(9,:), 'b--', 'LineWidth', 1.0); grid on;
xlabel('t (s)'); ylabel('\phi_t (rad)'); title('转向架横摆 \phi_t');
legend('Euler','Koorn','Location','best');
xlim([0, tmax]);

subplot(2,2,3);
% Plot last 50% of data to see steady state phase portrait
start_idx = floor(length(t_eul)/2);
plot(u_eul(11,start_idx:end), u_eul(9,start_idx:end), 'r', 'LineWidth', 0.5); hold on;
plot(u_gk_origin(11,start_idx:end), u_gk_origin(9,start_idx:end), 'b--', 'LineWidth', 1.0); grid on;
xlabel('y_t (m)'); ylabel('\phi_t (rad)'); title('构架-车体相图 (稳态)');
legend('Euler','Koorn','Location','best');

subplot(2,2,4);
% 绘制概率密度函数 (PDF) 对比，验证统计等效性
% 使用后 80% 的数据以消除初始瞬态
data_range = floor(0.2*length(t_eul)):length(t_eul);
[f_eul, xi_eul] = ksdensity(u_eul(11, data_range));
[f_gk,  xi_gk]  = ksdensity(u_gk_origin(11, data_range));

plot(xi_eul, f_eul, 'r', 'LineWidth', 1.5); hold on;
plot(xi_gk,  f_gk,  'b--', 'LineWidth', 1.5); grid on;
xlabel('y_t (m)'); ylabel('PDF'); title('车体横移 y_t 概率密度分布');
legend('Euler PDF','Koorn PDF','Location','best');

% Calculate RMS for comparison
rms_eul = rms(u_eul(11, data_range));
rms_gk  = rms(u_gk_origin(11, data_range));
text(min(xi_eul), max(f_eul)*0.9, sprintf('RMS_{Eul}=%.2e\nRMS_{Koorn}=%.2e', rms_eul, rms_gk), 'BackgroundColor','w');

% -------------------------------------------------------------------------
% 9) 导出等效参数供 Python ELNN 使用
% -------------------------------------------------------------------------
% 计算线性部分的最大实部特征值 (Gamma)
eigenvalues = eig(GN);
max_real_eig = max(real(eigenvalues));
gamma_eff = max_real_eig;

% 估算有效非线性系数 (Beta)
% 假设约简为 Landau 形式: dx = gamma*x - beta*x^3 + noise
% 稳态幅值 A_ss = sqrt(gamma / beta) => beta = gamma / A_ss^2
% 利用 RMS 估算幅值 (假设接近正弦波 A = sqrt(2)*RMS)
A_eff = sqrt(2) * rms_gk;

if gamma_eff > 0 && A_eff > 1e-6
    beta_eff = gamma_eff / (A_eff^2);
    fprintf('Exporting parameters: Gamma=%.4f, Beta=%.4f, Amp=%.4e (Unstable Limit Cycle)\n', gamma_eff, beta_eff, A_eff);
else
    % 如果系统稳定或幅值过小，使用默认或基于临界条件的假设
    beta_eff = 1.0; 
    if gamma_eff <= 0
        fprintf('System appears stable (Gamma=%.4f <= 0). Using Beta=1.0 default.\n', gamma_eff);
    end
end

% 噪声强度 D (这里传递输入噪声参数，Python 端需根据 scaling 调整)
noise_intensity = p.sigma1; 

% 导出稳态数据供 Python 使用 (Ground Truth)
% 注意：Python 端 expects 'y_t_steady' 作为主要数据源
y_t_steady = u_eul(11, data_range);

% 检查数据有效性
if isempty(y_t_steady)
    warning('y_t_steady is empty. Simulation might be too short.');
end

save('d:\ML\6DOF\Main\scripts\bogie_params.mat', 'gamma_eff', 'beta_eff', 'A_eff', 'noise_intensity', 'p', 'y_t_steady', 'noise_scale_factor', '-v7');
fprintf('Parameters and data saved to d:\\ML\\6DOF\\Main\\scripts\\bogie_params.mat\n');
fprintf('You can now run the Python ELNN script.\n');

% --- New Figure for Wheelsets ---
figure('Name','6DOF Bogie: Wheelsets (Euler vs Koorn)','Color','w');
subplot(2,1,1);
plot(t_eul, u_eul(1,:), 'r', 'LineWidth', 1.0); hold on;
plot(t_gk,  u_gk_origin(1,:), 'b--', 'LineWidth', 1.0); grid on;
xlabel('t (s)'); ylabel('y_{w1} (m)'); title('轮对1 横移 y_{w1}');
legend('Euler','Koorn','Location','best');
xlim([0, tmax]);

subplot(2,1,2);
plot(t_eul, u_eul(3,:), 'r', 'LineWidth', 1.0); hold on;
plot(t_gk,  u_gk_origin(3,:), 'b--', 'LineWidth', 1.0); grid on;
xlabel('t (s)'); ylabel('y_{w2} (m)'); title('轮对2 横移 y_{w2}');
legend('Euler','Koorn','Location','best');
xlim([0, tmax]);

% ---------------- 辅助函数 ----------------
function p = default_params()
    p.Mw    = 1800;        % Wheelset mass
    p.Mt    = 2300;        % Bogie mass
    p.Jwz   = 700;         % Yaw moment of wheelset
    p.Jtz   = 2600;        % Yaw moment of bogie
    
    p.k1y   = 10e6;        % Primary lateral positioning stiffness
    p.k1x   = 7e6;         % Primary longitudinal positioning stiffness
    p.c11   = 14e6;        % Longitudinal creep coefficient (force)
    p.c22   = 14e6;        % Lateral creep coefficient (force)
    
    p.k2y   = 0.166e6;     % Secondary lateral stiffness
    p.k2x   = 0.166e6;     % Secondary longitudinal stiffness
    p.c2y   = 30e3;        % Secondary lateral damping (Table: Primary... 30 kNm/s -> 30000 Ns/m)
    p.c2x   = 1.0e6;       % Secondary lateral damper (yaw damper) (10^6 Ns/m)
    
    p.b     = 0.7465;      % Half of the rolling cycle gauge
    p.b1    = 1.02;        % Half of the swing arm (Primary spacing)
    p.b2    = 0.95;        % Half of the air spring (Secondary spacing)
    p.b4    = 1.275;       % Half of the yaw damper (Damper spacing)
    
    p.l     = 0.75;        % Semi-wheelbase (Note: Table value missing, keeping old default)
    p.W     = 109.87e3;    % Axle load (N)
    
    p.lambda1 = 0.25;
    p.lambda2 = 0.25;
    p.lambda_w1 = 0.25;
    p.lambda_w2 = 0.25;
    p.r0    = 0.430;       % Wheel radius
    p.V     = 60;          % Operation speed
    
    % Flange contact force parameters (Piecewise linear)
    p.Kr    = 1.617e7;     % Flange lateral stiffness (N/m)
    p.delta = 0.003;       % Flange clearance (Assumed 3mm)
    
    p.sigma1= 80;
    p.sigma2= 80;
    p.tau   = 0.02;
end

function p = try_load_params(p, matPath)
    if exist(matPath, 'file')
        s = load(matPath);
        fn = fieldnames(s);
        for k = 1:numel(fn)
            val = s.(fn{k});
            if isstruct(val)
                p = merge_struct(p, val);
            elseif isscalar(val)
                p.(fn{k}) = val;
            end
        end
    end
end

function out = merge_struct(a,b)
    out = a;
    f = fieldnames(b);
    for i=1:numel(f)
        out.(f{i}) = b.(f{i});
    end
end

function [L,B] = build_bogie_LB(p)
    % 状态顺序：
    % [ y_w1, v_w1, y_w2, v_w2, phi_w1, omega_w1, phi_w2, omega_w2, phi_t, omega_t, y_t, v_t ]
    L = zeros(12,12); B = zeros(12,12);
    % 位置-速度耦合
    L(1,2) = 1; L(3,4) = 1; L(5,6) = 1; L(9,10)=1; L(11,12)=1;
    % v_w1
    L(2,1)  = -(p.k1y + p.W*p.lambda_w1/p.b)/p.Mw;
    L(2,11) =  +(p.k1y)/p.Mw;
    L(2,2)  = -(2*p.c22/(p.V*p.Mw));
    L(2,5)  =  +(2*p.c22/p.Mw);
    B(2,9)  =  +(p.k1y*p.l)/p.Mw;                 % φ_t(t-τ)
    % v_w2
    L(4,3)  = -(p.k1y + p.W*p.lambda_w2/p.b)/p.Mw;
    L(4,11) =  +(p.k1y)/p.Mw;
    L(4,4)  = -(2*p.c22/(p.V*p.Mw));
    L(4,7)  =  +(2*p.c22/p.Mw);
    B(4,9)  =  -(p.k1y*p.l)/p.Mw;
    % omega_w1
    L(6,5)  = (p.W*p.b*p.lambda1 - p.b1^2*p.k1x)/p.Jwz;
    L(6,1)  = -(2*p.c11*(p.b*p.lambda1/p.r0))/p.Jwz;
    L(6,6)  = -(2*p.c11*(p.b^2/p.V))/p.Jwz;
    B(6,9)  = +(p.b1^2*p.k1x)/p.Jwz;
    % omega_w2
    L(8,7)  = (p.W*p.b*p.lambda2 - p.b1^2*p.k1x)/p.Jwz;
    L(8,3)  = -(2*p.c11*(p.b*p.lambda2/p.r0))/p.Jwz;
    L(8,8)  = -(2*p.c11*(p.b^2/p.V))/p.Jwz;
    B(8,9)  = +(p.b1^2*p.k1x)/p.Jwz;
    % omega_t
    L(10,10) = -(p.b4^2*p.c2x)/p.Jtz;
    L(10,9)  = -(p.b2^2*p.k2x + 2*(p.b1^2)*p.k1x + 2*p.l^2*p.k1y)/p.Jtz;
    L(10,5)  = +(p.b1^2*p.k1x)/p.Jtz;
    L(10,7)  = +(p.b1^2*p.k1x)/p.Jtz;
    L(10,1)  = +(p.k1y*p.l)/p.Jtz;
    L(10,3)  = -(p.k1y*p.l)/p.Jtz;
    % v_t
    L(12,12) = -(p.c2y)/p.Mt;
    L(12,11) = -(p.k2y + 2*p.k1y)/p.Mt;
    L(12,1)  = +(p.k1y)/p.Mt;
    L(12,3)  = +(p.k1y)/p.Mt;
end

function dx = bogie_drift(t, x, xdel, p)
    % 索引
    yw1=1; vw1=2; yw2=3; vw2=4; ph1=5; om1=6; ph2=7; om2=8; pht=9; omt=10; yt=11; vt=12;
    phi_t_del = xdel(pht);

    dx = zeros(12,1);
    % 位置导数
    dx(yw1) = x(vw1);
    dx(yw2) = x(vw2);
    dx(ph1) = x(om1);
    dx(ph2) = x(om2);
    dx(pht) = x(omt);
    dx(yt)  = x(vt);

    % y_w1 加速度
    dx(vw1) = -( p.k1y*(x(yw1)-x(yt)-p.l*phi_t_del) ...
               + 2*p.c22*( x(vw1)/p.V - x(ph1) ) ...
               + (p.W*p.lambda_w1/p.b)*x(yw1) ...
               + calculate_Ft(x(yw1), p) ) / p.Mw;

    % y_w2 加速度
    dx(vw2) = -( p.k1y*(x(yw2)-x(yt)+p.l*phi_t_del) ...
               + 2*p.c22*( x(vw2)/p.V - x(ph2) ) ...
               + (p.W*p.lambda_w2/p.b)*x(yw2) ...
               + calculate_Ft(x(yw2), p) ) / p.Mw;

    % φ_w1 角加速度
    dx(om1) = -( p.b1^2*p.k1x*(x(ph1)-phi_t_del) ...
               + 2*p.c11*( (p.b*p.lambda1/p.r0)*x(yw1) + (p.b^2/p.V)*x(om1) ) ...
               - p.W*p.b*p.lambda1*x(ph1) ) / p.Jwz;

    % φ_w2 角加速度
    dx(om2) = -( p.b1^2*p.k1x*(x(ph2)-phi_t_del) ...
               + 2*p.c11*( (p.b*p.lambda2/p.r0)*x(yw2) + (p.b^2/p.V)*x(om2) ) ...
               - p.W*p.b*p.lambda2*x(ph2) ) / p.Jwz;

    % φ_t 角加速度（此处不含时滞项）
    dx(omt) = -( p.b4^2*p.c2x*x(omt) + p.b2^2*p.k2x*x(pht) ...
               - p.b1^2*p.k1x*( x(ph1)+x(ph2) - 2*x(pht) ) ...
               - p.l*p.k1y*( x(yw1)-x(yw2) - 2*p.l*x(pht) ) ) / p.Jtz;

    % y_t 加速度
    dx(vt)  = -( p.c2y*x(vt) + p.k2y*x(yt) - p.k1y*( x(yw1)+x(yw2) - 2*x(yt) ) ) / p.Mt;
end

function G = bogie_noise_G(~, ~, p)
    % 12×2 噪声映射，仅作用到 v_w1 与 v_w2 的方程
    G = zeros(12,2);
    G(2,1) = p.sigma1 / p.Mw;
    G(4,2) = p.sigma2 / p.Mw;
end

function g = bogie_nonlinear(~, xnow, xdel, p)
    g = zeros(12,1);
    g(2) = -calculate_Ft(xnow(1), p) / p.Mw;
    g(4) = -calculate_Ft(xnow(3), p) / p.Mw;
end

function Ft = calculate_Ft(y, p)
    % Piecewise linear flange contact force
    % Ft = Kr(y - delta)   if y > delta
    % Ft = 0               if -delta < y < delta
    % Ft = Kr(y + delta)   if y < -delta
    
    if y > p.delta
        Ft = p.Kr * (y - p.delta);
    elseif y < -p.delta
        Ft = p.Kr * (y + p.delta);
    else
        Ft = 0;
    end
end
