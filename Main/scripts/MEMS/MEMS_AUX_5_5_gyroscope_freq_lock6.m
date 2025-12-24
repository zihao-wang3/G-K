clear; close; clc;

V_A_min = 353;
V_A_max = 354.4;
h_V_A = 0.1;
V_A_range = V_A_min:h_V_A:V_A_max; % 横坐标范围
ind_max_V_A = length(V_A_range);

Omega_min = 1.2272;
Omega_max = 1.2276;
h_omega = 0.00001;
Omega_list = Omega_min:h_omega:Omega_max;
ind_max_Omega = length(Omega_list);

% 预分配矩阵
freq_amp = zeros(ind_max_V_A,ind_max_Omega);
freq_amp_koorn = zeros(ind_max_V_A,ind_max_Omega);
amp_max = zeros(1,ind_max_V_A);
amp_max_koorn = zeros(1,ind_max_V_A);
freq_max_index = zeros(1,ind_max_V_A);
freq_max_index_koorn = zeros(1,ind_max_V_A);
freq_max = zeros(1,ind_max_V_A);
freq_max_koorn = zeros(1,ind_max_V_A);

% 加载数据
for j = 1:ind_max_V_A
    index = sprintf('%03d', j);
    load(['MEMS_freqlock6_data', index, '.mat']);
    freq_amp(j, :) = amp_omega(1, :);
    freq_amp_koorn(j, :) = amp_omega(2, :);
    [amp_max(j), freq_max_index(j)] = max(amp_omega(1, :));
    [amp_max_koorn(j), freq_max_index_koorn(j)] = max(amp_omega(2, :));
    freq_max(j) = Omega_list(freq_max_index(j));
    freq_max_koorn(j) = Omega_list(freq_max_index_koorn(j));
end

% 绘图
figure(1);
hold on;
for j = 1:ind_max_V_A
    % 绘制 freq_amp（红色半透明粗实线）
    p1 = plot(Omega_list, freq_amp(j, :), 'r', 'LineWidth', 2); % 粗实线
    p1.Color(4) = 0.2+0*j/60; % 设置透明度 (4是Alpha通道)
    % 绘制 freq_amp_koorn（蓝色线条）
    plot(Omega_list, freq_amp_koorn(j, :), 'b--'); % 虚线
end
xlabel('$\Omega = \omega / \omega_0$', 'Interpreter', 'latex'); % 横坐标标签
ylabel('$A_1$', 'Interpreter', 'latex'); % 纵坐标标签
grid on; % 添加网格
hold off;

figure(2);
subplot(1,2,1)
hold on;
    % 绘制 freq_amp（红色半透明粗实线）
    p1 = plot(V_A_range,amp_max, 'r', 'LineWidth', 2); % 粗实线
    p1.Color(4) = 0.2; % 设置透明度 (4是Alpha通道)
    % 绘制 freq_amp_koorn（蓝色线条）
    plot(V_A_range,amp_max_koorn, 'b--'); % 虚线
title('Maximum of Peak Amplitude','Interpreter', 'latex'); % 图标题
xlabel('$V_A$', 'Interpreter', 'latex'); % 横坐标标签
ylabel('$A_1$', 'Interpreter', 'latex'); % 纵坐标标签
grid on; % 添加网格
hold off;

subplot(1,2,2)
hold on;
    % 绘制 freq_amp（红色半透明粗实线）
    p1 = plot(V_A_range,freq_max, 'r', 'LineWidth', 2); % 粗实线
    p1.Color(4) = 0.2; % 设置透明度 (4是Alpha通道)
    % 绘制 freq_amp_koorn（蓝色线条）
    plot(V_A_range,freq_max_koorn, 'b--'); % 虚线
title('Maximum of Peak External Frequency','Interpreter', 'latex'); % 图标题
xlabel('$V_A$', 'Interpreter', 'latex'); % 横坐标标签
ylabel('$\Omega = \omega / \omega_0$', 'Interpreter', 'latex'); % 纵坐标标签
grid on; % 添加网格
hold off;
