clear; close all; clc;

Omega_min = 0.90;
Omega_max = 1.1;
h_omega = 0.001;
Omega_range = Omega_min:h_omega:Omega_max; % 横坐标范围
ind_max = length(Omega_range);

% 预分配矩阵
freq_amp = zeros(9, ind_max);
freq_amp_koorn = zeros(9, ind_max);

% 加载数据
for j = 1:9
    index = sprintf('%01d', j);
    load(['MEMS_freqamp_data', index, '.mat']);
    freq_amp(j, :) = amp_omega(1, :);
    freq_amp_koorn(j, :) = amp_omega(2, :);
end

% 绘图
figure(1);
hold on;
V_A_values = 10:5:50; % 对应V_A值
legend_entries = cell(1, 18); % 创建图例条目

for j = 1:9
    % 绘制 freq_amp（红色半透明粗实线）
    p1 = plot(Omega_range, freq_amp(j, :), 'r', 'LineWidth', 2); % 粗实线
    p1.Color(4) = 0.2+5*j/60; % 设置透明度 (4是Alpha通道)
    legend_entries{2*j-1} = ['$V_A = \,$', num2str(V_A_values(j)), ' Origin'];
    
    % 绘制 freq_amp_koorn（蓝色线条）
    plot(Omega_range, freq_amp_koorn(j, :), 'b--', 'DisplayName', ['V_A = ', num2str(V_A_values(j)), ' GK-reduced']); % 虚线
    legend_entries{2*j} = ['$V_A = \,$', num2str(V_A_values(j)), ' GK-reduced'];
end
axis([0.9 1.1 -inf inf])
xlabel('$\Omega = \omega / \omega_0$', 'Interpreter', 'latex'); % 横坐标标签
ylabel('$A_1$', 'Interpreter', 'latex'); % 纵坐标标签
title('Frequency-Amplitude Diagram','Interpreter', 'latex'); % 图标题
legend(legend_entries, 'Location', 'eastoutside', 'Interpreter', 'latex'); % 添加图例
grid on; % 添加网格
hold off;
