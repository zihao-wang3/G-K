t = tiledlayout(4, 9); % 创建 4x9 的布局

for j = 1:12
    % 加载数据
    index = sprintf('%02d', j);
    load(['MEMS_sweeping_data2', index, '.mat']);
    
    % 绘制第一个图
    nexttile;
    imagesc([-0.15, 0.15], [-1, 1], pull_in_parameter_space_ori);
    set(gca, 'YDir', 'normal', 'CLim', [0, 1]); % 单独设置当前子图的 clim
    colormap(gca, parula); % 单独设置当前子图的 colormap

    % 绘制第二个图
    nexttile;
    imagesc([-0.15, 0.15], [-1, 1], pull_in_parameter_space_koorn);
    set(gca, 'YDir', 'normal', 'CLim', [0, 1]);
    colormap(gca, parula);

    % 绘制差值图
    nexttile;
    imagesc([-0.15, 0.15], [-1, 1], abs(pull_in_parameter_space_ori - pull_in_parameter_space_koorn));
    set(gca, 'YDir', 'normal', 'CLim', [0, 1]);
    colormap(gca, parula);
end

% 设置全局标题和轴标签
sgtitle('Stable/Unstable Area','Interpreter','latex'); % 添加全局标题
xlabel(t, '$\tilde{g_2}$','Interpreter','latex'); % 添加全局 X 轴标签
ylabel(t, '$\tilde{g_1}$','Interpreter','latex'); % 添加全局 Y 轴标签

