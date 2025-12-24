function avgPeriod = period_by_peak(u_fft,time)
% 假设 x 是你的信号，t 是对应的时间向量
x = u_fft; % 示例信号
t = linspace(0, time, length(x)); % 示例时间向量

% 使用 findpeaks 找到局部极大值及其对应的时间索引
[peaks, locs] = findpeaks(x, t);

% 输出局部极大值的数量
numPeaks = length(peaks);
%fprintf('局部极大值的个数: %d\n', numPeaks);

% 计算极大值之间的时间差
if numPeaks > 1
    timeIntervals = diff(locs); % 时间差
    avgPeriod = mean(timeIntervals); % 平均周期
    %fprintf('平均周期: %.4f\n', avgPeriod);
else
    fprintf('不足以计算周期，因为局部极大值不足两个。\n');
end

% 可视化
% figure;
% plot(t, x, '-o'); hold on;
% plot(locs, peaks, 'r*', 'MarkerSize', 10); % 标注极大值
% xlabel('时间 (t)');
% ylabel('信号幅值 x(t)');
% title('信号及其局部极大值');
% grid on;

end