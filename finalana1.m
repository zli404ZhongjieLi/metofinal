clear,clc;
%% WFIP3 驳船风速廓线：2024-07-15 第一条观测
filename = 'barg.lidar.z02.a0.20240715.001000.sta.nc';
file = fullfile('data', filename);
assert(isfile(file), '找不到数据文件，请将 Current Folder 切换到 metofinal 仓库根目录。');

% 读取测量高度和第一个时间戳
height = double(ncread(file, 'height'));
timeUTC = datetime(double(ncread(file, 'time', 1, 1)), ...
    'ConvertFrom', 'posixtime', 'TimeZone', 'UTC', ...
    'Format', 'yyyy-MM-dd HH:mm');

% 读取第一个时刻、全部高度的风速和质量标记
nHeight = numel(height);
windSpeed = double(ncread(file, 'wind_speed', [1 1], [nHeight 1]));
qc = ncread(file, 'qc_wind_speed', [1 1], [nHeight 1]);

% 第一张图仅保留质量标记为 0 的有效测点，缺测处保留断点
valid = isfinite(windSpeed) & qc == 0;
windSpeed(~valid) = NaN;

% 绘制实测风速廓线
figure('Color', 'w');
plot(windSpeed, height, '-o', ...
    'LineWidth', 1.5, 'MarkerSize', 6, ...
    'Color', [0.10 0.38 0.65], 'MarkerFaceColor', [0.10 0.38 0.65]);
grid on;
xlabel('Wind speed (m/s)');
ylabel('Measurement height (m AGL)');
title({'WFIP3 Barge Wind Speed Profile', [char(timeUTC) ' UTC']});
yticks(height);
ylim([min(height)-10, max(height)+10]);

% 同时输出数值，方便核对图上的测点
fprintf('有效测点：%d / %d\n', nnz(valid), nHeight);
disp(table(height, windSpeed, qc, ...
    'VariableNames', {'Height_m_AGL', 'WindSpeed_m_s', 'QC'}));
%% 7 月 15 日全天的风速时间–高度图
timeAll = datetime(double(ncread(file, 'time')), ...
    'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
windAll = double(ncread(file, 'wind_speed'));   % 高度 × 时间
qcAll = ncread(file, 'qc_wind_speed');

validAll = isfinite(windAll) & (qcAll == 0);
windAll(~validAll) = NaN;

% 用距 7 月 15 日 00:00 UTC 的小时数作横轴
% 次日 00:00 对应 24，时间轴保持连续
dayStart = dateshift(timeAll(1), 'start', 'day');
hourUTC = hours(timeAll - dayStart);

figure('Color', 'w');
h = imagesc(hourUTC, height, windAll);
set(h, 'AlphaData', double(validAll));
set(gca, 'YDir', 'normal', 'Color', [0.85 0.85 0.85]);

colormap(parula);
cb = colorbar;
cb.Label.String = 'Wind speed (m/s)';
xlabel('Hour of day (UTC)');
ylabel('Measurement height (m AGL)');
title('WFIP3 Barge Wind Speed | 15 July 2024');
xticks(0:3:24);
yticks(height);
xlim([0 24]);

fprintf('全天通过筛选的风速测点：%d / %d（%.1f%%）\n', ...
    nnz(validAll), numel(validAll), 100 * nnz(validAll) / numel(validAll));
%% 比较两个完整观测时刻的垂直风速廓线
targetTimes = dayStart + hours([14 16]);
[found, idx] = ismember(targetTimes, timeAll);
assert(all(found), '文件中未找到所选时刻，请检查时间轴。');

figure('Color', 'w');
plot(windAll(:, idx(1)), height, '-o', 'LineWidth', 1.6, ...
    'DisplayName', '14:00 UTC');
hold on;
plot(windAll(:, idx(2)), height, '-s', 'LineWidth', 1.6, ...
    'DisplayName', '16:00 UTC');
grid on;
xlabel('Wind speed (m/s)');
ylabel('Measurement height (m AGL)');
title('WFIP3 Barge Wind Profiles | 15 July 2024');
yticks(height);
ylim([min(height)-10, max(height)+10]);
legend('Location', 'best');