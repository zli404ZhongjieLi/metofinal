%% finalana2.m — WFIP3 风速与位温廓线对比
% 分析时刻：2024-07-02 00:10 UTC
% 左图：WindCube 风速；右图：TROPoe 位温
clc,clear;
%% 1. 查找 7 月 2 日的数据文件
projectDir = fileparts(mfilename('fullpath'));

windName   = 'barg.lidar.z02.a0.20240702.001000.sta.nc';
thermoName = 'barg.assist.tropoe.z01.c0.20240702.000005.nc';

windFile   = fullfile(projectDir, windName);
thermoFile = fullfile(projectDir, thermoName);

if ~isfile(windFile)
    windFile = fullfile(projectDir, 'data', windName);
end
if ~isfile(thermoFile)
    thermoFile = fullfile(projectDir, 'data', thermoName);
end

assert(isfile(windFile), ...
    '在脚本目录及 data 子目录中均未找到 %s', windName);
assert(isfile(thermoFile), ...
    '在脚本目录及 data 子目录中均未找到 %s', thermoName);

%% 2. 匹配风速与热力观测时间
dayStart = datetime(2024, 7, 2, 'TimeZone', 'UTC');
targetTime = dayStart + minutes(10);

% 风速文件的 time 为自 1970-01-01 起经过的秒数
windTime = datetime(double(ncread(windFile, 'time')), ...
    'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');

% 这份热力文件的 time 为自 2024-07-02 00:00 UTC 起经过的秒数
thermoTime = dayStart + seconds(double(ncread(thermoFile, 'time')));

iWind = find(windTime == targetTime, 1);
assert(~isempty(iWind), '风速文件中没有 00:10 UTC 的记录。');

[timeGap, iThermo] = min(abs(thermoTime - windTime(iWind)));
assert(timeGap <= minutes(5), '最近的热力记录与风速记录相差超过 5 分钟。');

%% 3. 读取风速并应用质量标记
zWind = double(ncread(windFile, 'height'));   % m AGL
nWind = numel(zWind);

windSpeed = double(ncread(windFile, 'wind_speed', ...
    [1 iWind], [nWind 1]));
windQC = ncread(windFile, 'qc_wind_speed', ...
    [1 iWind], [nWind 1]);

validWind = isfinite(windSpeed) & (windQC == 0);
assert(any(validWind), '该时刻没有通过质量筛选的风速测点。');
windSpeed(~validWind) = NaN;

%% 4. 读取位温，把热力高度从 km 换算为 m
zThermo = 1000 * double(ncread(thermoFile, 'height'));
theta = double(ncread(thermoFile, 'theta', ...
    [1 iThermo], [numel(zThermo) 1]));        % K

thermoQC = ncread(thermoFile, 'qc_flag', iThermo, 1);
assert(thermoQC == 0, ...
    '该时刻的热力记录未通过质量筛选，qc_flag = %d。', thermoQC);

% 只显示风速观测高度范围内的热力测点
inLayer = zThermo >= min(zWind) & zThermo <= max(zWind);
assert(any(isfinite(theta(inLayer))), '该高度范围内没有有效位温。');

%% 5. 绘制风速与位温对比图
windTime.Format   = 'HH:mm:ss';
thermoTime.Format = 'HH:mm:ss';

fig = figure('Color', 'w', 'Position', [100 100 900 450]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');

ax1 = nexttile(layout);
plot(ax1, windSpeed, zWind, '-o', ...
    'LineWidth', 1.6, 'MarkerSize', 5, 'Color', [0.10 0.38 0.65]);
xlabel(ax1, 'Wind speed (m/s)');
ylabel(ax1, 'Height (m AGL)');
title(ax1, ['WindCube | ' char(windTime(iWind)) ' UTC']);
grid(ax1, 'on');

ax2 = nexttile(layout);
plot(ax2, theta(inLayer), zThermo(inLayer), '-s', ...
    'LineWidth', 1.6, 'MarkerSize', 5, 'Color', [0.80 0.33 0.10]);
xlabel(ax2, 'Potential temperature (K)');
title(ax2, ['TROPoe | ' char(thermoTime(iThermo)) ' UTC']);
grid(ax2, 'on');

linkaxes([ax1 ax2], 'y');
ylim(ax1, [30 310]);
set([ax1 ax2], 'YTick', 40:20:300);
title(layout, 'WFIP3 Barge Wind and Potential Temperature | 2 July 2024');

%% 6. 保存图片并打印核对结果
outDir = fullfile(projectDir, 'results', 'figures');
if ~isfolder(outDir)
    mkdir(outDir);
end

outFile = fullfile(outDir, 'Fig04_Wind_Theta_20240702_0010UTC.png');
exportgraphics(fig, outFile, 'Resolution', 300);

fprintf('风速时间：%s UTC\n', char(windTime(iWind)));
fprintf('热力时间：%s UTC\n', char(thermoTime(iThermo)));
fprintf('两条记录时间差：%.0f 秒\n', seconds(timeGap));
fprintf('有效风速测点：%d / %d\n', nnz(validWind), nWind);
fprintf('热力质量标记 qc_flag：%d\n', thermoQC);
fprintf('图片已保存到：%s\n', outFile);
%% 7. 生成五个配对时刻的风切变与位温梯度表
windTargets = dayStart + minutes((10:10:50)');
zEdges = [40; 100; 160];               % 两层共同的端点，m AGL
layerDepth = diff(zEdges);             % 每层厚度均为 60 m

% 风速直接取实测高度
[hasHeight, iHeight] = ismember(zEdges, zWind);
assert(all(hasHeight), '风速文件缺少所需的 40、100 或 160 m 测点。');

% 一次读取全天数据，再按时刻取列
windAll  = double(ncread(windFile, 'wind_speed'));
windQAll = ncread(windFile, 'qc_wind_speed');
thetaAll = double(ncread(thermoFile, 'theta'));
thermoQCAll = ncread(thermoFile, 'qc_flag');

[hasTime, iWindList] = ismember(windTargets, windTime);
assert(all(hasTime), '风速文件中缺少目标时刻。');

nCases = numel(windTargets);
shear = NaN(nCases, 2);
thetaGrad = NaN(nCases, 2);
timeGapSec = NaN(nCases, 1);

for k = 1:nCases
    iw = iWindList(k);
    [gap, it] = min(abs(thermoTime - windTime(iw)));
    timeGapSec(k) = seconds(gap);

    assert(gap <= minutes(5) && thermoQCAll(it) == 0, ...
        '第 %d 组热力记录未通过时间或质量检查。', k);

    U = windAll(iHeight, iw);
    assert(all(isfinite(U)) && all(windQAll(iHeight, iw) == 0), ...
        '第 %d 组风速端点存在缺测或质量标记。', k);

    % 位温线性插值到与风速相同的三个高度
    thetaEdges = interp1(zThermo, thetaAll(:, it), zEdges, 'linear');
    assert(all(isfinite(thetaEdges)), '第 %d 组位温端点缺测。', k);

    shear(k, :)     = (diff(U) ./ layerDepth).';                % s^-1
    thetaGrad(k, :) = (100 * diff(thetaEdges) ./ layerDepth).'; % K/100 m
end

windTargets.Format = 'yyyy-MM-dd HH:mm:ss';
profileTable = table(windTargets, timeGapSec, ...
    shear(:,1), shear(:,2), thetaGrad(:,1), thetaGrad(:,2), ...
    'VariableNames', {'WindTime_UTC', 'TimeGap_s', ...
    'Shear_40_100_per_s', 'Shear_100_160_per_s', ...
    'ThetaGrad_40_100_Kper100m', 'ThetaGrad_100_160_Kper100m'});

disp(profileTable);

tableDir = fullfile(projectDir, 'results', 'tables');
if ~isfolder(tableDir)
    mkdir(tableDir);
end
tableFile = fullfile(tableDir, 'Table01_WindShear_ThetaGradient_20240702.csv');
writetable(profileTable, tableFile);
fprintf('表格已保存到：%s\n', tableFile);