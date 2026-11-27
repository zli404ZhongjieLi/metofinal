clc,clear;
%% finalana3.m — WFIP3 两天的风切变与位温梯度比较
% 数据：2024-07-02 和 2024-07-03，WFIP3 BARG
% 高度区间：40–100 m、100–160 m，使用文件标注的 AGL 高度
% 输出：逐时刻配对表、跨日汇总表、Figure 5 箱线图

%% 1. 设置文件位置和分析参数
projectDir = fileparts(mfilename('fullpath'));
tableDir = fullfile(projectDir, 'results', 'tables');
figureDir = fullfile(projectDir, 'results', 'figures');

if ~isfolder(tableDir), mkdir(tableDir); end
if ~isfolder(figureDir), mkdir(figureDir); end

dayStart = datetime(2024, 7, [2; 3], 'TimeZone', 'UTC');
dayTag = ["20240702"; "20240703"];
zEdges = [40; 100; 160];
dz = diff(zEdges);
maxGap = seconds(300);

dailyPairs = cell(2, 1);
candidateCount = zeros(2, 1);

%% 2. 分别处理两天的观测
for d = 1:numel(dayStart)
    windName = "barg.lidar.z02.a0." + dayTag(d) + ".001000.sta.nc";
    thermoName = "barg.assist.tropoe.z01.c0." + dayTag(d) + ".000005.nc";

    windFile = findDataFile(projectDir, windName);
    thermoFile = findDataFile(projectDir, thermoName);

    % 两个产品各自使用不同的时间基准
    windTime = datetime(double(ncread(windFile, 'time')), ...
        'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
    thermoTime = dayStart(d) + seconds(double(ncread(thermoFile, 'time')));
    windTime = windTime(:);
    thermoTime = thermoTime(:);

    % 风速高度为 m，热力高度为 km；统一换算为 m
    zWind = double(ncread(windFile, 'height'));
    zThermo = 1000 * double(ncread(thermoFile, 'height'));

    [hasHeight, iHeight] = ismember(zEdges, zWind);
    assert(all(hasHeight), '风速文件缺少 40、100 或 160 m 测点：%s', windName);

    % MATLAB 中的矩阵排列为“高度 × 时间”
    windSpeed = double(ncread(windFile, 'wind_speed'));
    windQC = ncread(windFile, 'qc_wind_speed');
    theta = double(ncread(thermoFile, 'theta'));
    thermoQC = ncread(thermoFile, 'qc_flag');

    % 风速直接取三个观测高度；位温线性插值到相同高度
    uEdges = windSpeed(iHeight, :);
    qcEdges = windQC(iHeight, :);
    thetaEdges = interp1(zThermo(:), theta, zEdges, 'linear');

    % 只分析本日文件内、时间戳属于本 UTC 日期的记录。
    % 日文件最后一个风速时间戳为次日 00:00，因此排除。
    inDay = windTime >= dayStart(d) & windTime < dayStart(d) + days(1);
    candidateCount(d) = nnz(inDay);

    nWind = numel(windTime);
    keep = false(nWind, 1);
    matchedIndex = zeros(nWind, 1);
    gapSec = nan(nWind, 1);
    shear = nan(nWind, 2);
    thetaGrad = nan(nWind, 2);

    for iw = find(inDay).'
        % 两层使用同一组有效时刻，保证层间比较一致
        if any(qcEdges(:, iw) ~= 0) || any(~isfinite(uEdges(:, iw)))
            continue
        end

        [gap, it] = min(abs(thermoTime - windTime(iw)));
        if gap > maxGap || thermoQC(it) ~= 0 || any(~isfinite(thetaEdges(:, it)))
            continue
        end

        shear(iw, :) = (diff(uEdges(:, iw)) ./ dz).';           % s^-1
        thetaGrad(iw, :) = (100 * diff(thetaEdges(:, it)) ./ dz).'; % K/100 m
        gapSec(iw) = seconds(gap);
        matchedIndex(iw) = it;
        keep(iw) = true;
    end

    assert(any(keep), '%s 没有通过筛选的风速–热力配对。', dayTag(d));

    dailyPairs{d} = table( ...
        repmat(dayTag(d), nnz(keep), 1), ...
        windTime(keep), thermoTime(matchedIndex(keep)), gapSec(keep), ...
        shear(keep, 1), shear(keep, 2), thetaGrad(keep, 1), thetaGrad(keep, 2), ...
        'VariableNames', {'DateUTC', 'WindTimeUTC', 'ThermoTimeUTC', 'TimeGap_s', ...
        'ShearLow_per_s', 'ShearUpper_per_s', ...
        'ThetaGradLow_Kper100m', 'ThetaGradUpper_Kper100m'});
end

%% 3. 汇总两天结果
pairs = vertcat(dailyPairs{:});
pairs.WindTimeUTC.Format = 'yyyy-MM-dd HH:mm:ss';
pairs.ThermoTimeUTC.Format = 'yyyy-MM-dd HH:mm:ss';

nPairs = zeros(2, 1);
meanShear = zeros(2, 2);
meanThetaGrad = zeros(2, 2);
meanAbsShearLow = zeros(2, 1);
negativeShearLowPct = zeros(2, 1);

for d = 1:numel(dayStart)
    T = dailyPairs{d};

    nPairs(d) = height(T);
    meanShear(d, :) = [mean(T.ShearLow_per_s), mean(T.ShearUpper_per_s)];
    meanThetaGrad(d, :) = [mean(T.ThetaGradLow_Kper100m), ...
                           mean(T.ThetaGradUpper_Kper100m)];
    meanAbsShearLow(d) = mean(abs(T.ShearLow_per_s));
    negativeShearLowPct(d) = 100 * mean(T.ShearLow_per_s < 0);
end

summaryTable = table(dayTag, candidateCount, nPairs, ...
    100 * nPairs ./ candidateCount, meanShear(:,1), meanShear(:,2), ...
    meanThetaGrad(:,1), meanThetaGrad(:,2), meanAbsShearLow, negativeShearLowPct, ...
    'VariableNames', {'DateUTC', 'CandidateWindTimes', 'ValidPairs', ...
    'PairedCoverage_pct', 'MeanShearLow_per_s', 'MeanShearUpper_per_s', ...
    'MeanThetaGradLow_Kper100m', 'MeanThetaGradUpper_Kper100m', ...
    'MeanAbsShearLow_per_s', 'NegativeShearLow_pct'});

disp(summaryTable);
writetable(pairs, fullfile(tableDir, 'PairedProfiles_20240702_20240703.csv'));
writetable(summaryTable, fullfile(tableDir, 'Table02_CrossDaySummary.csv'));

%% 4. Figure 5：比较两天的分布
% 两个面板都按日期分组，颜色表示高度区间
n = height(pairs);
dayLabels = categorical([pairs.DateUTC; pairs.DateUTC], ...
    ["20240702", "20240703"], ["2 Jul", "3 Jul"]);
layerLabels = categorical([ones(n,1); 2*ones(n,1)], ...
    [1 2], {'40–100 m', '100–160 m'});

fig = figure('Color', 'w', 'Position', [100 100 1000 460]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');

ax1 = nexttile(layout);
boxchart(ax1, dayLabels, [pairs.ShearLow_per_s; pairs.ShearUpper_per_s], ...
    'GroupByColor', layerLabels);
yline(ax1, 0, 'k:', 'HandleVisibility', 'off');
ylabel(ax1, 'Wind speed shear (s^{-1})');
title(ax1, 'Vertical wind shear');
legend(ax1, 'Location', 'best');
grid(ax1, 'on');

ax2 = nexttile(layout);
boxchart(ax2, dayLabels, ...
    [pairs.ThetaGradLow_Kper100m; pairs.ThetaGradUpper_Kper100m], ...
    'GroupByColor', layerLabels);
yline(ax2, 0, 'k:', 'HandleVisibility', 'off');
ylabel(ax2, 'Potential temperature gradient (K per 100 m)');
title(ax2, 'Thermal stratification');
grid(ax2, 'on');

title(layout, sprintf('WFIP3 Barge | 2 July (n = %d) and 3 July (n = %d), 2024', ...
    nPairs(1), nPairs(2)));

figFile = fullfile(figureDir, 'Fig05_CrossDay_Shear_ThetaGradient.png');
exportgraphics(fig, figFile, 'Resolution', 300);
fprintf('Figure 5 已保存到：%s\n', figFile);

%% 本地函数：优先从脚本所在目录读取，也支持 data 子目录
function file = findDataFile(projectDir, name)
    file = fullfile(projectDir, name);
    if ~isfile(file)
        file = fullfile(projectDir, 'data', name);
    end
    assert(isfile(file), '在仓库根目录及 data 子目录中均未找到：%s', name);
end