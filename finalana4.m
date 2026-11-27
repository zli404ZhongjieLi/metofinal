clear,clc;
%% finalana4.m — 位温梯度与风切变的关系
% 输入：finalana3.m 输出的逐时刻配对表
% 输出：Figure 6 散点图、Table 3 分日期分层相关系数
% 仅使用 MATLAB 基础函数，无需额外统计工具箱

%% 1. 读取配对数据
projectDir = fileparts(mfilename('fullpath'));
tableDir = fullfile(projectDir, 'results', 'tables');
figureDir = fullfile(projectDir, 'results', 'figures');

inputFile = fullfile(tableDir, 'PairedProfiles_20240702_20240703.csv');
assert(isfile(inputFile), ...
    '找不到配对表。请先运行 finalana3.m：%s', inputFile);

if ~isfolder(figureDir)
    mkdir(figureDir);
end

% 明确按文本读取日期，避免 20240702 被自动转换为数值或日期
opts = detectImportOptions(inputFile);
opts = setvartype(opts, 'DateUTC', 'string');
T = readtable(inputFile, opts);

dayTags   = ["20240702", "20240703"];
dayLabels = ["2 Jul", "3 Jul"];
layerNames = ["40–100 m", "100–160 m"];

% 第 1 列为低层，第 2 列为上层
thetaGrad = [T.ThetaGradLow_Kper100m, T.ThetaGradUpper_Kper100m];
shear = [T.ShearLow_per_s, T.ShearUpper_per_s];

%% 2. 创建双面板散点图
colors = [0.10 0.38 0.65;     % 7 月 2 日：蓝色圆点
          0.85 0.33 0.10];    % 7 月 3 日：橙色方点
markers = {'o', 's'};

fig = figure('Color', 'w', 'Position', [100 100 1100 470]);
layout = tiledlayout(fig, 1, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(2, 1);

% 结果表共四行：两个高度层 × 两个日期
nGroups = numel(layerNames) * numel(dayTags);
resultDay   = strings(nGroups, 1);
resultLayer = strings(nGroups, 1);
nPairs      = zeros(nGroups, 1);
rSigned     = nan(nGroups, 1);
rAbsolute   = nan(nGroups, 1);

row = 0;

for layer = 1:numel(layerNames)
    ax(layer) = nexttile(layout);
    hold(ax(layer), 'on');

    for d = 1:numel(dayTags)
        row = row + 1;

        use = T.DateUTC == dayTags(d) & ...
              isfinite(thetaGrad(:, layer)) & isfinite(shear(:, layer));

        x = thetaGrad(use, layer);
        y = shear(use, layer);

        resultDay(row)   = dayTags(d);
        resultLayer(row) = layerNames(layer);
        nPairs(row)      = numel(x);

        assert(numel(x) >= 2, '日期 %s、高度层 %s 的有效样本不足。', ...
            dayTags(d), layerNames(layer));

        % Pearson r：分别衡量位温梯度与 S、|S| 的线性关系
        rSigned(row)   = pearsonR(x, y);
        rAbsolute(row) = pearsonR(x, abs(y));

        label = sprintf('%s (n = %d, r = %.2f)', ...
            char(dayLabels(d)), numel(x), rSigned(row));

        scatter(ax(layer), x, y, 24, colors(d,:), markers{d}, ...
            'filled', 'MarkerFaceAlpha', 0.50, ...
            'MarkerEdgeColor', 'none', 'DisplayName', label);

        % 各日期单独拟合，线段仅覆盖该组实际观测的横轴范围
        if numel(unique(x)) >= 2
            fitCoeff = polyfit(x, y, 1);
            xFit = [min(x), max(x)];
            plot(ax(layer), xFit, polyval(fitCoeff, xFit), ...
                'Color', colors(d,:), 'LineWidth', 1.8, ...
                'HandleVisibility', 'off');
        end
    end

    yline(ax(layer), 0, 'k:', 'HandleVisibility', 'off');
    xlabel(ax(layer), 'Potential temperature gradient (K per 100 m)');
    ylabel(ax(layer), 'Wind speed shear (s^{-1})');
    title(ax(layer), layerNames(layer));
    legend(ax(layer), 'Location', 'best');
    grid(ax(layer), 'on');
    box(ax(layer), 'on');
end

% 两个面板使用相同坐标范围，便于比较斜率与点云分布
linkaxes(ax, 'xy');
title(layout, 'WFIP3 Barge | Wind Shear and Thermal Stratification, 2–3 July 2024');

%% 3. 输出统计表和图片
correlationTable = table(resultDay, resultLayer, nPairs, rSigned, rAbsolute, ...
    'VariableNames', {'DateUTC', 'Layer', 'ValidPairs', ...
                      'PearsonR_SignedShear', 'PearsonR_AbsShear'});

disp(correlationTable);

outTable = fullfile(tableDir, 'Table03_Shear_ThetaGradient_Correlations.csv');
outFig = fullfile(figureDir, 'Fig06_Shear_vs_ThetaGradient.png');

writetable(correlationTable, outTable);
exportgraphics(fig, outFig, 'Resolution', 300);

fprintf('Figure 6 已保存：%s\n', outFig);
fprintf('Table 3 已保存：%s\n', outTable);

%% 本地函数：计算 Pearson 相关系数
function r = pearsonR(x, y)
    if numel(x) < 2 || all(x == x(1)) || all(y == y(1))
        r = NaN;
        return
    end
    C = corrcoef(x, y);
    r = C(1, 2);
end