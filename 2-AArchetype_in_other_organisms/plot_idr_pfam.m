%%
data = readtable("Organisms_SP_SC_MMP.xlsx");

x = data.idr_ratio_median;
y = data.family;
labels = string(data.org_code);

%%
[r, p] = corr(x, y, 'Type', 'Pearson', 'Rows', 'complete');

%%
figure;

% 横向排列 1 行 3 列
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% 公共参数
bubble_size = 80;
point_color = [0.80, 0.20, 0.20];

pearson_font_size = 18;
axis_label_font_size = 20;
tick_font_size = 16;

% x 轴数据
x = data.idr_ratio_median;

% 三个 y 轴变量
y_vars = {'family', 'significant_part', 'log_p'};

% 三张图对应的 y 轴标题
y_labels = {'# protein family',
    'Proportion of significant AA enrichment/depletion',
    'log(Max(min enrichment p−value))'};

for i = 1:3
    
    % 当前 y 轴数据
    y = data.(y_vars{i});
    
    % 去除缺失值
    valid_idx = ~isnan(x) & ~isnan(y);
    x_valid = x(valid_idx);
    y_valid = y(valid_idx);
    
    % 计算 Pearson 相关系数和 p value
    [r, p] = corr(x_valid, y_valid, ...
        'Type', 'Pearson', ...
        'Rows', 'complete');
    
    % 进入第 i 个子图
    nexttile;
    
    % 画散点 / bubble plot
    scatter(x_valid, y_valid, bubble_size, point_color, 'filled');
    hold on;
    
    % 标注 Pearson's r 和 p value
    txt = sprintf("Pearson's r = %.3f\np = %.3g", r, p);
    
    text(0.05, 0.95, txt, ...
        'Units', 'normalized', ...
        'VerticalAlignment', 'top', ...
        'FontSize', pearson_font_size);
    
    % 坐标轴标签
    xlabel('IDR ratio median', 'FontSize', axis_label_font_size);
    ylabel(y_labels{i}, 'FontSize', axis_label_font_size);
    
    % 坐标轴刻度字体大小
    set(gca, 'FontSize', tick_font_size);
    
    % 图形美化
    box on;
    grid off;
    
    % 如果想让每个子图都是正方形，可以取消下一行注释
    % axis square;
    
    hold off;
end





