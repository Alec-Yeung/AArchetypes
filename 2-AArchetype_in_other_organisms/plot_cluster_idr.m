clear;
clc;
close all;

%% =========================================================
%  1. 输入和输出路径
% ==========================================================

input_dir = "aarchetype_idr";

output_file = fullfile( ...
    input_dir, ...
    "All_species_cluster_IDR_boxplot.pdf" ...
);

files = dir(fullfile(input_dir, "*_gene_cluster.xlsx"));

if isempty(files)
    error("在文件夹 %s 中没有找到 *_gene_cluster.xlsx 文件。", input_dir);
end

%% 按文件名排序
[~, sort_idx] = sort({files.name});
files = files(sort_idx);

nFile = numel(files);

%% =========================================================
%  2. 子图布局
% ==========================================================

% 每行放几个物种
nCol = 5;

% 自动计算行数
nRow = ceil(nFile / nCol);

% 每个 tile 对应的近似像素大小
tile_size = 290;

fig = figure( ...
    'Color', 'white', ...
    'Units', 'pixels', ...
    'Position', [ ...
        50, ...
        50, ...
        tile_size * nCol, ...
        tile_size * nRow ...
    ] ...
);

tl = tiledlayout( ...
    fig, ...
    nRow, ...
    nCol, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact' ...
);

%% =========================================================
%  3. 公共绘图参数
% ==========================================================

scatter_color = [173, 181, 189] / 255;

scatter_size = 7;

% 散点左右抖动范围
jitter_width = 0.22;

% 箱体宽度
box_width = 0.45;

% 显著性标注字体大小
significance_font_size = 10;

%% =========================================================
%  4. 遍历所有物种
% ==========================================================

for k = 1:nFile

    %% -----------------------------------------------------
    %  读取当前物种数据
    % ------------------------------------------------------

    file_path = fullfile(files(k).folder, files(k).name);

    T = readtable(file_path);

    required_variables = {'cluster', 'idr_ratio'};

    if ~all(ismember(required_variables, T.Properties.VariableNames))

        warning( ...
            "跳过文件 %s：缺少 cluster 或 idr_ratio 列。", ...
            files(k).name ...
        );

        continue;
    end

    %% 删除 cluster 或 idr_ratio 缺失的行
    T = rmmissing( ...
        T, ...
        'DataVariables', required_variables ...
    );

    if isempty(T)

        warning( ...
            "跳过文件 %s：删除缺失值后没有有效数据。", ...
            files(k).name ...
        );

        continue;
    end

    %% -----------------------------------------------------
    %  将 cluster 转换成连续的位置编号
    % ------------------------------------------------------

    cluster_raw = T.cluster;

    if isnumeric(cluster_raw)

        cluster_values = sort(unique(cluster_raw));

        cluster_labels = string(cluster_values);

        group_id = zeros(height(T), 1);

        for i = 1:numel(cluster_values)

            group_id(cluster_raw == cluster_values(i)) = i;

        end

    else

        cluster_string = string(cluster_raw);

        cluster_labels = sort(unique(cluster_string));

        group_id = zeros(height(T), 1);

        for i = 1:numel(cluster_labels)

            group_id(cluster_string == cluster_labels(i)) = i;

        end

    end

    nCluster = numel(cluster_labels);

    %% -----------------------------------------------------
    %  创建当前子图
    % ------------------------------------------------------

    ax = nexttile(tl);

    hold(ax, 'on');

    %% -----------------------------------------------------
    %  先绘制抖动散点
    % ------------------------------------------------------

    for i = 1:nCluster

        y_current = T.idr_ratio(group_id == i);

        % 给每个点添加少量水平抖动
        x_current = i + ...
            (rand(size(y_current)) - 0.5) * jitter_width;

        scatter( ...
            ax, ...
            x_current, ...
            y_current, ...
            scatter_size, ...
            scatter_color, ...
            'filled', ...
            'MarkerFaceAlpha', 0.40, ...
            'MarkerEdgeAlpha', 0.40 ...
        );

    end

    %% -----------------------------------------------------
    %  后绘制箱线图
    % ------------------------------------------------------

    boxplot( ...
        ax, ...
        T.idr_ratio, ...
        group_id, ...
        'Labels', cellstr(cluster_labels), ...
        'Symbol', '', ...
        'Widths', box_width, ...
        'Colors', 'k' ...
    );

    %% 将箱体设置为白色填充
    box_objects = findobj(ax, 'Tag', 'Box');

    for j = 1:length(box_objects)

        x_box = get(box_objects(j), 'XData');
        y_box = get(box_objects(j), 'YData');

        patch( ...
            ax, ...
            x_box, ...
            y_box, ...
            'white', ...
            'FaceAlpha', 0.75, ...
            'EdgeColor', 'black', ...
            'LineWidth', 0.8 ...
        );

    end

    %% 把中位数线放到最上层
    median_objects = findobj(ax, 'Tag', 'Median');

    set( ...
        median_objects, ...
        'Color', 'black', ...
        'LineWidth', 1.3 ...
    );

    %% 须线和上下边界线
    whisker_objects = findobj(ax, 'Tag', 'Whisker');

    set( ...
        whisker_objects, ...
        'Color', 'black', ...
        'LineWidth', 0.8 ...
    );

    %% -----------------------------------------------------
    %  两两 Wilcoxon rank-sum 检验
    % ------------------------------------------------------

    data_min = min(T.idr_ratio);
    data_max = max(T.idr_ratio);

    data_range = data_max - data_min;

    if data_range == 0
        data_range = 1;
    end

    if nCluster >= 2

        % 自动生成所有两两组合
        pairs = nchoosek(1:nCluster, 2);

        nPairs = size(pairs, 1);

        % 显著性括号的起始高度
        bracket_base = data_max + 0.07 * data_range;

        % 相邻括号之间的垂直距离
        bracket_step = 0.11 * data_range;

        % 括号两端竖线高度
        bracket_tip = 0.025 * data_range;

        for j = 1:nPairs

            group_1 = pairs(j, 1);
            group_2 = pairs(j, 2);

            data_1 = T.idr_ratio(group_id == group_1);
            data_2 = T.idr_ratio(group_id == group_2);

            %% Wilcoxon rank-sum test
            p_value = ranksum(data_1, data_2);

            %% 转换为显著性符号
            if p_value < 0.0001

                p_label = '****';

            elseif p_value < 0.001

                p_label = '***';

            elseif p_value < 0.01

                p_label = '**';

            elseif p_value < 0.05

                p_label = '*';

            else

                p_label = 'ns';

            end

            %% 当前括号高度
            y_bracket = bracket_base + ...
                (j - 1) * bracket_step;

            %% 绘制显著性括号
            plot( ...
                ax, ...
                [group_1, group_1, group_2, group_2], ...
                [ ...
                    y_bracket, ...
                    y_bracket + bracket_tip, ...
                    y_bracket + bracket_tip, ...
                    y_bracket ...
                ], ...
                'Color', 'black', ...
                'LineWidth', 0.7 ...
            );

            %% 显著性字符
            text( ...
                ax, ...
                mean([group_1, group_2]), ...
                y_bracket + bracket_tip, ...
                p_label, ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom', ...
                'FontSize', significance_font_size, ...
                'FontWeight', 'normal', ...
                'Color', 'black' ...
            );

        end

        %% 为显著性标注留出纵向空间
        upper_limit = bracket_base + ...
            (nPairs - 1) * bracket_step + ...
            0.10 * data_range;

    else

        upper_limit = data_max + 0.15 * data_range;

    end

    %% -----------------------------------------------------
    %  坐标轴范围
    % ------------------------------------------------------

    lower_limit = min(0, data_min);

    if upper_limit <= lower_limit
        upper_limit = lower_limit + 1;
    end

    ylim(ax, [lower_limit, upper_limit]);

    xlim(ax, [0.5, nCluster + 0.5]);

    %% -----------------------------------------------------
    %  当前物种标题
    % ------------------------------------------------------

    org_name = erase( ...
        files(k).name, ...
        "_gene_cluster.xlsx" ...
    );

    title( ...
        ax, ...
        org_name, ...
        'Interpreter', 'none', ...
        'FontSize', 14, ...
        'FontWeight', 'normal' ...
    );

    %% -----------------------------------------------------
    %  坐标轴样式
    % ------------------------------------------------------

    xlabel(ax, '');
    ylabel(ax, '');

    set( ...
        ax, ...
        'FontSize', 10, ...
        'LineWidth', 0.8, ...
        'Box', 'on', ...
        'TickDir', 'out', ...
        'Layer', 'top' ...
    );

    grid(ax, 'off');

    %% 每个子图绘图区长宽比为 1:1
    pbaspect(ax, [1, 1, 1]);

    hold(ax, 'off');

end

%% =========================================================
%  5. 整张图的公共坐标轴标题
% ==========================================================

xlabel( ...
    tl, ...
    'Cluster', ...
    'FontSize', 14 ...
);

ylabel( ...
    tl, ...
    'IDR ratio', ...
    'FontSize', 14 ...
);

%% =========================================================
%  6. 保存为 PDF
% ==========================================================

exportgraphics( ...
    fig, ...
    output_file, ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white' ...
);

fprintf("\n绘图完成。\n");
fprintf("输出路径：%s\n", output_file);
