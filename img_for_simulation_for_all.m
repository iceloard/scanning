clc;
clear;
close all;

%% img_for_simulation_for_all
% =========================================================================
% 读取三档质心噪声的仿真结果，用三个独立的 Figure 窗口比较视场开启数量和耗时。
%
% 输入与准备
%   先运行 Simulation_for_all.m 生成 Simulation_for_all_results.mat。
%   若使用带时间戳的结果文件，请将 result_name 改为对应文件名。
%
% 处理流程
%   1. 按原始姿态编号排列0.5、1.0、1.5像素三档噪声的数据。
%   2. 图1以同条件顺序扫描次数减去增益选通次数，正值表示少开，负值表示多开。
%   3. 图2显示从双星候选搜索至姿态认定的总计算时间，单位为毫秒。
%   4. 图3按检出新星且继续选场的轮次统计平均耗时，排除终止轮。
%
% 显示设置
%   correct_only 默认为 true。图1要求两种方法均识别正确，图2要求增益法识别正确。
%   不符合条件的样本保留原编号并断开折线。图3统计全部有效选场轮次。
%   只显示图像，不保存图片或改写输入文件。
% =========================================================================

%% 1. 参数设置
result_name = 'Simulation_for_all_results.mat';
correct_only = true;  % false 时也纳入得到唯一姿态但匹配错误的组
root_dir = fileparts(mfilename('fullpath'));
result_file = fullfile(root_dir,result_name);
if ~isfile(result_file)
    result_file = fullfile(pwd,result_name);
end
if ~isfile(result_file)
    result_file = which(result_name);
end
if isempty(result_file) || ~isfile(result_file)
    error('未找到 %s。请检查脚本目录、当前目录或修改 result_name。',result_name);
end
names = {'result_05px','result_10px','result_15px'};
data = load(result_file,names{:});
colors = [0.00 0.38 0.72; 0.86 0.32 0.03; 0.05 0.56 0.38];
labels = cell(1,3);
series = struct([]);
hit_mean_ms = nan(1,3);
hit_count = zeros(1,3);
if correct_only
    scope1 = '两种方法均唯一且匹配正确';
    scope2 = '增益法唯一且匹配正确';
else
    scope1 = '两种方法均得到唯一姿态';
    scope2 = '增益法得到唯一姿态';
end
fprintf('读取 %s\n',result_file);
for j = 1:3
    assert(isfield(data,names{j}),'结果文件缺少结构体 %s。',names{j});
    group = data.(names{j});
    labels{j} = sprintf('%.1f px',group.sigma_px);
    cases = group.cases;
    assert(~isempty(cases),'%s 没有样本。',names{j});
    [idx,order] = sort([cases.index]);
    cases = cases(order);
    gain = [cases.gain];
    serial = [cases.serial];
    usable = [gain.n_candidates]==1;
    baseline = [serial.n_candidates]==1;
    if correct_only
        usable = usable & [gain.correct];
        baseline = baseline & [serial.correct];
    end
    % 同条件顺序扫描从相同的初始双星状态开始，包含前期打开的视场。
    saved = [serial.open_count]-[gain.open_count];
    saved(~(usable & baseline)) = NaN;
    % compute_s 已含双星候选构建、初始空场筛选、连续选场和终止轮。
    elapsed = 1000*[gain.compute_s];
    elapsed(~usable) = NaN;
    series(j).index = idx;
    series(j).saved_fields = saved;
    series(j).elapsed_ms = elapsed;

    % 逐次统计，不对每组均值再取平均。hit_ms 已剔除没有下一场的终止轮。
    hit = group.summary.hit_ms(:);
    hit = hit(isfinite(hit) & hit>=0);
    hit_count(j) = numel(hit);
    if ~isempty(hit)
        hit_mean_ms(j) = mean(hit);
    end
    fprintf('%s | 图1 %d 组 | 图2 %d 组 | 图3 %d 次有效选场\n', ...
        labels{j},nnz(isfinite(saved)),nnz(isfinite(elapsed)),hit_count(j));
end

%% 图1 正值为少开，负值为多开，保留负值
fig_saved = draw_series(series,'saved_fields',colors,labels, ...
    '增益选通相对顺序扫描减少的视场数量', ...
    [scope1 '，正值表示少开，负值表示多开'],'减少开启的视场数量（个）',true);

%% 图2 从初始双星搜索至最终认定的算法时间，不含硬件曝光和切换
fig_time = draw_series(series,'elapsed_ms',colors,labels, ...
    '从双星候选搜索到最终姿态认定的总计算时间', ...
    [scope2 '，含初始空场筛选与终止轮'],'计算时间（ms）',false);

%% 图3 检出新星且继续选场的各轮平均耗时
fig_hit = figure('Name','检出新星后的重投影与选场耗时', ...
    'NumberTitle','off','Color','w','Position',[170 110 800 530]);
ax = axes('Parent',fig_hit);
bars = bar(ax,1:3,hit_mean_ms,0.54,'FaceColor','flat','EdgeColor','none');
bars.CData = colors;
set(ax,'XTick',1:3,'XTickLabel',labels,'FontSize',12,'Box','off', ...
    'YGrid','on','GridAlpha',0.15,'TickDir','out');
xlabel(ax,'质心定位噪声标准差');
ylabel(ax,'平均耗时（ms）');
title(ax,{'检出新星后至确定下一选通视场的平均耗时', ...
    '含匹配、姿态解算、重投影与增益选场，排除终止轮'});
top = max([0 hit_mean_ms(isfinite(hit_mean_ms))]);
if top<=0, top = 1; end
ylim(ax,[0 1.25*top]);
for j = 1:3
    if hit_count(j)>0
        y = hit_mean_ms(j);
        str = sprintf('%.4f ms\n%d 次',y,hit_count(j));
    else
        y = 0;
        str = '无有效选场记录';
    end
    text(ax,j,y+0.025*top,str,'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom','FontSize',11);
end

function fig = draw_series(series,key,colors,labels,heading,detail,unit,zero_line)
fig = figure('Name',heading,'NumberTitle','off','Color','w', ...
    'Position',[70+35*zero_line 120+35*zero_line 1140 550]);
ax = axes('Parent',fig);
hold(ax,'on');
h = gobjects(1,3);
has_data = false;
for k = 1:3
    x = series(k).index;
    y = series(k).(key);
    has_data = has_data || any(isfinite(y));
    h(k) = plot(ax,x,y,'-','Color',colors(k,:),'LineWidth',0.9, ...
        'Marker','.','MarkerSize',5);
end
all_x = [series.index];
xlim(ax,[min(all_x)-0.5 max(all_x)+0.5]);
if zero_line
    plot(ax,xlim(ax),[0 0],'--','Color',[0.24 0.26 0.30], ...
        'LineWidth',1,'HandleVisibility','off');
end
if ~has_data
    text(ax,0.5,0.6,'没有满足条件的样本','Units','normalized', ...
        'HorizontalAlignment','center');
end
set(ax,'FontSize',11,'Box','off','TickDir','out','GridAlpha',0.14);
grid(ax,'on');
xlabel(ax,'随机姿态样本编号');
ylabel(ax,unit);
title(ax,{heading,detail});
legend(ax,h,labels,'Location','southoutside','Orientation','horizontal','Box','off');
hold(ax,'off');
end
