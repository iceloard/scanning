clc;
clear;
close all;

%% img_for_simulation_for_all
% =========================================================================
% 读取三档质心噪声的仿真结果，保留原有三图，新版结果另显示三种策略的对比。
%
% 输入与准备
%   自动按 new2、new1、原版的顺序查找结果。new2 的图1到图3以多步预测为主方法。
%   指定 result_name 可手动选择旧版或带时间戳的结果文件。
%
% 处理流程
%   1. 按原始姿态编号排列0.5、1.0、1.5像素三档噪声的数据。
%   2. 图1以同条件顺序扫描次数减去增益选通次数，正值表示少开，负值表示多开。
%   3. 图2显示从双星候选搜索至姿态认定的总计算时间，单位为毫秒。
%   4. 图3按检出新星且继续选场的轮次统计平均耗时，排除终止轮。
%
%   5. 新版图4对比正确率、共同正确样本的追加开启数、第三星获取次数及计算时间。
%   6. 图5显示各选通策略相对顺序扫描少开、持平、多开的比例。new2 图6显示计算耗时分解。
%      图4和图5采用仿真保存的配对统计，不受 correct_only 设置影响。
%
% 显示设置
%   correct_only 默认为 true。图1要求两种方法均识别正确，图2要求增益法识别正确。
%   不符合条件的样本保留原编号并断开折线。图3统计全部有效选场轮次。
%   只显示图像，不保存图片或改写输入文件。
% =========================================================================

%% 1. 参数设置
result_name = '';  % 空值自动选择
correct_only = true;  % false 时也纳入得到唯一姿态但匹配错误的组
root_dir = fileparts(mfilename('fullpath'));
if isempty(result_name)
    candidates = {'Simulation_for_all_results_new2.mat','Simulation_for_all_results_new1.mat','Simulation_for_all_results.mat'};
else
    candidates = {result_name};
end
result_file = '';
for i = 1:numel(candidates)
    paths = {fullfile(root_dir,candidates{i}),fullfile(pwd,candidates{i}),which(candidates{i})};
    for k = 1:numel(paths)
        if ~isempty(paths{k}) && isfile(paths{k})
            result_file = paths{k};
            break;
        end
    end
    if ~isempty(result_file), break; end
end
assert(~isempty(result_file),'未找到仿真结果，请核对 result_name 和脚本目录。');
names = {'result_05px','result_10px','result_15px'};
data = load(result_file,names{:});
is_new2 = all(cellfun(@(key) isfield(data,key) && isfield(data.(key),'paired') && ...
    isfield(data.(key).paired,'keys'),names));
main_method = '增益选通';
if is_new2, main_method = '多步预测'; end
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
    [main_method '相对顺序扫描减少的视场数量'], ...
    [scope1 '，正值表示少开，负值表示多开'],'减少开启的视场数量（个）',true);

%% 图2 从初始双星搜索至最终认定的算法时间，不含硬件曝光和切换
fig_time = draw_series(series,'elapsed_ms',colors,labels, ...
    [main_method '从双星候选搜索到最终姿态认定的总计算时间'], ...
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
title(ax,{[main_method '检出新星后至确定下一选通视场的平均耗时'], ...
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

%% 图4及图5 新旧增益与同条件顺序扫描的配对比较
if is_new2
    stats = [data.result_05px.paired data.result_10px.paired data.result_15px.paired];
    methods = stats(1).methods;
    counts = [stats.common_n];
    thirds = arrayfun(@(d) nnz(d.third_mask),stats);
    fig_compare = figure('Name','七种选通策略对比','NumberTitle','off', ...
        'Color','w','Position',[50 70 1230 780]);
    subplot(2,2,1);
    grouped_methods(vertcat(stats.success_pct),methods,colors,labels,'全部样本唯一正确识别率','正确率（%）');
    xlim([0 105]);
    subplot(2,2,2);
    grouped_methods(vertcat(stats.mean_additional),methods,colors,labels, ...
        sprintf('共同正确样本的追加开启数（n = %d / %d / %d）',counts),'平均开启数量（个）');
    subplot(2,2,3);
    grouped_methods(vertcat(stats.mean_third),methods,colors,labels, ...
        sprintf('从两星到第三星的追加开启数（n = %d / %d / %d）',thirds),'平均开启数量（个）');
    subplot(2,2,4);
    grouped_methods(vertcat(stats.mean_policy_ms),methods,colors,labels, ...
        '全部样本的平均策略耗时（不含共享初始化）','时间（ms）');

    fig_rates = figure('Name','六种选通策略相对顺序扫描的开启次数','NumberTitle','off', ...
        'Color','w','Position',[80 85 1060 810]);
    for j = 1:3
        ax = subplot(3,1,j);
        rates = serial_rates(stats(j));
        bars = barh(ax,1:6,rates,'stacked','EdgeColor','none');
        bars(1).FaceColor = [0.14 0.63 0.51];
        bars(2).FaceColor = [0.79 0.83 0.87];
        bars(3).FaceColor = [0.94 0.47 0.25];
        set(ax,'YTick',1:6,'YTickLabel',methods(1:end-1),'YDir','reverse','XLim',[0 100],'Box','off');
        title(ax,sprintf('%s  各策略相对顺序扫描的开启次数（七种方法共同正确 n = %d）',labels{j},counts(j)));
        if j==1
            legend(ax,bars,{'少开','持平','多开'},'Location','northoutside','Orientation','horizontal','Box','off');
        end
        if j==3, xlabel(ax,'共同正确样本占比（%）'); end
        if counts(j)==0
            text(ax,50,3,'无共同正确样本','HorizontalAlignment','center');
        else
            for u = 1:6
                for v = 1:3
                    if rates(u,v)>=6
                        text(ax,sum(rates(u,1:v))-rates(u,v)/2,u,sprintf('%.1f%%',rates(u,v)), ...
                            'HorizontalAlignment','center','FontSize',9);
                    end
                end
            end
        end
    end
    fig_cost = figure('Name','计算耗时分解','NumberTitle','off','Color','w','Position',[90 150 1190 490]);
    subplot(1,2,1);
    grouped_methods(vertcat(stats.mean_compute_ms),methods,colors,labels, ...
        '平均计算时间（含共享初始化）','时间（ms）');
    subplot(1,2,2);
    grouped_methods(vertcat(stats.mean_init_ms),{'双星查询','TRIAD 定姿','初始重投影','空场判断'}, ...
        colors,labels,'共享初始化的主要步骤（不含其他开销）','时间（ms）');
elseif all(cellfun(@(key) isfield(data.(key),'paired'),names))
    stats = cell(1,3);
    for j = 1:3
        stats{j} = data.(names{j}).paired;
    end
    stats = [stats{:}];
    values = {vertcat(stats.success_pct),vertcat(stats.mean_additional), ...
        vertcat(stats.mean_third),vertcat(stats.mean_compute_ms)};
    n = [stats.common_n];
    m = arrayfun(@(d) nnz(d.third_mask),stats);
    heads = {'全部样本的唯一正确识别率', ...
        sprintf('共同正确样本的追加开启数（n = %d / %d / %d）',n), ...
        sprintf('从两星到第三星的追加开启数（n = %d / %d / %d）',m), ...
        '全部样本的平均计算时间（含共享初始化）'};
    units = {'正确率（%）','平均开启数量（个）','平均开启数量（个）','时间（ms）'};
    method_colors = [0.09 0.49 0.47;0.49 0.33 0.69;0.46 0.51 0.57];
    fig_compare = figure('Name','三种选通策略对比','NumberTitle','off', ...
        'Color','w','Position',[80 80 1180 720]);
    for k = 1:4
        ax = subplot(2,2,k);
        bars = bar(ax,1:3,values{k},'grouped','EdgeColor','none');
        for u = 1:3
            bars(u).FaceColor = method_colors(u,:);
        end
        set(ax,'XTick',1:3,'XTickLabel',labels,'YGrid','on','Box','off');
        title(ax,heads{k});
        ylabel(ax,units{k});
        if k==1, ylim(ax,[0 105]); end
        if ~any(isfinite(values{k}(:)))
            text(ax,0.5,0.5,'无共同有效样本','Units','normalized','HorizontalAlignment','center');
        end
        legend(ax,bars,stats(1).methods,'Location','southoutside','Orientation','horizontal','Box','off');
    end
    fig_rates = figure('Name','各增益策略相对顺序扫描的开启次数','NumberTitle','off', ...
        'Color','w','Position',[110 150 1100 460]);
    for k = 1:2
        ax = subplot(1,2,k);
        rates = nan(3,3);
        for j = 1:3
            by_method = serial_rates(stats(j));
            rates(j,:) = by_method(k,:);
        end
        bars = bar(ax,1:3,rates,'stacked','EdgeColor','none');
        bars(1).FaceColor = [0.07 0.53 0.44];
        bars(2).FaceColor = [0.77 0.80 0.84];
        bars(3).FaceColor = [0.86 0.36 0.17];
        set(ax,'XTick',1:3,'XTickLabel',labels,'YLim',[0 100],'Box','off');
        ylabel(ax,'共同正确样本占比（%）');
        title(ax,[stats(1).methods{k} '相对顺序扫描']);
        legend(ax,bars,{'少开','持平','多开'},'Location','southoutside','Orientation','horizontal','Box','off');
        for j = 1:3
            if n(j)==0
                text(ax,j,50,'无样本','HorizontalAlignment','center');
            else
                for u = 1:3
                    if rates(j,u)>=7
                        text(ax,j,sum(rates(j,1:u))-rates(j,u)/2,sprintf('%.1f%%',rates(j,u)), ...
                            'HorizontalAlignment','center','Color','k');
                    end
                end
            end
        end
    end
end

function rates = serial_rates(D)
% new1 和 new2 均将顺序扫描放在最后一列。只使用所有方法共同正确的组。
% 旧版 win_tie_loss_pct 以第一列为主体，需从逐组追加开启数重新计算。
assert(strcmp(D.methods{end},'顺序扫描') && size(D.additional,2)==numel(D.methods), ...
    '策略列与顺序扫描基准不一致，请检查结果文件。');
X = D.additional(logical(D.common(:)),:);
rates = nan(numel(D.methods)-1,3);
if isempty(X), return; end
% 同组初始开启数一致，顺序扫描减去各策略的追加开启数即为节省数量。
delta = X(:,end)-X(:,1:end-1);
rates = 100*[mean(delta>0,1)' mean(delta==0,1)' mean(delta<0,1)'];
end

function grouped_methods(values,methods,colors,labels,heading,unit)
ax = gca;
bars = barh(ax,1:numel(methods),values','grouped','EdgeColor','none');
for j = 1:3
    bars(j).FaceColor = colors(j,:);
end
set(ax,'YTick',1:numel(methods),'YTickLabel',methods,'YDir','reverse', ...
    'Box','off','XGrid','on','GridAlpha',0.15,'FontSize',10);
title(ax,heading);
xlabel(ax,unit);
legend(ax,bars,labels,'Location','southoutside','Orientation','horizontal','Box','off');
if ~any(isfinite(values(:)))
    text(ax,0.5,0.5,'无共同有效样本','Units','normalized','HorizontalAlignment','center');
end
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
