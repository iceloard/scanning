clc;
clear;
close all;

%% img_for_simulation_for_all
% =========================================================================
% 默认优先显示new3加速结果，兼容原new3和new2。独立串行另行配对，不混入原选场基准。
% 将 noise_mag 设为与仿真相同的星等噪声标准差。图1至图3由main_key指定主方法。
%
% 处理流程
%   1. 按原始姿态编号排列0.5、1.0、1.5像素三档噪声的数据。
%   2. 图1以同条件顺序扫描次数减去增益选通次数，正值表示少开，负值表示多开。
%   3. 图2显示从双星候选搜索至姿态认定的总计算时间，单位为毫秒。
%   4. 图3按检出新星且继续选场的轮次统计平均耗时，排除终止轮。
%
%   5. 图4对比正确率、共同正确样本的追加开启数、第三星获取次数及计算时间。
%   6. 图5显示各选通策略相对顺序扫描少开、持平、多开的比例。图6显示计算耗时分解。
%   7. new3增加重投影节省情况和四种视场采集时间下的串行总耗时估计。
%      图4和图5采用仿真保存的配对统计，不受 correct_only 设置影响。
%
% 显示设置
%   correct_only 默认为 true。图1要求两种方法均识别正确，图2要求增益法识别正确。
%   不符合条件的样本保留原编号并断开折线。图3统计全部有效选场轮次。
%   只显示图像，不保存图片或改写输入文件。
% =========================================================================

%% 1. 参数设置
noise_mag = 0.5; % 单星星等标准差（mag）
correct_only = true;  % false 时也纳入得到唯一姿态但匹配错误的组
root_dir = fileparts(mfilename('fullpath'));
result_version = 'auto'; % 'auto'、'fast'、'new3'或'new2'，每次只读取一个文件
main_key = 'auto'; % 加速版默认bounded，可选 absolute、bias、complete、prescreen、joint 等
fast_name = sprintf('Simulation_for_all_results_new3_%gmag_fast.mat',noise_mag);
if strcmp(result_version,'auto') && ~isempty(locate_result(root_dir,fast_name))
    result_version = 'fast';
end
assert(any(strcmp(result_version,{'auto','fast','new2','new3'})),'请检查result_version。');
if strcmp(result_version,'auto')
    result_version = 'new3';
    if isempty(locate_result(root_dir,sprintf('Simulation_for_all_results_new3_%gmag.mat',noise_mag)))
        result_version = 'new2';
        fprintf('未找到对应的new3文件，尝试显示new2七种策略。\n');
    end
end
accelerated = strcmp(result_version,'fast');
is_new3 = accelerated || strcmp(result_version,'new3');
result_name = sprintf('Simulation_for_all_results_%s_%gmag.mat',result_version,noise_mag);
if accelerated, result_name = fast_name; end
result_file = locate_result(root_dir,result_name);
assert(~isempty(result_file),'未找到 %s，请运行对应版本的仿真。',result_name);
names = {'result_05px','result_10px','result_15px'};
data = load(result_file,names{:});
expected_keys = {'gain','joint','angular','uniform','position','binary','serial'};
revised = is_new3 && isfield(data.result_05px.paired,'cdf');
if revised
    expected_keys = {'gain','joint','angular','uniform','absolute','bias','complete','prescreen','progressive','combined','serial'};
elseif is_new3
    expected_keys = [expected_keys(1:end-1) {'adaptive','coverage','distinct','progressive','magadapt','serial'}];
end
if accelerated
    expected_keys = [expected_keys(1:end-1) {'batch','bounded','serial'}];
    if strcmp(main_key,'auto'), main_key = 'bounded'; end
end
if strcmp(main_key,'auto')
    if revised, main_key = 'combined'; else, main_key = 'gain'; end
end
main_idx = find(strcmp(expected_keys,main_key),1);
assert(~isempty(main_idx),'当前文件不包含所选的main_key。');
sigmas = [.5 1 1.5];
for j = 1:numel(names)
    assert(isfield(data,names{j}),'%s 中缺少 %s。',result_name,names{j});
    group = data.(names{j});
    assert(isfield(group,'noise_mag') && group.noise_mag==noise_mag && ...
        isfield(group,'paired') && isfield(group.paired,'keys') && ...
        group.sigma_px==sigmas(j) && isequal(group.paired.keys,expected_keys), ...
        '%s 中的 %s 与指定噪声或策略不匹配。',result_name,names{j});
end
main_method = data.result_05px.paired.methods{main_idx};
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
    gain = [cases.(main_key)];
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
    hit = vertcat(gain.hit_ms);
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

%% 图4至图6 各策略的配对比较和计时分析
stats = [data.result_05px.paired data.result_10px.paired data.result_15px.paired];
methods = stats(1).methods;
counts = [stats.common_n];
thirds = arrayfun(@(d) nnz(d.third_mask),stats);
fig_compare = figure('Name','选通策略对比','NumberTitle','off', ...
    'Color','w','Position',[50 70 1370 900]);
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
    '策略耗时（渐进法含延后投影）','时间（ms）');

fig_rates = figure('Name','各选通策略相对顺序扫描的开启次数','NumberTitle','off', ...
    'Color','w','Position',[80 85 1250 940]);
plot_rates(stats,methods,labels,false);
fig_cost = figure('Name','计算耗时分解','NumberTitle','off','Color','w','Position',[90 150 1190 490]);
subplot(1,2,1);
grouped_methods(vertcat(stats.mean_compute_ms),methods,colors,labels, ...
    '平均计算时间（含各自初始化）','时间（ms）');
subplot(1,2,2);
grouped_methods(vertcat(stats.mean_init_ms),{'双星查询','TRIAD 定姿','初始重投影','空场判断'}, ...
    colors,labels,'完整投影基准的初始化分项','时间（ms）');

if is_new3
    figure('Name','新方法相对联合加权的追加开启数','NumberTitle','off','Color','w', ...
        'Position',[110 70 1100 800]);
    plot_rates(stats,methods,labels,true);
    figure('Name','星等差渐进重投影与完整联合加权','Color','w','NumberTitle','off', ...
        'Position',[90 130 1150 485]);
    subplot(1,2,1);
    grouped_methods([vertcat(stats.first_saved_pct) vertcat(stats.projection_saved_pct) ...
        vertcat(stats.time_saved_pct)],{'首次选场前少投影','含补投累计少投影','总计算时间降幅'}, ...
        colors,labels,'星等差渐进法相对完整联合加权（负值表示增加）','降幅（%）');
    subplot(1,2,2);
    ids = find(ismember(expected_keys,{'joint','progressive'}));
    times = vertcat(stats.mean_compute_ms);
    grouped_methods(times(:,ids),methods(ids),colors,labels, ...
        sprintf('开启顺序或最终匹配不同的组数（%d / %d / %d）',[stats.mismatch_n]),'平均计算时间（ms）');
    figure('Name','串行采集与计算耗时估计','Color','w','NumberTitle','off', ...
        'Position',[50 60 1370 900]);
    for j = 1:numel(stats(1).field_ms)
        subplot(2,ceil(numel(stats(1).field_ms)/2),j);
        est = [stats(1).total_ms(:,j) stats(2).total_ms(:,j) stats(3).total_ms(:,j)]';
        grouped_methods(est,methods,colors,labels, ...
            sprintf('单视场采集 %g ms，双星就绪后至认定（共同正确）',stats(1).field_ms(j)), ...
            '计算与追加采集合计（ms）');
    end
end

if revised
    figure('Name','初始双星候选与第三星检出','NumberTitle','off','Color','w','Position',[55 60 1330 840]);
    subplot(2,2,1);
    grouped_methods(vertcat(stats.mean_rank),stats(1).rank_names,colors,labels, ...
        '空场筛选后真候选平均排名（仅真候选保留组）','排名（越小越好）');
    subplot(2,2,2);
    grouped_methods(vertcat(stats.top1),stats(1).rank_names,colors,labels, ...
        sprintf('真候选排第一（含并列），真候选缺失 %d / %d / %d 组',[stats.missing_n]),'占保留组比例（%）');
    subplot(2,2,3);
    grouped_methods(vertcat(stats.first_pct),methods,colors,labels, ...
        sprintf('首个追加视场命中第三星（n = %d / %d / %d）',[stats.search_n]),'命中率（%）');
    subplot(2,2,4);
    grouped_methods(vertcat(stats.three_pct),methods,colors,labels, ...
        '前三次追加开启内找到第三星（未找到计失败）','累计检出率（%）');

    figure('Name','第三星累计检出率','NumberTitle','off','Color','w','Position',[65 95 1360 530]);
    % 省略与完整投影预期等价的加速版本，另图报告一致性。
    ids = [numel(methods) 4 3 2 5 6 7];
    for j = 1:3
        subplot(1,3,j);
        stairs(0:49,[zeros(1,numel(ids));stats(j).cdf(:,ids)],'LineWidth',1.4);
        title(sprintf('%s，初始两星并追加扫描 n = %d',labels{j},stats(j).search_n));
        xlim([0 49]); ylim([0 101]); grid on;
        xlabel('追加开启次数'); ylabel('已获得第三星的样本占比（%）');
        legend(methods(ids),'Location','southeast','Box','off');
    end

    figure('Name','配对差与分级验证','NumberTitle','off','Color','w','Position',[70 65 1320 810]);
    for j = 1:3
        subplot(2,2,j);
        ids = [1 5 6 7 8 10];
        errorbar(1:numel(ids),stats(j).delta_mean(ids),stats(j).delta_half(ids), ...
            'o','Color',colors(j,:),'LineWidth',1.4);
        yline(0,'--'); grid on;
        set(gca,'XTick',1:numel(ids),'XTickLabel',methods(ids),'XTickLabelRotation',15);
        xlim([.5 numel(ids)+.5]); ylabel('平均少开数量（个）');
        title([labels{j} ' 相对星等差联合（配对均值及近似95%置信区间）']);
        fprintf('%s | 门内星对 %.2f%%，真星对入门 %.2f%%，两级/渐进与绝对星等不一致 %d / %d 组。\n', ...
            labels{j},stats(j).kept_pct,stats(j).pass_pct,stats(j).abs_diff);
    end
    subplot(2,2,4);
    grouped_methods([vertcat(stats.abs_project_pct) vertcat(stats.abs_time_pct)], ...
        {'两级少投影','渐进少投影','两级时间降幅','渐进时间降幅'},colors,labels, ...
        '相对完整绝对星等（负值表示增加）','降幅（%）');
end

if accelerated
    S = [data.result_05px.speed data.result_10px.speed data.result_15px.speed];
    method_names = S(1).names;
    reused = false;
    for j = 1:3
        g = data.(names{j});
        reused = reused || any(g.reused(:));
        fprintf('%s 复用 %d 项，新增 %d 项，独立串行比较共同正确 %d 组。\n', ...
            labels{j},nnz(g.reused),nnz(~g.reused),nnz(S(j).common));
        for k = 1:2
            bad = find(S(j).order(:,k) | S(j).match(:,k) | S(j).precision(:,k));
            if ~isempty(bad)
                warning('%s %s 有 %d 组差异，首个样本 %d。',labels{j},method_names{k},numel(bad),bad(1));
            end
        end
    end
    suffix = '';
    if reused, suffix = '（含历史计时）'; end
    figure('Name','预测加速与精度回归','Color','w','NumberTitle','off','Position',[45 60 1300 780]);
    subplot(2,2,1);
    grouped_methods(vertcat(S.ms),method_names,colors,labels,['平均计算时间' suffix],'毫秒');
    subplot(2,2,2);
    grouped_methods(vertcat(S.success),method_names,colors,labels,'全部样本唯一正确率','正确率（%）');
    subplot(2,2,3);
    grouped_methods(vertcat(S.rms),method_names,colors,labels,'五法共同正确样本的姿态误差均方根','角秒');
    subplot(2,2,4);
    bad = zeros(3,6);
    for j = 1:3
        bad(j,:) = [sum(S(j).order,1) sum(S(j).match,1) sum(S(j).precision,1)];
    end
    grouped_methods(bad,{'批量顺序','渐进顺序','批量匹配','渐进匹配','批量精度','渐进精度'}, ...
        colors,labels,'相对原完整观测的差异组数（越少越好）','组数');
    if ~any(bad(:)), xlim([0 1]); text(.16,3,'全部样本通过一致性检查'); end
    figure('Name','候选预测成本','Color','w','NumberTitle','off','Position',[90 110 1180 520]);
    subplot(1,2,1);
    grouped_methods([vertcat(S.projection_ms) vertcat(S.first_ms)], ...
        {'批量全程投影','渐进全程投影','批量首次决策','渐进首次决策'},colors,labels, ...
        ['首次决策含初始化，全程投影含补投' suffix],'平均时间（ms）');
    subplot(1,2,2);
    grouped_methods(vertcat(S.saving),method_names(1:2),colors,labels, ...
        ['对照原完整观测，总计算时间降幅' suffix],'降幅（%）');
    figure('Name','独立串行与预测选场','Color','w','NumberTitle','off','Position',[60 50 1300 785]);
    for k = 1:numel(stats(1).field_ms)
        subplot(2,ceil(numel(stats(1).field_ms)/2),k);
        v = [S(1).total(:,k) S(2).total(:,k) S(3).total(:,k)]';
        grouped_methods(v,method_names,colors,labels, ...
            [sprintf('双星就绪后，单视场 %g ms，五法共同正确',stats(1).field_ms(k)) suffix],'计算及追加采集（ms）');
    end
end

function plot_rates(stats,methods,labels,against_joint)
if against_joint
    if isfield(stats(1),'cdf'), ids = 5:numel(methods)-1; else, ids = 7:numel(methods)-1; end
    base = methods{2};
else
    ids = 1:numel(methods)-1;
    base = '顺序扫描';
end
n_alt = numel(ids);
for j = 1:3
    ax = subplot(3,1,j);
    if against_joint
        rates = stats(j).vs_joint_pct(ids,:);
    else
        rates = serial_rates(stats(j));
    end
    bars = barh(ax,1:n_alt,rates,'stacked','EdgeColor','none');
    bars(1).FaceColor = [0.14 0.63 0.51];
    bars(2).FaceColor = [0.79 0.83 0.87];
    bars(3).FaceColor = [0.94 0.47 0.25];
    set(ax,'YTick',1:n_alt,'YTickLabel',methods(ids),'YDir','reverse','XLim',[0 100],'Box','off');
    title(ax,sprintf('%s  相对%s的追加开启数（共同正确 n = %d）',labels{j},base,stats(j).common_n));
    if j==1
        legend(ax,bars,{'少开','持平','多开'},'Location','northoutside','Orientation','horizontal','Box','off');
    end
    if j==3, xlabel(ax,'共同正确样本占比（%）'); end
    if stats(j).common_n==0
        text(ax,50,3,'无共同正确样本','HorizontalAlignment','center');
    else
        for u = 1:n_alt
            for v = 1:3
                if rates(u,v)>=4
                    text(ax,sum(rates(u,1:v))-rates(u,v)/2,u,sprintf('%.1f%%',rates(u,v)), ...
                        'HorizontalAlignment','center','FontSize',9);
                end
            end
        end
    end
end
end

function file = locate_result(root,name)
file = '';
paths = {fullfile(root,name),fullfile(pwd,name),which(name)};
for i = 1:numel(paths)
    if ~isempty(paths{i}) && isfile(paths{i})
        file = paths{i};
        return;
    end
end
end

function rates = serial_rates(D)
% 两版均将顺序扫描放在最后一列。只使用所有方法共同正确的组。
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
