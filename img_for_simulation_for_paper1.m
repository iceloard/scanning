%% img_for_simulation_for_paper1
% 直接运行。默认只读取 new4 的七法结果，不改写数据或保存图片。
% blind 是独立串行，serial 是使用双星候选的顺序扫描，两者不可替换。
% joint 使用角距与星等差联合加权。batch 是原批量完整观测，使用角距、
% 绝对星等及未检出约束评价候选，再按加权检出概率选场。
noise_mag = 0.5;
field_ms = [10 20 50 100];
show_cases = true;  % 显示按原姿态编号排列的逐组结果
root_dir = fileparts(mfilename('fullpath'));
use_legacy = false; % 仅为回看旧结果设为 true，旧版各方法投影及计时条件不同。
if use_legacy
    warning('回看旧数据：各策略未统一使用快速投影，时间不能用于 new4 公平比较。');
    result_name = sprintf('Simulation_for_all_results_new3_%gmag_fast.mat',noise_mag);
else
    result_name = sprintf('Simulation_for_all_results_new4_%gmag_fast.mat',noise_mag);
end
result_file = locate_result(root_dir,result_name);
assert(~isempty(result_file),'未找到 %s，请检查 noise_mag 或运行 Simulation_for_all_new4。',result_name);
fprintf('读取 %s\n',result_file);
extra_name = sprintf('Simulation_for_all_results_new2_%gmag.mat',noise_mag);
if use_legacy, extra_file = locate_result(root_dir,extra_name); end
keys = {'blind','position','binary','angular','joint','gain','batch'};
nMethods = numel(keys);
methods = {'独立串行','位置增益','二元增益','角距加权','联合加权','多步预测','目前方法'};
names = {'result_05px','result_10px','result_15px'};
sigmas = [0.5 1 1.5];
labels = {'0.5 px','1.0 px','1.5 px'};
colors = [0 .38 .72; .86 .32 .03; .05 .56 .38];
methodColors = [0.30 .33 .37; .50 .24 .68; .72 .50 .02; .86 .38 .02; .00 .42 .72; .78 .15 .35; .00 .55 .36];
styles = {'--','-.',':','--','-.','--','-'};
stats = cell(1,3);
for j = 1:3
    data = load(result_file,names{j});
    assert(isfield(data,names{j}),'缺少 %s。',names{j});
    group = data.(names{j});
    assert(group.noise_mag==noise_mag && group.sigma_px==sigmas(j),'%s 噪声参数不匹配。',names{j});
    if ~use_legacy
        assert(isfield(group,'schema') && strcmp(group.schema,'new4_fast_v1') && ...
            isequal(group.paired.keys,keys),'%s 不是匹配的 new4 七法结果。',names{j});
        rows = group.cases;
    elseif ~all(isfield(group.cases,{'position','binary'}))
        assert(~isempty(extra_file),'缺少位置增益和二元增益，请运行 Simulation_for_all_new2 生成 %s。',extra_name);
        if j==1, fprintf('读取 %s\n',extra_file); end
        extra = load(extra_file,names{j});
        assert(isfield(extra,names{j}),'%s 缺少 %s。',extra_name,names{j});
        rows = merge_gains(group,extra.(names{j}),names{j});
        clear extra
    else
        rows = group.cases;
    end
    d = paper_stats(rows,keys);
    stats{j} = d;
    fprintf('%s  全部 %d  七法共同正确 %d  初始双星 %d\n', ...
        labels{j},numel(d.index),nnz(d.common),nnz(d.two));
    disp(table(methods',d.success',d.mean_add',d.mean_ms',d.rms',d.n90',d.n95', ...
        'VariableNames',{'Method','Success_pct','Additional','Compute_ms','RMSE_arcsec','N90','N95'}));
end
paper1 = [stats{:}];
counts = arrayfun(@(x) nnz(x.common),paper1);
paired = sprintf('七法共同正确 n = %d / %d / %d',counts);
new_panel('识别与计算性能',2,2);
nexttile
grouped_methods(vertcat(paper1.success),methods,colors,labels,'全部样本唯一正确率','正确率（%）');
xlim([0 100]);
nexttile
grouped_methods(vertcat(paper1.mean_add),methods,colors,labels, ...
    {'平均追加开启数',paired},'视场数（个）');
nexttile
grouped_methods(vertcat(paper1.mean_ms),methods,colors,labels, ...
    '全部样本平均计算时间（含初始化）','时间（ms）');
nexttile
grouped_methods(vertcat(paper1.rms),methods,colors,labels, ...
    {'姿态误差均方根',paired},'姿态误差（角秒）');

if ~use_legacy
    new_panel('快速投影耗时',1,2);
    nexttile
    projections = vertcat(paper1.proj_ms);
    grouped_methods(projections(:,2:end),methods(2:end),colors,labels, ...
        '初始及后续重投影（全部样本）','平均投影时间（ms）');
    nexttile
    afterInit = vertcat(paper1.reproj_ms);
    grouped_methods(afterInit(:,2:end),methods(2:end),colors,labels, ...
        '仅初始选场后的重投影（未发生按零计）','平均追加投影时间（ms）');
end

new_panel('双星就绪后的时间成本',2,2);
for k = 1:numel(field_ms)
    times = vertcat(paper1.paired_ms) + field_ms(k)*vertcat(paper1.mean_add);
    nexttile
    grouped_methods(times,methods,colors,labels, ...
        {sprintf('单视场采集 %g ms',field_ms(k)),paired},'计算与追加采集合计（ms）');
end

% 上排以全部样本为分母，包括初始已成功的样本。下排仅计初始恰有两颗星的样本。
new_panel('开启预算与累计成功率',2,3);
for row = 1:2
    for j = 1:3
        d = paper1(j);
        if row==1
            y = d.recognition;
            heading = '唯一正确识别';
            n = numel(d.index);
        else
            y = d.detection;
            heading = '获得第三颗星';
            n = nnz(d.two);
        end
        nexttile
        hold on
        for m = 1:nMethods
            stairs(0:49,y(:,m),'Color',methodColors(m,:),'LineStyle',styles{m},'LineWidth',1.6);
        end
        xlim([0 49]); ylim([0 100]); grid on
        title(sprintf('%s  %s（n = %d）',labels{j},heading,n));
        xlabel('最多追加开启视场数（个）'); ylabel('累计比例（%）');
        if j==1, legend(methods,'Location','southeast','NumColumns',2,'Box','off'); end
    end
end

new_panel('相对独立串行的追加开启数',3,1);
for j = 1:3
    d = paper1(j);
    nexttile
    b = barh(1:(nMethods-1),d.rates,'stacked','EdgeColor','none');
    palette = [.09 .58 .48; .77 .82 .86; .94 .45 .21];
    for k = 1:3
        b(k).FaceColor = palette(k,:);
        for m = 1:(nMethods-1)
            v = d.rates(m,k);
            if v>=5
                text(sum(d.rates(m,1:k))-v/2,m,sprintf('%.1f%%',v),'HorizontalAlignment','center');
            end
        end
    end
    set(gca,'YDir','reverse','YTick',1:(nMethods-1),'YTickLabel',methods(2:end));
    xlim([0 100]); xlabel('共同正确样本占比（%）');
    title(sprintf('%s  相对独立串行（n = %d）',labels{j},counts(j)));
    if j==1, legend(b,{'少开','持平','多开'},'Orientation','horizontal','Location','northoutside'); end
end

if show_cases
    new_panel('逐组对比',3,2);
    for j = 1:3
        d = paper1(j);
        for k = 1:2
            nexttile
            if k==1
                y = d.additional(:,1)-d.additional(:,2:end);
                y(~d.common,:) = NaN;
                first = 2;
                heading = '相对独立串行少开数（共同正确）';
                unit = '视场数（个）';
            else
                y = d.ms;
                first = 1;
                heading = '计算时间（全部样本）';
                unit = '时间（ms）';
            end
            hold on
            for m = first:nMethods
                plot(d.index,y(:,m-first+1),'Color',methodColors(m,:),'LineStyle',styles{m});
            end
            grid on
            title([labels{j} '  ' heading]); xlabel('姿态编号'); ylabel(unit);
            if j==1, legend(methods(first:end),'NumColumns',4,'Location','northoutside'); end
        end
    end
end

function rows = merge_gains(fast,old,label)
% 按姿态编号匹配，不能假设两份文件中样本的排列顺序一致。
fields = {'sigma_px','noise_mag','seed','mag_seed','stop_count','response', ...
    'pair_tolerance_deg','fit_gate_px','star_data_parameters'};
for k = 1:numel(fields)
    f = fields{k};
    assert(isfield(fast,f) && isfield(old,f) && isequaln(fast.(f),old.(f)), ...
        '%s 的 new2 与 new3 fast 参数 %s 不一致或缺失，请核对仿真设置。',label,f);
end
rows = fast.cases;
other = old.cases;
assert(all(isfield(other,{'position','binary'})),'%s 的 new2 文件缺少位置增益或二元增益。',label);
ids = [rows.index];
oldIds = [other.index];
[found,idx] = ismember(ids,oldIds);
assert(all(found) && numel(unique(ids))==numel(ids) && numel(unique(oldIds))==numel(oldIds), ...
    '%s 的姿态编号重复或 new2 未覆盖所有 new3 fast 样本。',label);
for i = 1:numel(rows)
    a = rows(i);
    b = other(idx(i));
    % new2 没有注入公共星等偏差。沿用 new3 的历史结果复用检查。
    if ~isfield(b.noise,'common_mag'), b.noise.common_mag = 0; end
    if ~isfield(a.noise,'common_mag'), a.noise.common_mag = 0; end
    assert(isequaln(a.true_deg,b.true_deg) && isequaln(a.noise,b.noise) && ...
        isequal(a.initial_fields,b.initial_fields) && isequal(a.initial_stars,b.initial_stars) && ...
        isequal(a.empty_fields,b.empty_fields), ...
        '%s 姿态 %d 的真值、噪声或初始观测不一致，无法配对。',label,ids(i));
    rows(i).position = b.position;
    rows(i).binary = b.binary;
end
end

function d = paper_stats(rows,keys)
% 仅在指定七种方法之间配对，不能直接用原有 paired.common 或 speed.common。
assert(~isempty(rows) && all(isfield(rows,keys)),'缺少七法逐组结果，请检查结果文件版本。');
[d.index,order] = sort([rows.index]);
rows = rows(order);
n = numel(rows);
nMethods = numel(keys);
d.two = reshape([rows.initial_stars],[],1)==2;
d.ok = false(n,nMethods);
d.ms = nan(n,nMethods);
d.additional = nan(n,nMethods);
d.third = nan(n,nMethods);
err = nan(n,nMethods);
d.proj_ms = nan(1,nMethods);
d.reproj_ms = nan(1,nMethods);
for m = 1:nMethods
    a = [rows.(keys{m})];
    if m>1 && isfield(rows,'initial_projection_s')
        d.proj_ms(m) = 1000*mean([a.projection_s]);
        d.reproj_ms(m) = 1000*mean([a.projection_s]-[rows.initial_projection_s]);
    end
    d.ok(:,m) = [a.correct]' & [a.n_candidates]'==1;
    d.ms(:,m) = 1000*[a.compute_s]';
    d.additional(:,m) = [a.additional]';
    err(:,m) = [a.error_arcsec]';
    if strcmp(keys{m},'blind')
        % 独立串行的 field_hits 每行记录 [视场编号,新增星数]，没有 third_step。
        for i = find(d.two)'
            hits = a(i).field_hits;
            if isempty(hits), continue; end
            t = find(hits(:,2)>0,1);
            if ~isempty(t), d.third(i,m) = t; end
        end
    else
        d.third(:,m) = [a.third_step]';
    end
end
d.common = all(d.ok,2);
d.success = 100*mean(d.ok,1);
d.mean_ms = mean(d.ms,1);
d.mean_add = nan(1,nMethods);
d.paired_ms = nan(1,nMethods);
d.rms = nan(1,nMethods);
d.rates = nan(nMethods-1,3);
if any(d.common)
    x = d.additional(d.common,:);
    d.mean_add = mean(x,1);
    d.paired_ms = mean(d.ms(d.common,:),1);
    d.rms = sqrt(mean(err(d.common,:).^2,1));
    delta = x(:,1)-x(:,2:end);
    d.rates = 100*[mean(delta>0,1)' mean(delta==0,1)' mean(delta<0,1)'];
end
% 错误或未唯一识别始终计为失败。第三星未检出的 NaN 也不会计入分子。
d.recognition = nan(50,nMethods);
d.detection = nan(50,nMethods);
for k = 0:49
    d.recognition(k+1,:) = 100*mean(d.ok & (d.additional<=k),1);
    if any(d.two)
        d.detection(k+1,:) = 100*mean(d.third(d.two,:)<=k,1);
    end
end
% 第1行对应0次追加。未达到的目标用 NaN 表示。
d.n90 = first_budget(d.recognition,90);
d.n95 = first_budget(d.recognition,95);
end

function v = first_budget(curve,target)
v = nan(1,size(curve,2));
for m = 1:numel(v)
    i = find(curve(:,m)>=target,1);
    if ~isempty(i), v(m) = i-1; end
end
end

function new_panel(label,r,c)
figure('Name',label,'NumberTitle','off','Color','w','Units','normalized', ...
    'Position',[.06 .10 .88 .78]);
tiledlayout(r,c,'TileSpacing','compact','Padding','compact');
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
