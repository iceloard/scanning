clc;
clear;
close all;

%% SIm_for_gain_test_1215
% =========================================================================
% 从指定姿态组的空场筛选结果出发，逐次选择视场，验证最终姿态并统计开启次数。
%
% 输入与准备
%   先运行 Sim_for_one_test_1210.m，默认读取 Sim_for_one_test_1210_result_att1.mat。
%   优先使用同批双星文件中的带噪观测，缺少该文件时使用真实姿态的无噪声投影。
%
% 处理流程
%   1. 从初始两颗观测星出发，重投影各候选姿态并缓存有效星点和检出概率。
%   2. 排除已扫描视场，计算其余视场的互信息，选择增益最大的视场。
%   3. 检出新星时联合已有星点重新定姿并重投影，未检出时复用缓存进行筛选。
%   4. 候选唯一、候选全部排除、累计至少4颗星或无剩余视场时停止。
%   5. 分别统计检出和未检出后的选场耗时，单独报告首次计算和终止轮耗时。
%   6. 对比姿态真值。若候选唯一，核对未开启视场的预测星数和真值星数。
%   7. 比较完整遍历和同条件顺序扫描的开启次数，显示真实姿态的星点分布。
%
% 输出
%   scan_history 记录选通过程，final_attitude_deg 保存唯一解的 RA、Dec、Roll（度）。
%   remaining_attitudes 保存剩余姿态。仅显示图像，不写入结果文件。
% =========================================================================

%% 1. 参数设置
stop_count = 4;
gate_px = 2.5;  % 联合定姿后各星最大方向残差（等效像素），默认按0.5 px噪声留余量。
hard_empty = true; % 与1210一致。存在漏检时可改为false，空场仅更新权重。
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir), root_dir = pwd; end
result_name = 'Sim_for_one_test_1210_result_att1.mat';
catalog_file_name = '2Mass_uniform_H4_IN10_20260706.mat';
% 试验参数，需按实测检出率标定。H4 星表不含逐星实测信噪比。
mag50 = 4.0;         % 中心区域检出率为 50% 时的 H 星等
mag_scale = 0.35;    % 星等响应曲线宽度
edge_start = 0.80;   % 从归一化半径的 80% 开始降低有效检出率
edge_floor = 0.50;   % 边界处相对中心的有效检出率
assert(mag_scale>0 && edge_start>=0 && edge_start<1 && ...
    edge_floor>=0 && edge_floor<=1,'请检查星等和边缘参数。');

data = load(locate_file_one_test_1210(result_name,root_dir), ...
    'filtered_pose_result','first_stage_filter_result','star_data_parameters');
stage = data.first_stage_filter_result;
R_set = double(data.filtered_pose_result.candidate_rotation_matrix);
original_id = double(stage.candidate_survivor_index(:));
N = numel(original_id);
assert(size(R_set,1)==3 && size(R_set,2)==3 && size(R_set,3)==N ...
    && all(isfinite(R_set(:))),'筛选后的旋转矩阵与保留编号不一致。');
star_data_parameters = data.star_data_parameters;
grid_size = double(star_data_parameters.grid_size);
field_fov_deg = double(star_data_parameters.field_fov_deg);
field_pitch_mm = double(star_data_parameters.field_pitch_mm);
front_focal_length_mm = ...
    double(star_data_parameters.front_focal_length_mm);
system_focal_length_mm = ...
    double(star_data_parameters.system_focal_length_mm);
detector_pixel_size_um = ...
    double(star_data_parameters.detector_pixel_size_um);
detector_width_px = double(star_data_parameters.detector_width_px);
detector_height_px = double(star_data_parameters.detector_height_px);
detector_center_px = ...
    double(star_data_parameters.detector_center_px(:)');

if grid_size ~= 7
    error('本程序要求7×7共49个选通视场，当前grid_size=%d。',grid_size);
end
if numel(detector_center_px) ~= 2
    error('detector_center_px应为[x_center,y_center]。');
end

field_count = grid_size^2;
center_index = (grid_size+1)/2;
pixel_size_mm = detector_pixel_size_um*1e-3;
field_radius_mm = front_focal_length_mm*tand(field_fov_deg/2);

field_id_all = (1:field_count)';
field_row = ceil(field_id_all/grid_size);
field_col = mod(field_id_all-1,grid_size)+1;

field_center_x_mm = (field_col-center_index)*field_pitch_mm;
field_center_y_mm = (center_index-field_row)*field_pitch_mm;
remaining = setdiff(field_id_all,double(stage.scanned_field_id(:)));
catalog_file = locate_file_one_test_1210( ...
    catalog_file_name,root_dir);
catalog_data = load(catalog_file,'twoMASS_list');

if ~isfield(catalog_data,'twoMASS_list')
    error('%s中不存在twoMASS_list变量。',catalog_file_name);
end

twoMASS_list_raw = double(catalog_data.twoMASS_list);
if size(twoMASS_list_raw,2) < 4
    error('twoMASS_list至少需要包含[星等,wx,wy,wz]四列。');
end

% 与Get_star_data_in_H4.m和GET_atti_in_2_star.m保持相同的星表行筛选。
valid_catalog_row = all(isfinite(twoMASS_list_raw(:,1:4)),2);
twoMASS_list = twoMASS_list_raw(valid_catalog_row,1:4);

% 星表第一列为星等，必须与筛选后的方向矢量保持相同索引。
catalog_mag = twoMASS_list(:,1);
catalog_vectors = normalize_rows_one_test_1210( ...
    twoMASS_list(:,2:4));


%% 建立星表空间索引，加速每个候选姿态的星点预测
% 49个圆形微视场的最远边缘到阵列中心的距离。
array_outer_radius_mm = ...
    sqrt(max(abs(field_center_x_mm))^2 + ...
         max(abs(field_center_y_mm))^2) + field_radius_mm;

% 与Get_star_data_in_H4.m中的星表检索角半径保持一致。
catalog_search_radius_deg = ...
    atand(array_outer_radius_mm/front_focal_length_mm)+0.05;
catalog_search_radius_chord = ...
    2*sind(catalog_search_radius_deg/2);

catalog_searcher = KDTreeSearcher(catalog_vectors);
projection_args = {catalog_vectors,catalog_mag,catalog_searcher, ...
    catalog_search_radius_chord,field_center_x_mm,field_center_y_mm, ...
    field_radius_mm,field_pitch_mm,center_index,front_focal_length_mm, ...
    system_focal_length_mm,pixel_size_mm,detector_center_px, ...
    detector_width_px,detector_height_px,grid_size};

%% 仿真输入准备（不计时）。真值仅用于绘图和缺少带噪文件时生成观测。
true_attitude_deg = double(stage.true_attitude_deg);
R_true = attitude_to_rotation_h4(deg2rad(true_attitude_deg));
[true_counts,true_stars] = predict_catalog_field_occupancy_1210(R_true,projection_args{:});
obs0 = double(stage.observed_star_table); % [原始星点编号, 视场, x, y]
obs_file = locate_file_one_test_1210('GET_atti_in_2_star_candidates.mat',root_dir,true);
if ~isempty(obs_file)
    src = load(obs_file,'noisy_star_data','attitude_all_deg');
    k = stage.att_num_test;
    sample = src.noisy_star_data{k};
    replay = [double(sample.field_id(:)),double(sample.pixel_x_noisy(:)),double(sample.pixel_y_noisy(:))];
    assert(isequaln(double(src.attitude_all_deg(k,:)),true_attitude_deg(:)') && ...
        isequaln(replay(obs0(:,1),:),obs0(:,2:4)), ...
        '双星文件与1210结果不是同一批观测，请使用同一批数据。');
    replay = replay(logical(sample.pixel_valid_after_noise(:)),:);
    fprintf('后续观测采用双星文件中的带噪星点。\n');
else
    replay = [true_stars.field_id,true_stars.pixel_x,true_stars.pixel_y];
    replay = replay(true_stars.pixel_valid,:);
    fprintf('未找到双星文件，后续采用真实姿态投影的无噪声有效星点。\n');
end
ray_args = {field_center_x_mm,field_center_y_mm,front_focal_length_mm, ...
    system_focal_length_mm,pixel_size_mm,detector_center_px};
response = [mag50,mag_scale,edge_start,edge_floor];
gate_chord = 2*sin(atan(gate_px*pixel_size_mm/system_focal_length_mm)/2);
star_count = size(obs0,1);
if star_count~=2
    error('本测试要求初始观测为2颗星，当前为%d颗。',star_count);
end
rays = pixel_to_camera_vector_h4(obs0(:,3),obs0(:,4),obs0(:,2),true(2,1),ray_args{:});
pairs = double(data.filtered_pose_result.candidate_catalog_pair);
[ok,order] = ismember(double(data.filtered_pose_result.candidate_observed_star_data_index),obs0(:,1));
assert(all(ok(:)) && all(order(:,1)~=order(:,2)),'初始观测星对索引不一致。');
flip_rows = order(:,1)==2;
pairs(flip_rows,:) = pairs(flip_rows,[2 1]);
prior = ones(N,1)/max(1,N);
p_hit = zeros(N,field_count);
cache = cell(N,1);
gain_table = table();
next_field_id = [];
scan_log = zeros(0,8);
initial_ms = 0;
initial_gain_table = table();
if N>1 && ~isempty(remaining)
    t0 = tic;
    [p_hit,cache] = project_set(R_set,projection_args,response);
    gain_table = rank_fields(prior,p_hit,remaining);
    next_field_id = choose_field(gain_table);
    initial_ms = toc(t0)*1000;
    initial_gain_table = gain_table;
    for q = 1:N
        assert(isequal(cache{q}.valid_field_star_count, ...
            double(stage.candidate_predicted_field_star_count(original_id(q),:)')), ...
            '原候选%d的预测星数与1210结果不一致。',original_id(q));
    end
end
% 保存顺序扫描的共同起点。两种策略共享初始预测，后续分别更新。
initial_ids = original_id;
initial_remaining = remaining;
initial_cache = cache;
initial_rays = rays;
initial_pairs = pairs;
fprintf('初始 %d 颗星，%d 个候选。首次投影及选场 %.3f ms。\n',star_count,N,initial_ms);
if ~isempty(next_field_id)
    fprintf('首先开启 %d 号视场。\n',next_field_id);
end

%% 逐场处理。计时从取得本场观测开始，截止到选出下一场或触发停止条件。
while ~isempty(next_field_id)
    id = next_field_id;
    gain = gain_table.Gain_bit(1);
    current = replay(replay(:,1)==id,:); % 仅将本场观测送入算法
    added = size(current,1);
    before = numel(original_id);
    step_timer = tic;
    remaining(remaining==id) = [];
    star_count = star_count+added;
    if added>0
        new_rays = pixel_to_camera_vector_h4(current(:,2),current(:,3), ...
            current(:,1),true(added,1),ray_args{:});
        rays = [rays;new_rays];
        [keep,R_set,pairs] = match_and_fit(rays,pairs,cache,id,catalog_vectors,gate_chord);
        prior = prior(keep).*p_hit(keep,id);
        % 即使本轮终止，也保留最终姿态的重投影结果，耗时单列。
        [p_hit,cache] = project_set(R_set,projection_args,response);
    else
        % 不重新投影。严格模式按1210空场规则筛选，软模式保留漏检可能。
        keep = true(before,1);
        if hard_empty
            keep = cellfun(@(s) s.valid_field_star_count(id)==0,cache);
        end
        prior = prior(keep).*(1-p_hit(keep,id));
        pairs = pairs(keep,:);
        R_set = R_set(:,:,keep);
        cache = cache(keep);
        p_hit = p_hit(keep,:);
    end
    original_id = original_id(keep);
    N = numel(original_id);
    if N>0
        assert(sum(prior)>0,'观测在当前检出模型下概率为零，请检查参数。');
        prior = prior/sum(prior);
    end
    next_field_id = [];
    if N>1 && star_count<stop_count && ~isempty(remaining)
        gain_table = rank_fields(prior,p_hit,remaining);
        next_field_id = choose_field(gain_table);
    end
    elapsed_ms = 1000*toc(step_timer);
    if isempty(next_field_id)
        next = NaN;
        label = '终止';
        gain_table = table();
    else
        next = next_field_id;
        label = sprintf('下一场 %d',next);
    end
    scan_log(end+1,:) = [id gain added star_count before N next elapsed_ms];
    fprintf('视场 %2d | 增益 %.5f bit | 新增 %d 星，累计 %d 星 | 候选 %d -> %d | %s | %.3f ms\n', ...
        id,gain,added,star_count,before,N,label,elapsed_ms);
end

%% 结果与计时汇总。终止轮未选择下一场，单独报告。
scan_history = array2table(scan_log,'VariableNames', ...
    {'FieldID','Gain_bit','NewStars','TotalStars','Before','After','NextID','Time_ms'});
selected = isfinite(scan_log(:,7));
hit_ms = scan_log(selected & scan_log(:,3)>0,8);
empty_ms = scan_log(selected & scan_log(:,3)==0,8);
print_time('检出新星：匹配、解算、重投影及选场',hit_ms);
print_time('未检出：缓存筛选及选场',empty_ms);
if ~isempty(scan_log)
    fprintf('终止轮新增 %d 星，处理 %.3f ms（不计入选场均值）。\n',scan_log(end,3),scan_log(end,8));
end
fprintf('含终止轮的处理总计：检出 %.3f ms，未检出 %.3f ms。\n', ...
    sum(scan_log(scan_log(:,3)>0,8)),sum(scan_log(scan_log(:,3)==0,8)));
fprintf('后续开启 %d 个视场，累计观测 %d 颗星，计算合计 %.3f ms（含首次及终止轮）。\n', ...
    size(scan_log,1),star_count,initial_ms+sum(scan_log(:,8)));
remaining_attitudes = zeros(N,3);
for q = 1:N
    remaining_attitudes(q,:) = rotation_deg(R_set(:,:,q));
end
final_attitude_deg = [];
final_R = [];
if N==0
    fprintf('所有候选均被排除，无法定姿。请复核空场漏检及匹配门限。\n');
elseif N==1
    final_attitude_deg = remaining_attitudes(1,:);
    final_R = R_set(:,:,1);
    fprintf('唯一候选，最终姿态（度）：\n');
elseif star_count>=stop_count
    fprintf('累计已达 %d 星，仍剩 %d 个候选姿态（度）：\n',stop_count,N);
else
    fprintf('未扫描视场已耗尽，仍剩 %d 个候选姿态（度）：\n',N);
end
if N>0
    fprintf('原编号          RA           Dec          Roll\n');
    fprintf('%6d  %12.7f  %12.7f  %12.7f\n',[original_id remaining_attitudes]');
end
%% 事后评估。以下投影、真值核对和顺序扫描均不参与增益选场或计时。
fprintf('\n--- 姿态与真值对比 ---\n');
fprintf('真实姿态（度） RA %.7f，Dec %.7f，Roll %.7f\n',true_attitude_deg);
% 1210 保存的真星对标记按筛选后的候选顺序排列，仅供评估。
true_pair_ids = initial_ids(logical(data.filtered_pose_result.candidate_is_true_catalog_pair(:)));
attitude_error_arcsec = zeros(N,1);
for q = 1:N
    attitude_error_arcsec(q) = rotation_error_arcsec(R_set(:,:,q),R_true);
    fprintf('原候选 %d 相对真值的总旋转误差 %.5f 角秒。\n',original_id(q),attitude_error_arcsec(q));
end
field_comparison = table();
predicted_fields = [];
true_fields = remaining(true_counts(remaining)>0);
if N==1
    delta_deg = final_attitude_deg-true_attitude_deg(:)';
    delta_deg([1 3]) = mod(delta_deg([1 3])+180,360)-180;
    fprintf('估计减真值（角秒） ΔRA %+.5f，ΔDec %+.5f，ΔRoll %+.5f\n',3600*delta_deg);
    if ismember(original_id,true_pair_ids)
        fprintf('最终候选对应的初始双星匹配正确。\n');
    else
        fprintf('警告：最终候选对应的初始双星匹配错误。\n');
    end
    fprintf('\n--- 未开启视场核对（仅模拟重投影，不实际开启）---\n');
    % 重新从最终旋转矩阵投影，兼容初始就只有一个候选的情况。
    predicted_counts = predict_catalog_field_occupancy_1210(final_R,projection_args{:});
    predicted_fields = remaining(predicted_counts(remaining)>0);
    field_comparison = table(remaining(:),predicted_counts(remaining),true_counts(remaining), ...
        'VariableNames',{'FieldID','PredictedStars','TrueStars'});
    if isempty(remaining)
        fprintf('全部视场均已开启，无未开启视场。\n');
    else
        print_ids('最终姿态预测有有效星点的视场',predicted_fields);
        print_ids('真实姿态重投影有有效星点的视场',true_fields);
        check_ids = union(predicted_fields,true_fields);
        if ~isempty(check_ids)
            fprintf('视场编号    预测星数    真实星数\n');
            fprintf('%6d      %6d      %6d\n', ...
                [check_ids(:),predicted_counts(check_ids),true_counts(check_ids)]');
        end
        if isequal(predicted_counts(remaining),true_counts(remaining))
            fprintf('所有未开启视场的有效星点数量与真值一致。\n');
        else
            print_ids('漏预测的有星视场',setdiff(true_fields,predicted_fields));
            print_ids('误预测为有星的视场',setdiff(predicted_fields,true_fields));
            common = intersect(predicted_fields,true_fields);
            print_ids('均有星但星数不同的视场',common(predicted_counts(common)~=true_counts(common)));
        end
    end
else
    fprintf('未得到唯一姿态，跳过最终姿态预测。\n');
    print_ids('未开启视场中真值重投影有有效星点的视场',true_fields);
end

%% 两个基准：完整遍历，以及从同一双星状态按编号依次开启、同条件停止。
initial_open = field_count-numel(initial_remaining);
total_open = initial_open+size(scan_log,1);
saved_full = field_count-total_open;
assert(saved_full==numel(remaining),'视场开启统计不一致。');
fprintf('\n--- 视场开启次数对比 ---\n');
fprintf('增益选通：初始 %d 个 + 后续 %d 个 = 共 %d 个。\n',initial_open,size(scan_log,1),total_open);
fprintf('相对完整串行遍历 %d 个视场，少开 %d 个（%.2f%%）。\n', ...
    field_count,saved_full,100*saved_full/field_count);
[serial_order,serial_ids,serial_stars] = serial_replay(initial_remaining,initial_ids, ...
    initial_pairs,initial_rays,initial_cache,replay,hard_empty,stop_count, ...
    ray_args,catalog_vectors,gate_chord,projection_args,response);
serial_open = initial_open+numel(serial_order);
saved_serial = serial_open-total_open;
fprintf('同条件顺序扫描：共开启 %d 个，累计 %d 颗星，剩余 %d 个候选。\n', ...
    serial_open,serial_stars,numel(serial_ids));
if saved_serial>0
    fprintf('相对同条件顺序扫描，增益选通少开 %d 个（%.2f%%）。\n',saved_serial,100*saved_serial/serial_open);
elseif saved_serial<0
    fprintf('相对同条件顺序扫描，增益选通多开 %d 个（%.2f%%）。\n',-saved_serial,-100*saved_serial/serial_open);
else
    fprintf('两种策略开启次数相同，减少 0 个（0.00%%）。\n');
end
if N~=1 || numel(serial_ids)~=1 || ~ismember(original_id,true_pair_ids) || ~ismember(serial_ids,true_pair_ids)
    fprintf('注意：两种策略未能都唯一保留正确星对，以上仅比较开启次数。\n');
end

show_true_map(true_stars,true_attitude_deg,field_count,field_center_x_mm, ...
    field_center_y_mm,field_radius_mm,front_focal_length_mm*tand(7/2),1024,1.15,true,true);

function err = rotation_error_arcsec(R,R0)
% atan2 形式兼顾很小的相对转角及接近180度的情况。
D = R*R0';
v = [D(3,2)-D(2,3);D(1,3)-D(3,1);D(2,1)-D(1,2)];
err = 3600*atan2d(norm(v),trace(D)-1);
end

function print_ids(label,ids)
fprintf('%s：',label);
if isempty(ids)
    fprintf('无。\n');
else
    fprintf(' %d',ids);
    fprintf('\n');
end
end

function [opened,ids,nstars] = serial_replay(fields,ids,pairs,rays,cache, ...
    replay,hard_empty,stop_count,ray_args,V,gate,projection_args,response)
% 顺序基准只改变选场次序，复用完全相同的观测、匹配门限及停止条件。
% 软空场模式仅更新权重；权重不影响固定顺序或候选数量，故不必计算。
opened = zeros(0,1);
nstars = size(rays,1);
for id = sort(fields(:))'
    if numel(ids)<=1 || nstars>=stop_count
        break;
    end
    opened(end+1,1) = id;
    obs = replay(replay(:,1)==id,:);
    added = size(obs,1);
    if added>0
        rays = [rays;pixel_to_camera_vector_h4(obs(:,2),obs(:,3), ...
            obs(:,1),true(added,1),ray_args{:})];
        nstars = size(rays,1);
        [keep,R,pairs] = match_and_fit(rays,pairs,cache,id,V,gate);
        ids = ids(keep);
        if numel(ids)>1 && nstars<stop_count
            [~,cache] = project_set(R,projection_args,response);
        end
    elseif hard_empty
        keep = cellfun(@(s) s.valid_field_star_count(id)==0,cache);
        pairs = pairs(keep,:);
        cache = cache(keep);
        ids = ids(keep);
    end
end
end

function [keep,Rout,out] = match_and_fit(rays,pairs,cache,id,V,gate)
% 同场多星按一对一匹配逐颗扩展，联合所有观测做等权 Wahba 解算。
% 只使用候选自己预测的星表编号，不读取模拟观测中的真实星表编号。
n = size(pairs,1);
m = size(rays,1);
keep = false(n,1);
Rout = zeros(3,3,n);
out = zeros(n,m);
for q = 1:n
    s = cache{q};
    pool = s.catalog_id(s.pixel_valid & s.field_id==id);
    options = pairs(q,:);
    for k = size(pairs,2)+1:m
        expanded = zeros(0,k);
        for a = 1:size(options,1)
            base = options(a,:);
            candidates = setdiff(pool,base);
            for b = 1:numel(candidates)
                c = candidates(b);
                % 任意两星的弦长差不能超过两个方向残差上界之和。
                d1 = sqrt(sum((V(base,:)-V(c,:)).^2,2));
                d2 = sqrt(sum((rays(1:k-1,:)-rays(k,:)).^2,2));
                if all(abs(d1-d2)<=2*gate)
                    expanded(end+1,:) = [base c];
                end
            end
        end
        options = expanded;
        if isempty(options), break; end
    end
    best = inf;
    for a = 1:size(options,1)
        v = V(options(a,:),:);
        [U,~,W] = svd(rays'*v);
        R = U*diag([1 1 sign(det(U*W'))])*W';
        e2 = sum((rays-v*R').^2,2);
        if max(e2)<=gate^2 && sum(e2)<best
            best = sum(e2);
            Rout(:,:,q) = R;
            out(q,:) = options(a,:);
            keep(q) = true;
        end
    end
end
Rout = Rout(:,:,keep);
out = out(keep,:);
end

function [p_hit,cache] = project_set(R_set,projection_args,response)
N = size(R_set,3);
% projection_args 不含旋转矩阵 R，第5、6项为中心坐标，第7项为圆形视场半径。
field_center_x_mm = projection_args{5};
field_center_y_mm = projection_args{6};
field_radius_mm = projection_args{7};
field_count = numel(field_center_x_mm);
assert(isequal(size(field_center_x_mm),[49 1]) && ...
    isequal(size(field_center_y_mm),[49 1]) && ...
    isscalar(field_radius_mm) && isfinite(field_radius_mm) && field_radius_mm>0, ...
    '投影参数错误：需要49个视场的中心坐标和一个正的视场半径。');
mag50 = response(1);
mag_scale = response(2);
edge_start = response(3);
edge_floor = response(4);
cache = cell(N,1);
% p_hit(q,j) = 1 - prod_i(1-P_qij)，假设各星独立检出，不计假星。
p_hit = zeros(N,field_count);
for q = 1:N
    [~,stars] = predict_catalog_field_occupancy_1210(R_set(:,:,q),projection_args{:});
    cache{q} = stars;
    valid = stars.pixel_valid;
    j = stars.field_id(valid);
    if isempty(j), continue; end
    rho = hypot(stars.x_mm(valid)-field_center_x_mm(j), ...
                stars.y_mm(valid)-field_center_y_mm(j))/field_radius_mm;
    edge = 1-(1-edge_floor)*max(0,(rho-edge_start)/(1-edge_start)).^2;
    p = edge./(1+exp((stars.magnitude(valid)-mag50)/mag_scale));
    p_hit(q,:) = 1-accumarray(j,1-p,[field_count,1],@prod,1)';
end


end

function a = rotation_deg(R)
ra = atan2d(R(3,2),R(3,1));
dec = asind(max(-1,min(1,R(3,3))));
east = [-sind(ra),cosd(ra),0];
north = [-sind(dec)*cosd(ra),-sind(dec)*sind(ra),cosd(dec)];
a = [mod(ra,360),dec,mod(atan2d(R(1,:)*north',R(1,:)*east'),360)];
end

function print_time(name,x)
if isempty(x)
    fprintf('%s：0 次，合计 0 ms，无均值。\n',name);
else
    fprintf('%s：%d 次，合计 %.3f ms，平均 %.3f ms。\n',name,numel(x),sum(x),mean(x));
end
end

function [camera_vectors,x_mm,y_mm] = pixel_to_camera_vector_h4( ...
    pixel_x,pixel_y,star_field_id,valid_mask, ...
    field_center_x_mm,field_center_y_mm, ...
    front_focal_length_mm,system_focal_length_mm, ...
    pixel_size_mm,detector_center_px)
% Get_star_data_in_H4.m中project_stars_to_micro_fov_pixels_h4()的逆变换。
% 每个微视场使用自身局部坐标系；输出方向矢量统一表达在相机坐标系。
star_count = numel(pixel_x);
camera_vectors = nan(star_count,3);
x_mm = nan(star_count,1);
y_mm = nan(star_count,1);

global_x_axis = [1;0;0];
valid_field_ids = unique(star_field_id(valid_mask),'sorted');

for field_id_now = valid_field_ids(:)'

    star_indices = find(valid_mask & star_field_id==field_id_now);
    if isempty(star_indices)
        continue;
    end

    field_axis = [ ...
        -field_center_x_mm(field_id_now)/front_focal_length_mm; ...
         field_center_y_mm(field_id_now)/front_focal_length_mm; ...
         1];
    field_axis = field_axis/norm(field_axis);

    local_x_axis = global_x_axis- ...
        dot(global_x_axis,field_axis)*field_axis;
    local_x_axis = local_x_axis/norm(local_x_axis);

    local_y_axis = cross(field_axis,local_x_axis);
    local_y_axis = local_y_axis/norm(local_y_axis);

    % 由像素偏移反算局部光线方向的横纵斜率。
    local_x_ratio = -(pixel_x(star_indices)-detector_center_px(1))* ...
        pixel_size_mm/system_focal_length_mm;
    local_y_ratio = -(pixel_y(star_indices)-detector_center_px(2))* ...
        pixel_size_mm/system_focal_length_mm;

    ray_vectors = field_axis + ...
        local_x_axis*local_x_ratio' + ...
        local_y_axis*local_y_ratio';

    ray_vectors = ray_vectors./sqrt(sum(ray_vectors.^2,1));

    camera_vectors(star_indices,:) = ray_vectors';

    if any(ray_vectors(3,:)<=eps)
        continue;
    end

    x_mm(star_indices) = -front_focal_length_mm* ...
        ray_vectors(1,:)'./ray_vectors(3,:)';
    y_mm(star_indices) = front_focal_length_mm* ...
        ray_vectors(2,:)'./ray_vectors(3,:)';
end
end


function t = rank_fields(w,P,ids)
% G_j = H_b(sum_q w_q P_qj) - sum_q w_q H_b(P_qj)，单位 bit。
% 平局优先检出概率高者，再按编号升序。零概率项按 0 log 0 = 0 处理。
if isempty(ids)
    t = table();
    return;
end
A = P(:,ids);
p = min(1,max(0,w'*A));
g = binary_entropy(p)-w'*binary_entropy(A);
g(abs(g)<1e-12) = 0;
t = table(ids(:),g(:),p(:),1-p(:), ...
    'VariableNames',{'FieldID','Gain_bit','P_hit','P_empty'});
t = sortrows(t,[-2 -3 1]);
end

function h = binary_entropy(p)
h = -p.*log2(max(realmin,p))-(1-p).*log2(max(realmin,1-p));
end

function id = choose_field(t)
id = [];
if ~isempty(t) % 全零增益时仍扫描，避免提前停止
    id = t.FieldID(1);
end
end


function R = attitude_to_rotation_h4(attitude_rad)
% 与Probability_star_in_FOV.m中的姿态矩阵定义保持一致。
attitude_rad = double(attitude_rad(:)');
if numel(attitude_rad) ~= 3 || any(~isfinite(attitude_rad))
    error('姿态必须为包含RA、Dec、Roll的三个有限弧度值。');
end

ra = attitude_rad(1);
dec = attitude_rad(2);
roll = attitude_rad(3);

boresight = [cos(dec)*cos(ra); ...
             cos(dec)*sin(ra); ...
             sin(dec)];

east = [-sin(ra);cos(ra);0];

north = [-sin(dec)*cos(ra); ...
         -sin(dec)*sin(ra); ...
          cos(dec)];

camera_x = cos(roll)*east+sin(roll)*north;
camera_x = camera_x/norm(camera_x);

camera_z = boresight/norm(boresight);
camera_y = cross(camera_z,camera_x);
camera_y = camera_y/norm(camera_y);

R = [camera_x';camera_y';camera_z'];
end


function file_path = locate_file_one_test_1210(file_name,root_dir,optional)
% 优先在程序目录和当前工作目录查找，随后递归搜索子目录。
search_roots = unique({root_dir,pwd},'stable');

for k = 1:numel(search_roots)
    folder_now = search_roots{k};
    direct_path = fullfile(folder_now,file_name);

    if exist(direct_path,'file') == 2
        file_path = direct_path;
        return;
    end

    recursive_file = dir(fullfile(folder_now,'**',file_name));
    if ~isempty(recursive_file)
        file_path = fullfile(recursive_file(1).folder, ...
            recursive_file(1).name);
        return;
    end
end

path_match = which(file_name);
if ~isempty(path_match)
    file_path = path_match;
    return;
end

if nargin>=3 && optional
    file_path = '';
    return;
end
error('找不到文件%s。请将文件放在scanning目录或当前工作目录下。', ...
    file_name);
end

function X = normalize_rows_one_test_1210(X)
% 将星表方向矢量逐行归一化。
X = double(X);
row_norm = sqrt(sum(X.^2,2));

if any(~isfinite(row_norm)) || any(row_norm<eps)
    error('H4星表方向矢量中存在零向量或非有限值。');
end

X = X./row_norm;
end

function [field_star_count,projected_star_data] = predict_catalog_field_occupancy_1210( ...
    R,catalog_vectors,catalog_mag,catalog_searcher,search_radius_chord, ...
    field_center_x_mm,field_center_y_mm, ...
    field_radius_mm,field_pitch_mm,center_index, ...
    front_focal_length_mm,system_focal_length_mm, ...
    pixel_size_mm,detector_center_px, ...
    detector_width_px,detector_height_px,grid_size)
% 根据候选姿态，将H4星表投影到49个微视场，统计各视场有效星点数。
%
% 完全复用Get_star_data_in_H4.m的几何判断：
%   (1) v_camera=R*w_catalog；
%   (2) 前端像面投影；
%   (3) 分配到最近微视场中心；
%   (4) 圆形微视场边界判断；
%   (5) 通过对应微视场局部坐标系投影到后端像素平面；
%   (6) 仅统计640×512像素范围内的星点。
%
% 使用boresight周围的KD-tree球冠查询，避免每个候选姿态旋转完整星表。
% 查询半径与Get_star_data_in_H4.m中的search_radius_deg保持一致。

field_count = grid_size^2;
field_star_count = zeros(field_count,1);
projected_star_data = struct( ...
    'catalog_id',zeros(0,1), ...
    'x_mm',zeros(0,1), ...
    'y_mm',zeros(0,1), ...
    'magnitude',zeros(0,1), ...
    'field_id',zeros(0,1), ...
    'pixel_x',zeros(0,1), ...
    'pixel_y',zeros(0,1), ...
    'pixel_valid',false(0,1), ...
    'valid_field_star_count',zeros(field_count,1));

% R将星表坐标转换到相机坐标，故相机光轴在星表坐标系中的方向为R'*ez。
boresight_catalog = R'*[0;0;1];
boresight_catalog = boresight_catalog/norm(boresight_catalog);

catalog_candidates_cell = rangesearch( ...
    catalog_searcher,boresight_catalog(:)',search_radius_chord);

catalog_candidate_index = catalog_candidates_cell{1}(:);
if isempty(catalog_candidate_index)
    return;
end

camera_vectors = R*catalog_vectors(catalog_candidate_index,:)';

% 只保留相机前方的星点。
front_mask = camera_vectors(3,:)>0;
if ~any(front_mask)
    return;
end

camera_vectors_front = camera_vectors(:,front_mask);
catalog_index_front = catalog_candidate_index(front_mask);

% 前端望远镜像面投影，与Get_star_data_in_H4.m保持一致。
x_image_mm = -front_focal_length_mm* ...
    camera_vectors_front(1,:)'./camera_vectors_front(3,:)';
y_image_mm = front_focal_length_mm* ...
    camera_vectors_front(2,:)'./camera_vectors_front(3,:)';

% 分配到最近的微视场中心，采用原程序的行优先编号方式。
candidate_col = round(x_image_mm/field_pitch_mm)+center_index;
candidate_row = round(-y_image_mm/field_pitch_mm)+center_index;

valid_candidate = candidate_col>=1 & candidate_col<=grid_size & ...
    candidate_row>=1 & candidate_row<=grid_size;

if ~any(valid_candidate)
    return;
end

candidate_field_id = ...
    (candidate_row(valid_candidate)-1)*grid_size+ ...
    candidate_col(valid_candidate);

x_candidate = x_image_mm(valid_candidate);
y_candidate = y_image_mm(valid_candidate);
catalog_index_candidate = catalog_index_front(valid_candidate);
camera_vector_candidate = camera_vectors_front(:,valid_candidate);

% 圆形微视场判断，与原始星图生成程序完全一致。
dx = x_candidate-field_center_x_mm(candidate_field_id);
dy = y_candidate-field_center_y_mm(candidate_field_id);
inside_circle = dx.^2+dy.^2<=field_radius_mm^2;

if ~any(inside_circle)
    return;
end

star_field_id = candidate_field_id(inside_circle);
camera_vector_star = camera_vector_candidate(:,inside_circle);

% 将圆形视场内的星点投影到各自微视场的后端探测器。
[pixel_x,pixel_y] = project_stars_to_micro_fov_pixels_1210( ...
    camera_vector_star,star_field_id, ...
    field_center_x_mm,field_center_y_mm, ...
    front_focal_length_mm,system_focal_length_mm, ...
    pixel_size_mm,detector_center_px);

pixel_valid = isfinite(pixel_x) & isfinite(pixel_y) & ...
    pixel_x>=1 & pixel_x<=detector_width_px & ...
    pixel_y>=1 & pixel_y<=detector_height_px;

if any(pixel_valid)
    field_star_count = accumarray( ...
        star_field_id(pixel_valid),1,[field_count,1]);
end

% 第二输出用于重投影图像显示，保留圆形微视场内的全部星点；
% pixel_valid仅用于有效星数统计，并用于区分图中的有效/无效星点。
if nargout > 1
    projected_star_data = struct( ...
        'catalog_id',catalog_index_candidate(inside_circle), ...
        'x_mm',x_candidate(inside_circle), ...
        'y_mm',y_candidate(inside_circle), ...
        'magnitude',catalog_mag(catalog_index_candidate(inside_circle)), ...
        'field_id',star_field_id, ...
        'pixel_x',pixel_x, ...
        'pixel_y',pixel_y, ...
        'pixel_valid',pixel_valid, ...
        'valid_field_star_count',field_star_count);
end
end

function [pixel_x,pixel_y] = project_stars_to_micro_fov_pixels_1210( ...
    camera_vectors,star_field_id, ...
    field_center_x_mm,field_center_y_mm, ...
    front_focal_length_mm,system_focal_length_mm, ...
    pixel_size_mm,detector_center_px)
% 与Get_star_data_in_H4.m中的project_stars_to_micro_fov_pixels_h4一致。
star_count = size(camera_vectors,2);
pixel_x = nan(star_count,1);
pixel_y = nan(star_count,1);

if star_count==0
    return;
end

global_x_axis = [1;0;0];
unique_field_id = unique(star_field_id(:))';

for field_id_now = unique_field_id
    star_indices = find(star_field_id==field_id_now);

    field_axis = [ ...
        -field_center_x_mm(field_id_now)/front_focal_length_mm; ...
         field_center_y_mm(field_id_now)/front_focal_length_mm; ...
         1];
    field_axis = field_axis/norm(field_axis);

    local_x_axis = global_x_axis- ...
        dot(global_x_axis,field_axis)*field_axis;
    local_x_axis = local_x_axis/norm(local_x_axis);

    local_y_axis = cross(field_axis,local_x_axis);
    local_y_axis = local_y_axis/norm(local_y_axis);

    star_vectors_now = camera_vectors(:,star_indices);
    local_x = local_x_axis'*star_vectors_now;
    local_y = local_y_axis'*star_vectors_now;
    local_z = field_axis'*star_vectors_now;

    in_front = local_z>eps;
    if any(in_front)
        local_image_x_mm = -system_focal_length_mm* ...
            local_x(in_front)./local_z(in_front);
        local_image_y_mm = system_focal_length_mm* ...
            local_y(in_front)./local_z(in_front);

        pixel_x(star_indices(in_front)) = ...
            detector_center_px(1)+local_image_x_mm/pixel_size_mm;
        pixel_y(star_indices(in_front)) = ...
            detector_center_px(2)-local_image_y_mm/pixel_size_mm;
    end
end
end

function show_true_map( ...
    projected_star_data,true_attitude_deg, ...
    field_count,field_center_x_mm,field_center_y_mm, ...
    field_radius_mm,full_half_width_mm,image_size_px,psf_sigma_px, ...
    show_field_count_labels,show_field_id_labels)
image_now = render_star_map_h4_1210( ...
    projected_star_data.x_mm,projected_star_data.y_mm, ...
    projected_star_data.magnitude,full_half_width_mm, ...
    image_size_px,psf_sigma_px);
image_show = 255-image_now;
figure('Name','真实姿态选通视场星点分布','NumberTitle','off', ...
    'Color','w','Position',[100 80 950 900]);
imagesc(image_show);
axis image;
set(gca,'YDir','reverse', ...
    'XTick',[],'YTick',[], ...
    'Color','w','XColor','k','YColor','k','FontSize',10);
colormap(gca,gray(256));
caxis([0,255]);
hold on;

theta = linspace(0,2*pi,181);

for field_id_now = 1:field_count
    circle_x_mm = field_center_x_mm(field_id_now)+ ...
        field_radius_mm*cos(theta);
    circle_y_mm = field_center_y_mm(field_id_now)+ ...
        field_radius_mm*sin(theta);

    [circle_u,circle_v] = map_mm_to_pixel_one_test_1210( ...
        circle_x_mm,circle_y_mm,full_half_width_mm,image_size_px);

    plot(circle_u,circle_v, ...
        'Color',[0.00,0.60,0.18], ...
        'LineWidth',1.0);

    [center_u,center_v] = map_mm_to_pixel_one_test_1210( ...
        field_center_x_mm(field_id_now), ...
        field_center_y_mm(field_id_now), ...
        full_half_width_mm,image_size_px);

    if show_field_id_labels
        text(center_u,center_v-13,sprintf('%d',field_id_now), ...
            'Color',[0.00,0.25,0.75], ...
            'FontSize',8, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle');
    end

    if show_field_count_labels && ...
            projected_star_data.valid_field_star_count(field_id_now)>0
        text(center_u,center_v+7, ...
            sprintf('%d',projected_star_data.valid_field_star_count(field_id_now)), ...
            'Color',[0.80,0.05,0.05], ...
            'FontSize',8, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle');
    end
end

[star_u,star_v] = map_mm_to_pixel_one_test_1210( ...
    projected_star_data.x_mm,projected_star_data.y_mm, ...
    full_half_width_mm,image_size_px);

valid_star_mask = projected_star_data.pixel_valid;
if any(valid_star_mask)
    scatter(star_u(valid_star_mask),star_v(valid_star_mask),20, ...
        [0.95,0.48,0.02],'filled', ...
        'MarkerEdgeColor',[0.25,0.25,0.25]);
end
if any(~valid_star_mask)
    plot(star_u(~valid_star_mask),star_v(~valid_star_mask), ...
        'x','Color',[0.45,0.45,0.45], ...
        'LineWidth',1.2,'MarkerSize',7);
end

hold off;
xlabel('像面 x / pixel','Color','k');
ylabel('像面 y / pixel','Color','k');

valid_star_count = nnz(valid_star_mask);
raw_star_count = numel(valid_star_mask);
invalid_star_count = raw_star_count-valid_star_count;
title(sprintf(['真实姿态  RA=%.5f°，Dec=%.5f°，Roll=%.5f°  ' ...
    '有效星点=%d，原始星点=%d，无效星点=%d'], ...
    true_attitude_deg(1),true_attitude_deg(2),true_attitude_deg(3), ...
    valid_star_count,raw_star_count,invalid_star_count), ...
    'Color','k','FontSize',11,'Interpreter','none');
end

function image_out = render_star_map_h4_1210( ...
    x_mm,y_mm,magnitude,half_width_mm,image_size_px,psf_sigma_px)
% 与Get_star_data_in_H4.m的render_star_map_h4保持一致。
image_double = zeros(image_size_px,image_size_px);

if isempty(x_mm)
    image_out = uint8(image_double);
    return;
end

[u,v] = map_mm_to_pixel_one_test_1210( ...
    x_mm,y_mm,half_width_mm,image_size_px);

magnitude = double(magnitude(:));
relative_flux = 10.^(-0.4*(magnitude-min(magnitude)));
relative_flux = relative_flux/max(relative_flux);
amplitude = 240*relative_flux;

radius = max(2,ceil(3*psf_sigma_px));

for k = 1:numel(u)
    x0 = round(u(k));
    y0 = round(v(k));

    x1 = max(1,x0-radius);
    x2 = min(image_size_px,x0+radius);
    y1 = max(1,y0-radius);
    y2 = min(image_size_px,y0+radius);

    [dx,dy] = meshgrid( ...
        (x1-x0):(x2-x0), ...
        (y1-y0):(y2-y0));

    psf = amplitude(k)*exp( ...
        -(dx.^2+dy.^2)/(2*psf_sigma_px^2));

    image_double(y1:y2,x1:x2) = min( ...
        255,image_double(y1:y2,x1:x2)+psf);
end

image_out = uint8(round(image_double));
end

function [u,v] = map_mm_to_pixel_one_test_1210( ...
    x_mm,y_mm,half_width_mm,image_size_px)
% 与Get_star_data_in_H4.m的map_mm_to_pixel_h4保持一致。
u = 1+(double(x_mm)+half_width_mm)./ ...
    (2*half_width_mm)*(image_size_px-1);
v = 1+(half_width_mm-double(y_mm))./ ...
    (2*half_width_mm)*(image_size_px-1);
end
