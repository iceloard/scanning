clc;
clear;
close all;

%% Probability_star_in_FOV
% =========================================================================
% 7×7共49个微视场的恒星出现概率蒙特卡洛统计
%
% 统计内容：
%   1. 每个微视场出现至少1、2、3颗星的概率及星数分布；
%   2. 水平、垂直、对角相邻视场同时出现恒星的联合概率；
%   3. P(B|A)、P(A|B)：已知一个视场出现恒星时，相邻视场出现恒星的概率；
%   4. 按串行扫描顺序，累计发现至少1颗/2颗星后，未扫描区域仍有星的
%      条件概率、平均已扫描视场数及未扫描区域平均剩余星数；
%   5. 随机姿态下的7°×7°全视场星图，叠加49个微视场边界和各视场星数。
%
% 星表：2Mass_uniform_H4_IN10_20260706.mat
%       twoMASS_list(:,1:4)=[星等,wx,wy,wz]
%
% 姿态生成与ID0713/rand_att.m一致：
%   RA~U(0,2pi)，sin(Dec)~U(-1,1)，Roll~U(0,2pi)。
% 姿态矩阵与ID0713/Star_distribution_H4_test.m一致：
%   v_camera=R*w_catalog。
%
% 几何参数：
%   7×7正方形排列，单视场0.4°×0.4°；
%   相邻微视场中心间距4 mm（前端一次像面）；
%   前端望远镜焦距300.83 mm，总视场7°×7°；
%   后端焦距1489 mm，探测器512×512，像元20 um。
%
% 采用前端一次像面投影。第(i,j)个视场中心：
%   x0=(j-4)*4 mm，y0=(4-i)*4 mm；
% 单视场边长：2*f1*tan(0.2°)。
%
% 为避免每个姿态都旋转完整星表，先按赤经/赤纬建立1°网格索引，
% 每次仅提取7°视场角锥附近的候选星，再进行精确投影和视场判断。
%
% 输出：
%   Probability_star_in_FOV_Result.mat
%   Probability_star_in_FOV_FieldProbability.png
%   Probability_star_in_FOV_AdjacentJointProbability.png
%   Probability_star_in_FOV_AdjacentJointSummary.png
%   Probability_star_in_FOV_ConditionalProbability.png
%   Probability_star_in_FOV_SampleMaps.png
% =========================================================================

%% 1. 参数设置
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir)
    root_dir = pwd;
end

catalog_file_name = '2Mass_uniform_H4_IN10_20260706.mat';

grid_size = 7;
field_count = grid_size^2;
field_fov_deg = 0.4;
field_pitch_mm = 4.0;

front_focal_length_mm = 300.83;
full_fov_deg = 7.0;

system_focal_length_mm = 1489.0;
detector_pixel_size_um = 20;
detector_size_px = 512;

monte_carlo_count = 100000;
random_seed = 42006;
show_progress_step = 1000;

% 精确统计0:5颗星；超过5颗的样本单独记入overflow。
max_exact_stars_per_field = 5;

% 默认按行优先，从左上至右下扫描。若硬件编号不同，修改此排列即可。
scan_order = 1:field_count;
target_star_numbers = [1,2];

visualize_sample_count = 3;
image_size_px = 1024;
psf_sigma_px = 1.15;
save_sample_maps = true;

%% 2. 参数检查和几何模型
if grid_size ~= 7
    error('本程序按7×7共49个微视场设计，grid_size必须为7。');
end
if field_fov_deg <= 0 || full_fov_deg <= 0 || ...
        field_fov_deg >= 180 || full_fov_deg >= 180
    error('视场角参数不合法。');
end
if front_focal_length_mm <= 0 || field_pitch_mm <= 0
    error('焦距和微视场中心间距必须为正数。');
end
if field_pitch_mm <= 2*front_focal_length_mm*tand(field_fov_deg/2)
    error('微视场中心间距过小，当前模型下相邻视场发生重叠。');
end
if monte_carlo_count < 1 || fix(monte_carlo_count) ~= monte_carlo_count
    error('monte_carlo_count必须为正整数。');
end
if numel(scan_order) ~= field_count || ...
        ~isequal(sort(scan_order(:))',(1:field_count))
    error('scan_order必须是1:49的一个排列。');
end

field_half_width_mm = front_focal_length_mm*tand(field_fov_deg/2);
full_half_width_mm = front_focal_length_mm*tand(full_fov_deg/2);
center_index = (grid_size+1)/2;

field_id = (1:field_count)';
field_row = ceil(field_id/grid_size);
field_col = mod(field_id-1,grid_size)+1;
field_center_x_mm = (field_col-center_index)*field_pitch_mm;
field_center_y_mm = (center_index-field_row)*field_pitch_mm;

array_half_width_mm = ...
    (grid_size-1)*field_pitch_mm/2+field_half_width_mm;
array_envelope_deg = 2*atand(array_half_width_mm/front_focal_length_mm);

detector_width_mm = detector_size_px*detector_pixel_size_um*1e-3;
detector_fov_deg = 2*atand(detector_width_mm/(2*system_focal_length_mm));

if array_half_width_mm > full_half_width_mm
    error('49个微视场包络宽度超出前端总视场，请检查参数。');
end

fprintf('\n============================================================\n');
fprintf('Probability_star_in_FOV\n');
fprintf('微视场数量             : %d (%d×%d)\n', ...
    field_count,grid_size,grid_size);
fprintf('单个微视场             : %.3f°×%.3f°\n', ...
    field_fov_deg,field_fov_deg);
fprintf('相邻视场中心间距       : %.3f mm\n',field_pitch_mm);
fprintf('中心间距对应角度       : %.4f°\n', ...
    atand(field_pitch_mm/front_focal_length_mm));
fprintf('49视场包络             : %.4f°×%.4f°\n', ...
    array_envelope_deg,array_envelope_deg);
fprintf('前端总视场             : %.3f°×%.3f°\n', ...
    full_fov_deg,full_fov_deg);
fprintf('后端探测器视场估算值   : %.4f°\n',detector_fov_deg);
fprintf('蒙特卡洛姿态数量       : %d\n',monte_carlo_count);
fprintf('============================================================\n');

%% 3. 加载4等星星表
catalog_file = locate_catalog_probability_fov( ...
    catalog_file_name,{root_dir,pwd,fileparts(root_dir)});
catalog_data = load(catalog_file,'twoMASS_list');

if ~isfield(catalog_data,'twoMASS_list')
    error('%s中不存在twoMASS_list变量。',catalog_file);
end

twoMASS_list = double(catalog_data.twoMASS_list);
if size(twoMASS_list,2) < 4
    error('twoMASS_list至少需要包含[星等,wx,wy,wz]四列。');
end

valid_catalog_row = all(isfinite(twoMASS_list(:,1:4)),2);
twoMASS_list = twoMASS_list(valid_catalog_row,1:4);
catalog_mag = twoMASS_list(:,1);
catalog_vector = normalize_rows_probability_fov(twoMASS_list(:,2:4));
catalog_star_count = size(catalog_vector,1);

fprintf('星表文件               : %s\n',catalog_file);
fprintf('有效星表星数           : %d\n',catalog_star_count);

%% 4. 建立赤经/赤纬网格索引
% 方形7°视场角锥半径为其对角线方向的角距离，额外增加0.05°余量。
search_radius_deg = atand(sqrt(2)*tand(full_fov_deg/2))+0.05;
catalog_index = build_catalog_index_probability_fov(catalog_vector,1.0);

%% 5. 建立相邻视场配对关系
[pair_a,pair_b,pair_type,pair_orientation] = ...
    build_adjacent_pairs_probability_fov(grid_size);
pair_count = numel(pair_a);

%% 6. 初始化统计量
field_detection_count = zeros(field_count,1);
field_star_sum = zeros(field_count,1);
field_star_square_sum = zeros(field_count,1);

field_count_histogram = ...
    zeros(field_count,max_exact_stars_per_field+1);
field_overflow_count = zeros(field_count,1);
field_at_least_count = zeros(field_count,3);

adjacent_joint_count = zeros(pair_count,1);

target_count = numel(target_star_numbers);
scan_reached_count = zeros(target_count,1);
scan_remaining_has_star_count = zeros(target_count,1);
scan_remaining_star_sum = zeros(target_count,1);
scan_scanned_field_sum = zeros(target_count,1);
scan_exact_reached_count = zeros(target_count,1);
scan_exact_remaining_has_star_count = zeros(target_count,1);

visualize_sample_count = min(visualize_sample_count,monte_carlo_count);
sample_map_data = cell(visualize_sample_count,1);

%% 7. 蒙特卡洛统计
rng(random_seed,'twister');

% 与原rand_att.m一致，逐个姿态生成[RA,Dec,Roll]。
attitude_all_rad = zeros(monte_carlo_count,3);
for k = 1:monte_carlo_count
    u = rand(3,1);
    attitude_all_rad(k,:) = [ ...
        2*pi*u(1),asin(1-2*u(2)),2*pi*u(3)];
end

fprintf('\n开始蒙特卡洛统计...\n');

for attitude_index = 1:monte_carlo_count
    attitude_rad = attitude_all_rad(attitude_index,:);
    R = attitude_to_rotation_probability_fov(attitude_rad);

    % 只检索当前指向附近的星表候选星。
    candidate_catalog_index = query_catalog_index_probability_fov( ...
        catalog_index,attitude_rad(1),attitude_rad(2),search_radius_deg);

    field_star_count_now = zeros(field_count,1);
    sample_x_mm = zeros(0,1);
    sample_y_mm = zeros(0,1);
    sample_mag = zeros(0,1);
    total_stars_in_full_fov = 0;

    if ~isempty(candidate_catalog_index)
        camera_vector = R*catalog_vector(candidate_catalog_index,:)';
        z_camera = camera_vector(3,:);
        front_mask = z_camera > 0;

        x_image_mm = nan(1,numel(candidate_catalog_index));
        y_image_mm = nan(1,numel(candidate_catalog_index));
        x_image_mm(front_mask) = -front_focal_length_mm* ...
            camera_vector(1,front_mask)./z_camera(front_mask);
        y_image_mm(front_mask) = front_focal_length_mm* ...
            camera_vector(2,front_mask)./z_camera(front_mask);

        % 先判断7°×7°前端总视场。
        full_fov_mask = front_mask & ...
            abs(x_image_mm) <= full_half_width_mm & ...
            abs(y_image_mm) <= full_half_width_mm;

        if any(full_fov_mask)
            total_stars_in_full_fov = nnz(full_fov_mask);
            x_full = x_image_mm(full_fov_mask)';
            y_full = y_image_mm(full_fov_mask)';
            mag_full = catalog_mag(candidate_catalog_index(full_fov_mask));

            % 将星点分配到最近的微视场中心，再按0.4°边界精确判断。
            candidate_col = round(x_full/field_pitch_mm)+center_index;
            candidate_row = round(-y_full/field_pitch_mm)+center_index;

            valid_candidate = candidate_col >= 1 & ...
                candidate_col <= grid_size & ...
                candidate_row >= 1 & candidate_row <= grid_size;

            if any(valid_candidate)
                candidate_field_id = ...
                    (candidate_row(valid_candidate)-1)*grid_size+ ...
                    candidate_col(valid_candidate);
                x_candidate = x_full(valid_candidate);
                y_candidate = y_full(valid_candidate);

                inside_field = ...
                    abs(x_candidate-field_center_x_mm(candidate_field_id)) ...
                        <= field_half_width_mm & ...
                    abs(y_candidate-field_center_y_mm(candidate_field_id)) ...
                        <= field_half_width_mm;

                if any(inside_field)
                    field_star_count_now = accumarray( ...
                        candidate_field_id(inside_field),1,[field_count,1]);
                end
            end

            if attitude_index <= visualize_sample_count
                sample_x_mm = x_full;
                sample_y_mm = y_full;
                sample_mag = mag_full;
            end
        end
    end

    %% 7.1 单视场星点数量统计
    field_presence_now = field_star_count_now > 0;
    field_detection_count = field_detection_count+double(field_presence_now);
    field_star_sum = field_star_sum+field_star_count_now;
    field_star_square_sum = ...
        field_star_square_sum+field_star_count_now.^2;

    for count_value = 0:max_exact_stars_per_field
        field_count_histogram(:,count_value+1) = ...
            field_count_histogram(:,count_value+1)+ ...
            double(field_star_count_now == count_value);
    end
    field_overflow_count = field_overflow_count+ ...
        double(field_star_count_now > max_exact_stars_per_field);

    for threshold_index = 1:3
        field_at_least_count(:,threshold_index) = ...
            field_at_least_count(:,threshold_index)+ ...
            double(field_star_count_now >= threshold_index);
    end

    %% 7.2 相邻视场联合出现概率
    adjacent_joint_count = adjacent_joint_count+ ...
        double(field_presence_now(pair_a) & field_presence_now(pair_b));

    %% 7.3 串行扫描达到1颗/2颗星后的剩余区域统计
    scan_star_count = field_star_count_now(scan_order);
    cumulative_scanned_stars = cumsum(scan_star_count);

    for target_index = 1:target_count
        target_now = target_star_numbers(target_index);
        stop_position = find(cumulative_scanned_stars >= target_now,1,'first');

        if ~isempty(stop_position)
            scan_reached_count(target_index) = ...
                scan_reached_count(target_index)+1;

            remaining_star_count = sum(scan_star_count(stop_position+1:end));
            scan_remaining_star_sum(target_index) = ...
                scan_remaining_star_sum(target_index)+remaining_star_count;
            scan_remaining_has_star_count(target_index) = ...
                scan_remaining_has_star_count(target_index)+ ...
                double(remaining_star_count > 0);
            scan_scanned_field_sum(target_index) = ...
                scan_scanned_field_sum(target_index)+stop_position;

            % 另统计停止时累计星数恰好等于目标值的情况。
            if cumulative_scanned_stars(stop_position) == target_now
                scan_exact_reached_count(target_index) = ...
                    scan_exact_reached_count(target_index)+1;
                scan_exact_remaining_has_star_count(target_index) = ...
                    scan_exact_remaining_has_star_count(target_index)+ ...
                    double(remaining_star_count > 0);
            end
        end
    end

    %% 7.4 保存少量随机姿态星图
    if attitude_index <= visualize_sample_count
        sample_map_data{attitude_index} = struct( ...
            'attitude_rad',attitude_rad, ...
            'x_mm',sample_x_mm,'y_mm',sample_y_mm,'mag',sample_mag, ...
            'field_star_count',field_star_count_now, ...
            'total_stars_in_full_fov',total_stars_in_full_fov);
    end

    if mod(attitude_index,show_progress_step) == 0 || ...
            attitude_index == monte_carlo_count
        fprintf('已完成%6d/%6d，进度=%.2f%%\n', ...
            attitude_index,monte_carlo_count, ...
            100*attitude_index/monte_carlo_count);
    end
end

%% 8. 单视场概率和星数分布
field_detection_probability = field_detection_count/monte_carlo_count;
field_mean_star_count = field_star_sum/monte_carlo_count;

if monte_carlo_count > 1
    field_variance_star_count = ...
        (field_star_square_sum- ...
        monte_carlo_count*field_mean_star_count.^2)/ ...
        (monte_carlo_count-1);
    field_variance_star_count = max(field_variance_star_count,0);
    field_std_star_count = sqrt(field_variance_star_count);
else
    field_std_star_count = zeros(field_count,1);
end

field_count_probability = field_count_histogram/monte_carlo_count;
field_overflow_probability = field_overflow_count/monte_carlo_count;
field_probability_at_least = field_at_least_count/monte_carlo_count;

probability_total = ...
    sum(field_count_probability,2)+field_overflow_probability;
if any(abs(probability_total-1) > 1e-10)
    error('概率完整性检查失败：微视场星点数量概率之和不为1。');
end

%% 9. 相邻视场联合概率和条件概率
adjacent_joint_probability = adjacent_joint_count/monte_carlo_count;
pair_probability_a = field_detection_probability(pair_a);
pair_probability_b = field_detection_probability(pair_b);

conditional_b_given_a = nan(pair_count,1);
conditional_a_given_b = nan(pair_count,1);

valid_a = pair_probability_a > 0;
valid_b = pair_probability_b > 0;
conditional_b_given_a(valid_a) = ...
    adjacent_joint_probability(valid_a)./pair_probability_a(valid_a);
conditional_a_given_b(valid_b) = ...
    adjacent_joint_probability(valid_b)./pair_probability_b(valid_b);

pair_type_names = {'水平相邻','垂直相邻','对角相邻'};
mean_joint_probability_by_type = nan(1,3);
mean_conditional_probability_by_type = nan(1,3);

for type_index = 1:3
    type_mask = pair_type == type_index;
    if any(type_mask)
        mean_joint_probability_by_type(type_index) = ...
            mean(adjacent_joint_probability(type_mask));
        conditional_values = [ ...
            conditional_b_given_a(type_mask); ...
            conditional_a_given_b(type_mask)];
        conditional_values = conditional_values(~isnan(conditional_values));
        if ~isempty(conditional_values)
            mean_conditional_probability_by_type(type_index) = ...
                mean(conditional_values);
        end
    end
end

horizontal_joint = nan(grid_size,grid_size-1);
vertical_joint = nan(grid_size-1,grid_size);
diagonal_down_right_joint = nan(grid_size-1,grid_size-1);
diagonal_down_left_joint = nan(grid_size-1,grid_size-1);

for pair_index = 1:pair_count
    row_a = ceil(pair_a(pair_index)/grid_size);
    col_a = mod(pair_a(pair_index)-1,grid_size)+1;

    switch pair_orientation(pair_index)
        case 1
            horizontal_joint(row_a,col_a) = ...
                adjacent_joint_probability(pair_index);
        case 2
            vertical_joint(row_a,col_a) = ...
                adjacent_joint_probability(pair_index);
        case 3
            diagonal_down_right_joint(row_a,col_a) = ...
                adjacent_joint_probability(pair_index);
        case 4
            diagonal_down_left_joint(row_a,col_a-1) = ...
                adjacent_joint_probability(pair_index);
    end
end

%% 10. 串行扫描条件概率
scan_result_template = struct( ...
    'target_star_count',0, ...
    'reach_probability',0, ...
    'conditional_unscanned_detection_probability',NaN, ...
    'mean_scanned_field_count',NaN, ...
    'mean_unscanned_star_count',NaN, ...
    'exact_target_probability',NaN, ...
    'conditional_unscanned_detection_probability_exact',NaN, ...
    'reached_sample_count',0, ...
    'exact_reached_sample_count',0);
scan_result = repmat(scan_result_template,target_count,1);

for target_index = 1:target_count
    reached_now = scan_reached_count(target_index);
    exact_reached_now = scan_exact_reached_count(target_index);

    scan_result(target_index).target_star_count = ...
        target_star_numbers(target_index);
    scan_result(target_index).reach_probability = ...
        reached_now/monte_carlo_count;
    scan_result(target_index).reached_sample_count = reached_now;
    scan_result(target_index).exact_reached_sample_count = exact_reached_now;

    if reached_now > 0
        scan_result(target_index).conditional_unscanned_detection_probability = ...
            scan_remaining_has_star_count(target_index)/reached_now;
        scan_result(target_index).mean_scanned_field_count = ...
            scan_scanned_field_sum(target_index)/reached_now;
        scan_result(target_index).mean_unscanned_star_count = ...
            scan_remaining_star_sum(target_index)/reached_now;
    end

    scan_result(target_index).exact_target_probability = ...
        exact_reached_now/monte_carlo_count;
    if exact_reached_now > 0
        scan_result(target_index).conditional_unscanned_detection_probability_exact = ...
            scan_exact_remaining_has_star_count(target_index)/exact_reached_now;
    end
end

%% 11. 汇总结构体
Probability_star_in_FOV_Result = struct();

Probability_star_in_FOV_Result.catalog_file = catalog_file;
Probability_star_in_FOV_Result.catalog_star_count = catalog_star_count;
Probability_star_in_FOV_Result.monte_carlo_count = monte_carlo_count;
Probability_star_in_FOV_Result.random_seed = random_seed;
Probability_star_in_FOV_Result.grid_size = grid_size;
Probability_star_in_FOV_Result.field_count = field_count;
Probability_star_in_FOV_Result.field_fov_deg = field_fov_deg;
Probability_star_in_FOV_Result.field_pitch_mm = field_pitch_mm;
Probability_star_in_FOV_Result.front_focal_length_mm = front_focal_length_mm;
Probability_star_in_FOV_Result.full_fov_deg = full_fov_deg;
Probability_star_in_FOV_Result.field_half_width_mm = field_half_width_mm;
Probability_star_in_FOV_Result.array_envelope_deg = array_envelope_deg;
Probability_star_in_FOV_Result.system_focal_length_mm = system_focal_length_mm;
Probability_star_in_FOV_Result.detector_pixel_size_um = detector_pixel_size_um;
Probability_star_in_FOV_Result.detector_size_px = detector_size_px;
Probability_star_in_FOV_Result.detector_fov_estimated_deg = detector_fov_deg;

Probability_star_in_FOV_Result.field_id_grid = reshape(1:field_count, ...
    grid_size,grid_size)';
Probability_star_in_FOV_Result.field_row = field_row;
Probability_star_in_FOV_Result.field_col = field_col;
Probability_star_in_FOV_Result.field_center_x_mm = field_center_x_mm;
Probability_star_in_FOV_Result.field_center_y_mm = field_center_y_mm;

Probability_star_in_FOV_Result.field_detection_probability = ...
    field_detection_probability;
Probability_star_in_FOV_Result.field_mean_star_count = field_mean_star_count;
Probability_star_in_FOV_Result.field_std_star_count = field_std_star_count;
Probability_star_in_FOV_Result.field_count_axis = 0:max_exact_stars_per_field;
Probability_star_in_FOV_Result.field_count_probability = field_count_probability;
Probability_star_in_FOV_Result.field_overflow_probability = field_overflow_probability;
Probability_star_in_FOV_Result.field_probability_at_least_1_2_3 = ...
    field_probability_at_least;

Probability_star_in_FOV_Result.adjacent_pair_a = pair_a;
Probability_star_in_FOV_Result.adjacent_pair_b = pair_b;
Probability_star_in_FOV_Result.adjacent_pair_type = pair_type;
Probability_star_in_FOV_Result.adjacent_pair_orientation = pair_orientation;
Probability_star_in_FOV_Result.adjacent_pair_type_names = pair_type_names;
Probability_star_in_FOV_Result.adjacent_joint_probability = adjacent_joint_probability;
Probability_star_in_FOV_Result.conditional_b_given_a = conditional_b_given_a;
Probability_star_in_FOV_Result.conditional_a_given_b = conditional_a_given_b;
Probability_star_in_FOV_Result.mean_joint_probability_by_type = ...
    mean_joint_probability_by_type;
Probability_star_in_FOV_Result.mean_conditional_probability_by_type = ...
    mean_conditional_probability_by_type;
Probability_star_in_FOV_Result.horizontal_joint_probability = horizontal_joint;
Probability_star_in_FOV_Result.vertical_joint_probability = vertical_joint;
Probability_star_in_FOV_Result.diagonal_down_right_joint_probability = ...
    diagonal_down_right_joint;
Probability_star_in_FOV_Result.diagonal_down_left_joint_probability = ...
    diagonal_down_left_joint;

Probability_star_in_FOV_Result.scan_order = scan_order;
Probability_star_in_FOV_Result.target_star_numbers = target_star_numbers;
Probability_star_in_FOV_Result.scan_result = scan_result;
Probability_star_in_FOV_Result.sample_map_data = sample_map_data;

%% 12. 49个微视场的单星出现概率热力图
field_probability_figure = figure( ...
    'Name','49 FOV star detection probability', ...
    'NumberTitle','off','Color','w','Position',[100,100,760,650]);

field_probability_grid = reshape( ...
    field_detection_probability,grid_size,grid_size)';
imagesc(field_probability_grid);
axis image;
set(gca,'YDir','reverse','XTick',1:grid_size,'YTick',1:grid_size, ...
    'FontSize',11,'LineWidth',1.0);
colormap(gca,parula(256));
colorbar;
caxis([0,1]);
xlabel('微视场列编号');
ylabel('微视场行编号');
title('49个微视场至少出现1颗恒星的概率');

for row_index = 1:grid_size
    for col_index = 1:grid_size
        text(col_index,row_index, ...
            sprintf('%.3f',field_probability_grid(row_index,col_index)), ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'Color','w','FontSize',8,'FontWeight','bold');
    end
end
save_figure_probability_fov(field_probability_figure, ...
    fullfile(root_dir,'Probability_star_in_FOV_FieldProbability.png'));

%% 13. 相邻视场联合探测概率图
adjacent_probability_figure = figure( ...
    'Name','Adjacent FOV joint detection probability', ...
    'NumberTitle','off','Color','w','Position',[80,80,1100,780]);

subplot(2,2,1);
imagesc(horizontal_joint); axis image;
set(gca,'YDir','reverse','FontSize',9); colorbar; caxis([0,1]);
xlabel('左侧视场列编号'); ylabel('视场行编号');
title('水平相邻视场联合概率');

subplot(2,2,2);
imagesc(vertical_joint); axis image;
set(gca,'YDir','reverse','FontSize',9); colorbar; caxis([0,1]);
xlabel('视场列编号'); ylabel('上侧视场行编号');
title('垂直相邻视场联合概率');

subplot(2,2,3);
imagesc(diagonal_down_right_joint); axis image;
set(gca,'YDir','reverse','FontSize',9); colorbar; caxis([0,1]);
xlabel('左上视场列编号'); ylabel('左上视场行编号');
title('右下对角相邻视场联合概率');

subplot(2,2,4);
imagesc(diagonal_down_left_joint); axis image;
set(gca,'YDir','reverse','FontSize',9); colorbar; caxis([0,1]);
xlabel('右上视场列编号'); ylabel('右上视场行编号');
title('左下对角相邻视场联合概率');

save_figure_probability_fov(adjacent_probability_figure, ...
    fullfile(root_dir,'Probability_star_in_FOV_AdjacentJointProbability.png'));

adjacent_summary_figure = figure( ...
    'Name','Mean adjacent FOV joint probability', ...
    'NumberTitle','off','Color','w','Position',[120,120,760,540]);
bar(1:3,mean_joint_probability_by_type,0.58);
set(gca,'XTick',1:3,'XTickLabel',pair_type_names, ...
    'FontSize',11,'LineWidth',1.0);
ylabel('联合探测概率 P(A且B)');
xlabel('相邻微视场类型');
title('不同类型相邻微视场的平均联合探测概率');
grid on; box on; ylim([0,1]);
save_figure_probability_fov(adjacent_summary_figure, ...
    fullfile(root_dir,'Probability_star_in_FOV_AdjacentJointSummary.png'));

%% 14. 串行扫描条件探测概率图
conditional_probability_figure = figure( ...
    'Name','Conditional detection probability in unscanned FOVs', ...
    'NumberTitle','off','Color','w','Position',[140,140,850,560]);

conditional_values = nan(target_count,1);
reach_values = nan(target_count,1);
exact_conditional_values = nan(target_count,1);

for target_index = 1:target_count
    conditional_values(target_index) = ...
        100*scan_result(target_index).conditional_unscanned_detection_probability;
    reach_values(target_index) = ...
        100*scan_result(target_index).reach_probability;
    exact_conditional_values(target_index) = ...
        100*scan_result(target_index).conditional_unscanned_detection_probability_exact;
end

bar([conditional_values,reach_values,exact_conditional_values],'grouped');
set(gca,'XTick',1:target_count, ...
    'XTickLabel',arrayfun(@(x)sprintf('累计发现至少%d颗星',x), ...
    target_star_numbers,'UniformOutput',false), ...
    'FontSize',10,'LineWidth',1.0);
ylabel('概率 (%)');
xlabel('扫描阶段');
title('达到目标星数后，未扫描区域仍存在恒星的条件探测概率');
legend({'达到目标后未扫描区域仍有星的条件概率', ...
    '扫描过程中达到目标星数的概率', ...
    '恰好发现目标颗数时的条件探测概率'},'Location','best');
grid on; box on; ylim([0,100]);
save_figure_probability_fov(conditional_probability_figure, ...
    fullfile(root_dir,'Probability_star_in_FOV_ConditionalProbability.png'));

%% 15. 随机姿态星图及49个微视场边界
if save_sample_maps && ~isempty(sample_map_data)
    sample_map_figure = figure( ...
        'Name','Projected star maps with 49 gated FOVs', ...
        'NumberTitle','off','Color','w','Position',[40,80,1500,540]);

    for sample_index = 1:numel(sample_map_data)
        sample_now = sample_map_data{sample_index};
        image_now = render_star_map_probability_fov( ...
            sample_now.x_mm,sample_now.y_mm,sample_now.mag, ...
            full_half_width_mm,image_size_px,psf_sigma_px);

        subplot(1,numel(sample_map_data),sample_index);
        imagesc(image_now);
        axis image;
        set(gca,'YDir','reverse','XTick',[],'YTick',[]);
        colormap(gca,gray(256));
        hold on;

        for k = 1:field_count
            x_boundary = field_center_x_mm(k)+ ...
                field_half_width_mm*[-1,1,1,-1];
            y_boundary = field_center_y_mm(k)+ ...
                field_half_width_mm*[-1,-1,1,1];

            [u_boundary,v_boundary] = map_mm_to_pixel_probability_fov( ...
                x_boundary,y_boundary,full_half_width_mm,image_size_px);

            count_now = sample_now.field_star_count(k);
            if count_now == 0
                line_color = [0.10,0.85,0.25];
            elseif count_now == 1
                line_color = [1.00,0.78,0.10];
            else
                line_color = [1.00,0.20,0.15];
            end

            plot([u_boundary,u_boundary(1)], ...
                [v_boundary,v_boundary(1)],'-', ...
                'Color',line_color,'LineWidth',0.8);
            text(mean(u_boundary),mean(v_boundary),sprintf('%d',count_now), ...
                'Color','c','FontSize',6,'FontWeight','bold', ...
                'HorizontalAlignment','center','VerticalAlignment','middle');
        end

        hold off;
        title(sprintf('样本%d：7°视场内星数=%d', ...
            sample_index,sample_now.total_stars_in_full_fov),'FontSize',10);
    end

    sgtitle('7°×7°全视场恒星投影及49个0.4°微视场边界');
    save_figure_probability_fov(sample_map_figure, ...
        fullfile(root_dir,'Probability_star_in_FOV_SampleMaps.png'));
end

%% 16. 保存结果
Probability_star_in_FOV_Result.figure_field_probability = ...
    fullfile(root_dir,'Probability_star_in_FOV_FieldProbability.png');
Probability_star_in_FOV_Result.figure_adjacent_joint_probability = ...
    fullfile(root_dir,'Probability_star_in_FOV_AdjacentJointProbability.png');
Probability_star_in_FOV_Result.figure_adjacent_joint_summary = ...
    fullfile(root_dir,'Probability_star_in_FOV_AdjacentJointSummary.png');
Probability_star_in_FOV_Result.figure_conditional_probability = ...
    fullfile(root_dir,'Probability_star_in_FOV_ConditionalProbability.png');
Probability_star_in_FOV_Result.figure_sample_maps = ...
    fullfile(root_dir,'Probability_star_in_FOV_SampleMaps.png');

output_mat_file = fullfile(root_dir,'Probability_star_in_FOV_Result.mat');
try
    save(output_mat_file,'Probability_star_in_FOV_Result','-v7.3');
catch save_error
    warning('使用-v7.3保存失败，改用默认MAT格式：%s',save_error.message);
    save(output_mat_file,'Probability_star_in_FOV_Result');
end

%% 17. 输出关键统计结果
fprintf('\n============================================================\n');
fprintf('49个微视场恒星出现概率统计结果\n');
fprintf('============================================================\n');
fprintf('平均单视场星点数           : %.6f\n',mean(field_mean_star_count));
fprintf('平均单视场至少出现1颗星概率: %.6f (%.3f%%)\n', ...
    mean(field_detection_probability),100*mean(field_detection_probability));
fprintf('水平相邻视场平均联合概率   : %.6f\n', ...
    mean_joint_probability_by_type(1));
fprintf('垂直相邻视场平均联合概率   : %.6f\n', ...
    mean_joint_probability_by_type(2));
fprintf('对角相邻视场平均联合概率   : %.6f\n', ...
    mean_joint_probability_by_type(3));

for target_index = 1:target_count
    fprintf('\n累计发现至少%d颗星：\n',scan_result(target_index).target_star_count);
    fprintf('  达到目标的概率           : %.6f (%.3f%%)\n', ...
        scan_result(target_index).reach_probability, ...
        100*scan_result(target_index).reach_probability);
    fprintf('  未扫描区域仍有星的条件概率: %.6f (%.3f%%)\n', ...
        scan_result(target_index).conditional_unscanned_detection_probability, ...
        100*scan_result(target_index).conditional_unscanned_detection_probability);
    fprintf('  平均已扫描微视场数       : %.4f\n', ...
        scan_result(target_index).mean_scanned_field_count);
    fprintf('  未扫描区域平均剩余星数   : %.4f\n', ...
        scan_result(target_index).mean_unscanned_star_count);
    fprintf('  恰好发现目标颗数的概率   : %.6f (%.3f%%)\n', ...
        scan_result(target_index).exact_target_probability, ...
        100*scan_result(target_index).exact_target_probability);
    fprintf('  恰好发现目标颗数时的条件概率: %.6f\n', ...
        scan_result(target_index).conditional_unscanned_detection_probability_exact);
end

fprintf('\n结果文件：%s\n',output_mat_file);
fprintf('============================================================\n');

%% ========================================================================
% 局部函数
%% ========================================================================

function R = attitude_to_rotation_probability_fov(attitude_rad)
% 与ID0713/Star_distribution_H4_test.m保持一致。
attitude_rad = double(attitude_rad(:)');
if numel(attitude_rad) ~= 3 || any(~isfinite(attitude_rad))
    error('姿态必须为包含RA、Dec、Roll的三个有限弧度值。');
end

ra = attitude_rad(1);
dec = attitude_rad(2);
roll = attitude_rad(3);

boresight = [cos(dec)*cos(ra);cos(dec)*sin(ra);sin(dec)];
east = [-sin(ra);cos(ra);0];
north = [-sin(dec)*cos(ra);-sin(dec)*sin(ra);cos(dec)];

camera_x = cos(roll)*east+sin(roll)*north;
camera_x = camera_x/norm(camera_x);
camera_z = boresight/norm(boresight);
camera_y = cross(camera_z,camera_x);
camera_y = camera_y/norm(camera_y);

R = [camera_x';camera_y';camera_z'];
end

function index = build_catalog_index_probability_fov(catalog_vector,step_deg)
n_ra = round(360/step_deg);
n_dec = round(180/step_deg);

ra_deg = mod(atan2d(catalog_vector(:,2),catalog_vector(:,1)),360);
dec_deg = asind(max(-1,min(1,catalog_vector(:,3))));

ra_bin = min(max(floor(ra_deg/step_deg)+1,1),n_ra);
dec_bin = min(max(floor((dec_deg+90)/step_deg)+1,1),n_dec);
cell_id = (dec_bin-1)*n_ra+ra_bin;

[cell_id_sorted,sort_order] = sort(cell_id);
cell_count = accumarray(cell_id_sorted,1,[n_ra*n_dec,1]);
cell_start = [1;cumsum(cell_count(1:end-1))+1];

index = struct('step_deg',step_deg,'n_ra',n_ra,'n_dec',n_dec, ...
    'sorted_catalog_index',sort_order,'cell_count',cell_count, ...
    'cell_start',cell_start);
end

function candidate_index = query_catalog_index_probability_fov( ...
    index,ra_center_deg,dec_center_deg,radius_deg)
step = index.step_deg;
n_ra = index.n_ra;
n_dec = index.n_dec;

dec_low = max(-90,dec_center_deg-radius_deg-step);
dec_high = min(90,dec_center_deg+radius_deg+step);
dec_bin_low = max(1,floor((dec_low+90)/step)+1);
dec_bin_high = min(n_dec,floor((dec_high+90)/step)+1);
dec_bins = dec_bin_low:dec_bin_high;

% 若球面搜索区域接近/包含天极，则检索全部赤经区间。
if abs(dec_center_deg)+radius_deg+step >= 90
    ra_bins = 1:n_ra;
else
    ra_half_width = asind(min(1, ...
        sind(radius_deg+step)/cosd(dec_center_deg)))+step;
    if 2*ra_half_width >= 360
        ra_bins = 1:n_ra;
    else
        ra_unwrapped = floor((ra_center_deg-ra_half_width)/step): ...
            floor((ra_center_deg+ra_half_width)/step);
        ra_bins = unique(mod(ra_unwrapped,n_ra)+1);
    end
end

[ra_grid,dec_grid] = meshgrid(ra_bins,dec_bins);
cell_ids = (dec_grid(:)-1)*n_ra+ra_grid(:);
counts = index.cell_count(cell_ids);
total_count = sum(counts);

if total_count == 0
    candidate_index = zeros(0,1);
    return;
end

candidate_index = zeros(total_count,1);
write_position = 1;
for k = 1:numel(cell_ids)
    count_now = counts(k);
    if count_now > 0
        start_now = index.cell_start(cell_ids(k));
        source_index = index.sorted_catalog_index( ...
            start_now:start_now+count_now-1);
        candidate_index(write_position:write_position+count_now-1) = ...
            source_index;
        write_position = write_position+count_now;
    end
end
end

function [pair_a,pair_b,pair_type,pair_orientation] = ...
    build_adjacent_pairs_probability_fov(grid_size)
% pair_type：1水平、2垂直、3对角。
% pair_orientation：1水平、2垂直、3右下对角、4左下对角。
pair_a = zeros(0,1);
pair_b = zeros(0,1);
pair_type = zeros(0,1);
pair_orientation = zeros(0,1);

for row = 1:grid_size
    for col = 1:grid_size
        id = (row-1)*grid_size+col;

        if col < grid_size
            pair_a(end+1,1) = id;
            pair_b(end+1,1) = id+1;
            pair_type(end+1,1) = 1;
            pair_orientation(end+1,1) = 1;
        end
        if row < grid_size
            pair_a(end+1,1) = id;
            pair_b(end+1,1) = id+grid_size;
            pair_type(end+1,1) = 2;
            pair_orientation(end+1,1) = 2;
        end
        if row < grid_size && col < grid_size
            pair_a(end+1,1) = id;
            pair_b(end+1,1) = id+grid_size+1;
            pair_type(end+1,1) = 3;
            pair_orientation(end+1,1) = 3;
        end
        if row < grid_size && col > 1
            pair_a(end+1,1) = id;
            pair_b(end+1,1) = id+grid_size-1;
            pair_type(end+1,1) = 3;
            pair_orientation(end+1,1) = 4;
        end
    end
end
end

function image_out = render_star_map_probability_fov( ...
    x_mm,y_mm,mag,half_width_mm,image_size_px,psf_sigma_px)
image_double = zeros(image_size_px,image_size_px);
if isempty(x_mm)
    image_out = uint8(image_double);
    return;
end

[u,v] = map_mm_to_pixel_probability_fov( ...
    x_mm,y_mm,half_width_mm,image_size_px);
flux = 10.^(-0.4*double(mag(:)'));
flux = flux/max(flux);
amplitude = 230*flux;
radius = max(2,ceil(3*psf_sigma_px));

for k = 1:numel(u)
    x0 = round(u(k));
    y0 = round(v(k));
    x1 = max(1,x0-radius);
    x2 = min(image_size_px,x0+radius);
    y1 = max(1,y0-radius);
    y2 = min(image_size_px,y0+radius);

    [dx,dy] = meshgrid((x1-x0):(x2-x0),(y1-y0):(y2-y0));
    psf = amplitude(k)*exp(-(dx.^2+dy.^2)/(2*psf_sigma_px^2));
    image_double(y1:y2,x1:x2) = min( ...
        255,image_double(y1:y2,x1:x2)+psf);
end
image_out = uint8(round(image_double));
end

function [u,v] = map_mm_to_pixel_probability_fov( ...
    x_mm,y_mm,half_width_mm,image_size_px)
u = 1+(double(x_mm)+half_width_mm)./(2*half_width_mm)*(image_size_px-1);
v = 1+(half_width_mm-double(y_mm))./(2*half_width_mm)*(image_size_px-1);
end

function X = normalize_rows_probability_fov(X)
X = double(X);
row_norm = sqrt(sum(X.^2,2));
if any(row_norm < eps) || any(~isfinite(row_norm))
    error('星表方向矢量中存在零向量或非有限值。');
end
X = X./row_norm;
end

function file_path = locate_catalog_probability_fov(file_name,folder_list)
file_path = '';
folder_list = unique(folder_list,'stable');
for folder_index = 1:numel(folder_list)
    folder_now = folder_list{folder_index};
    if exist(folder_now,'dir') ~= 7
        continue;
    end

    direct_file = fullfile(folder_now,file_name);
    if exist(direct_file,'file') == 2
        file_path = direct_file;
        return;
    end

    recursive_file = dir(fullfile(folder_now,'**',file_name));
    if ~isempty(recursive_file)
        file_path = fullfile(recursive_file(1).folder, ...
            recursive_file(1).name);
        return;
    end
end
error('找不到所需4等星星表：%s。',file_name);
end

function save_figure_probability_fov(figure_handle,file_name)
try
    exportgraphics(figure_handle,file_name,'Resolution',300);
catch
    saveas(figure_handle,file_name);
end
end
