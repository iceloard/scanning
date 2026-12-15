clc;
clear;
close all;

%% Sim_for_one_test_1210
% =========================================================================
% 对GET_atti_in_2_star_candidates.mat中指定姿态组的双星候选姿态进行
% 基于“已扫描但未观测到星点的选通视场”的第一步筛选。
%
% 使用方法：
%   修改att_num_test即可选择测试哪一组姿态，默认测试第1组。
%
% 筛选原理：
%   1. 从noisy_star_data{att_num_test}读取已经叠加0.5 pixel高斯误差的
%      星点坐标，不重新生成噪声。
%   2. 根据带噪星点所在的选通视场，找出编号最小的两个非空视场。
%   3. 假设视场按1,2,...,49的编号顺序串行扫描。若前两个非空视场为
%      [19,25]，则1:18和20:24号视场均属于已扫描但无星点的空视场。
%   4. 对每一个双星候选姿态，将完整H4星表投影到49个圆形微视场，
%      并严格沿用Get_star_data_in_H4.m中的视场分配、圆形边界和
%      640×512后端像素有效性判断。
%   5. 如果候选姿态预测在任一已扫描空视场中存在至少一颗有效星点，
%      则排除该候选姿态；否则保留。
%   6. catalog_index及candidate_is_true_catalog_pair只用于筛选后的
%      结果评价，不参与空视场筛选。
%
% 输出：
%   Sim_for_one_test_1210_result_attN.mat
%   保存原始候选数、保留/排除索引、候选姿态的49视场预测星数、
%   空视场预测星数以及第一步筛选后的候选姿态。
%
% 显示设置：
%   start_show_num和end_show_num指定筛选前的原始候选姿态编号范围；
%   无论候选姿态最终被保留还是排除，均显示其49微视场重投影图，
%   以便人工检查空视场筛选是否误删可行候选。图像不保存到本地。
%
% 注意：
%   本程序只做基于空视场的第一步筛选，不使用后续视场的观测信息，
%   不进行候选姿态精度排序，也不在本步骤中选择唯一姿态。
% =========================================================================

%% 1. 用户设置
att_num_test = 1;             % 测试第几组姿态，可修改为1～1000
start_show_num = 1;            % 显示原始候选姿态的起始编号
end_show_num = 10;              % 显示原始候选姿态的结束编号
save_result_mat = true;         % 保存筛选结果；若文件已存在则直接覆盖

% 重投影图像显示参数：与Get_star_data_in_H4.m保持一致
full_fov_deg = 7.0;
image_size_px = 1024;
psf_sigma_px = 1.15;
show_field_count_labels = true;
show_field_id_labels = true;

root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir)
    root_dir = pwd;
end
addpath(root_dir,'-begin');

candidate_mat_name = 'GET_atti_in_2_star_candidates.mat';
catalog_file_name = '2Mass_uniform_H4_IN10_20260706.mat';

output_mat_file = fullfile(root_dir, ...
    sprintf('Sim_for_one_test_1210_result_att%d.mat',att_num_test));


%% 2. 读取双星候选结果及带噪星点数据
candidate_mat_file = locate_file_one_test_1210( ...
    candidate_mat_name,root_dir);

data = load(candidate_mat_file, ...
    'two_star_candidate_results', ...
    'noisy_star_data', ...
    'attitude_all_deg', ...
    'star_data_parameters', ...
    'candidate_settings');

required_variables = { ...
    'two_star_candidate_results', ...
    'noisy_star_data', ...
    'attitude_all_deg', ...
    'star_data_parameters'};

for k = 1:numel(required_variables)
    if ~isfield(data,required_variables{k})
        error('%s中缺少变量%s。', ...
            candidate_mat_name,required_variables{k});
    end
end

two_star_candidate_results = data.two_star_candidate_results;
noisy_star_data = data.noisy_star_data;
attitude_all_deg = double(data.attitude_all_deg);
star_data_parameters = data.star_data_parameters;

pose_count = numel(two_star_candidate_results);

if ~iscell(two_star_candidate_results) || ~iscell(noisy_star_data)
    error('two_star_candidate_results和noisy_star_data必须为cell数组。');
end
if numel(noisy_star_data) ~= pose_count || ...
        size(attitude_all_deg,1) ~= pose_count
    error('候选结果、带噪星点数据和姿态数据的组数不一致。');
end
if ~isscalar(att_num_test) || ~isfinite(att_num_test) || ...
        fix(att_num_test) ~= att_num_test || ...
        att_num_test < 1 || att_num_test > pose_count
    error('att_num_test必须是1～%d之间的整数。',pose_count);
end

if ~isscalar(start_show_num) || ~isfinite(start_show_num) || ...
        fix(start_show_num) ~= start_show_num || start_show_num < 1
    error('start_show_num必须为大于或等于1的整数。');
end
if ~isscalar(end_show_num) || ~isfinite(end_show_num) || ...
        fix(end_show_num) ~= end_show_num || end_show_num < start_show_num
    error('end_show_num必须为不小于start_show_num的整数。');
end

pose_result = two_star_candidate_results{att_num_test};
noisy_sample = noisy_star_data{att_num_test};

if isempty(pose_result) || isempty(noisy_sample)
    error('第%d组姿态的候选结果或带噪星点数据为空。',att_num_test);
end

required_result_fields = { ...
    'selected_field_id', ...
    'candidate_count', ...
    'candidate_catalog_pair', ...
    'candidate_attitude_deg', ...
    'candidate_rotation_matrix', ...
    'candidate_is_true_catalog_pair'};

for k = 1:numel(required_result_fields)
    if ~isfield(pose_result,required_result_fields{k})
        error('第%d组候选结果中缺少字段%s。', ...
            att_num_test,required_result_fields{k});
    end
end

required_noisy_fields = { ...
    'field_id', ...
    'pixel_x_noisy', ...
    'pixel_y_noisy', ...
    'pixel_valid_after_noise'};

for k = 1:numel(required_noisy_fields)
    if ~isfield(noisy_sample,required_noisy_fields{k})
        error('第%d组带噪星点数据中缺少字段%s。', ...
            att_num_test,required_noisy_fields{k});
    end
end

%% 3. 读取原始星图生成参数，确保候选姿态预测与原始星图一致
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

%% 4. 根据已经叠加噪声的观测坐标，确定前两个非空视场
observed_field_id = double(noisy_sample.field_id(:));
pixel_x_noisy = double(noisy_sample.pixel_x_noisy(:));
pixel_y_noisy = double(noisy_sample.pixel_y_noisy(:));
pixel_valid_noisy = logical(noisy_sample.pixel_valid_after_noise(:));

star_count = numel(observed_field_id);
if numel(pixel_x_noisy) ~= star_count || ...
        numel(pixel_y_noisy) ~= star_count || ...
        numel(pixel_valid_noisy) ~= star_count
    error('第%d组带噪星点数据的字段长度不一致。',att_num_test);
end

% 只使用叠加噪声后仍在探测器范围内的有效星点。
observed_valid = pixel_valid_noisy & ...
    isfinite(observed_field_id) & ...
    observed_field_id >= 1 & observed_field_id <= field_count & ...
    abs(observed_field_id-round(observed_field_id)) < 1e-9 & ...
    isfinite(pixel_x_noisy) & isfinite(pixel_y_noisy) & ...
    pixel_x_noisy >= 1 & pixel_x_noisy <= detector_width_px & ...
    pixel_y_noisy >= 1 & pixel_y_noisy <= detector_height_px;

observed_nonempty_fields = unique( ...
    observed_field_id(observed_valid),'sorted');

if numel(observed_nonempty_fields) < 2
    error(['第%d组姿态在叠加噪声后只有%d个非空视场，' ...
        '无法构造前两个非空视场的空视场约束。'], ...
        att_num_test,numel(observed_nonempty_fields));
end

% 前两个非空视场，按1～49的编号从小到大排列。
selected_fields = observed_nonempty_fields(1:2);

% 与候选生成程序中保存的两个视场编号交叉检查。
saved_selected_fields = double(pose_result.selected_field_id(:)');
if numel(saved_selected_fields) ~= 2 || ...
        ~isequal(saved_selected_fields,selected_fields(:)')
    error(['第%d组姿态的视场编号与候选结果不一致。' ...
        '带噪星点重新计算为[%s]，候选文件保存为[%s]。'], ...
        att_num_test, ...
        num2str(selected_fields(:)'), ...
        num2str(saved_selected_fields));
end

% 串行扫描至第二个非空视场时，除两个已观测到星点的视场外，
% 所有编号更小的视场均已被扫描且未检测到星点。
scanned_field_ids = 1:selected_fields(2);
empty_field_ids = setdiff( ...
    scanned_field_ids,selected_fields,'stable');

%% 5. 提取前两个非空视场中的带噪星点坐标
% 一个视场内可能不止一颗星，因此保留这两个视场中的全部观测星点。
observed_star_indices = find(observed_valid & ...
    ismember(observed_field_id,selected_fields));

observed_star_table = [ ...
    observed_star_indices, ...
    observed_field_id(observed_star_indices), ...
    pixel_x_noisy(observed_star_indices), ...
    pixel_y_noisy(observed_star_indices)];

%% 6. 读取完整H4星表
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


%% 7. 建立星表空间索引，加速每个候选姿态的星点预测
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


%% 8. 读取本组图像生成的全部双星候选姿态
candidate_attitude_deg = ...
    double(pose_result.candidate_attitude_deg);
candidate_rotation_matrix = ...
    double(pose_result.candidate_rotation_matrix);

original_candidate_count = size(candidate_attitude_deg,1);

if size(candidate_attitude_deg,2) ~= 3
    error('candidate_attitude_deg应为N×3矩阵。');
end
if size(candidate_rotation_matrix,1) ~= 3 || ...
        size(candidate_rotation_matrix,2) ~= 3 || ...
        size(candidate_rotation_matrix,3) ~= original_candidate_count
    error('candidate_rotation_matrix与candidate_attitude_deg的候选数量不一致。');
end
if double(pose_result.candidate_count) ~= original_candidate_count
    error('candidate_count与candidate_attitude_deg的行数不一致。');
end

if original_candidate_count == 0
    error('第%d组姿态没有双星候选姿态，无法进行本次筛选。',att_num_test);
end


%% 9. 对每个候选姿态，预测完整H4星表在49个微视场中的分布
% 每一行对应一个候选姿态，每一列对应一个选通视场。
candidate_predicted_field_star_count = ...
    zeros(original_candidate_count,field_count);

candidate_predicted_empty_field_star_count = ...
    zeros(original_candidate_count,numel(empty_field_ids));

candidate_predicted_empty_field_total_star_count = ...
    zeros(original_candidate_count,1);

candidate_has_star_in_empty_fields = ...
    false(original_candidate_count,1);

candidate_first_conflicting_empty_field_id = ...
    nan(original_candidate_count,1);

% 保存每个候选姿态在空视场中的星点数，不使用真实星点编号进行筛选。
for candidate_index = 1:original_candidate_count

    R_candidate = candidate_rotation_matrix(:,:,candidate_index);

    if any(~isfinite(R_candidate(:)))
        error('第%d个候选姿态的旋转矩阵包含非有限值。',candidate_index);
    end

    predicted_field_count = predict_catalog_field_occupancy_1210( ...
        R_candidate,catalog_vectors,catalog_mag,catalog_searcher, ...
        catalog_search_radius_chord, ...
        field_center_x_mm,field_center_y_mm, ...
        field_radius_mm,field_pitch_mm,center_index, ...
        front_focal_length_mm,system_focal_length_mm, ...
        pixel_size_mm,detector_center_px, ...
        detector_width_px,detector_height_px,grid_size);

    candidate_predicted_field_star_count(candidate_index,:) = ...
        predicted_field_count(:)';

    if ~isempty(empty_field_ids)
        empty_count_now = predicted_field_count(empty_field_ids);
        candidate_predicted_empty_field_star_count(candidate_index,:) = ...
            empty_count_now(:)';

        candidate_predicted_empty_field_total_star_count(candidate_index) = ...
            sum(empty_count_now);

        occupied_empty_field_position = find(empty_count_now>0,1,'first');

        if ~isempty(occupied_empty_field_position)
            candidate_has_star_in_empty_fields(candidate_index) = true;
            candidate_first_conflicting_empty_field_id(candidate_index) = ...
                empty_field_ids(occupied_empty_field_position);
        end
    end

end

%% 10. 根据空视场约束筛选候选姿态
% 只要候选姿态预测在任一已扫描空视场中存在至少一颗有效H4星，
% 就认为它与实际扫描结果矛盾，排除该候选姿态。
candidate_survivor_index = find(~candidate_has_star_in_empty_fields);
candidate_rejected_index = find(candidate_has_star_in_empty_fields);

surviving_candidate_count = numel(candidate_survivor_index);
rejected_candidate_count = numel(candidate_rejected_index);

%% 11. 形成筛选后的候选姿态数据
filtered_pose_result = pose_result;

% 所有候选属性均按相同的候选索引同步筛选。
row_candidate_fields = { ...
    'candidate_catalog_pair', ...
    'candidate_observed_star_data_index', ...
    'candidate_observed_field_id', ...
    'candidate_observed_pair_number', ...
    'candidate_observed_angular_distance_deg', ...
    'candidate_catalog_angular_distance_deg', ...
    'candidate_angular_distance_residual_deg', ...
    'candidate_attitude_deg', ...
    'candidate_attitude_error_deg', ...
    'candidate_attitude_error_angle_deg', ...
    'candidate_is_true_catalog_pair'};

for k = 1:numel(row_candidate_fields)
    field_name = row_candidate_fields{k};
    if isfield(pose_result,field_name)
        field_value = pose_result.(field_name);
        if size(field_value,1) ~= original_candidate_count
            error('候选字段%s的行数与候选姿态数量不一致。',field_name);
        end
        filtered_pose_result.(field_name) = ...
            field_value(candidate_survivor_index,:);
    end
end

filtered_pose_result.candidate_rotation_matrix = ...
    candidate_rotation_matrix(:,:,candidate_survivor_index);
filtered_pose_result.candidate_count = surviving_candidate_count;

% 将第一步筛选信息附加到筛选后的姿态结果中。
filtered_pose_result.first_stage_filter = struct( ...
    'method','Empty-field negative observation constraint', ...
    'selected_field_id',selected_fields, ...
    'empty_field_id',empty_field_ids, ...
    'original_candidate_count',original_candidate_count, ...
    'surviving_candidate_count',surviving_candidate_count, ...
    'rejected_candidate_count',rejected_candidate_count, ...
    'survivor_original_index',candidate_survivor_index, ...
    'rejected_original_index',candidate_rejected_index);

%% 12. 仅在筛选完成后，利用真实星表身份评价筛选效果
% candidate_is_true_catalog_pair不参与任何候选筛选判断。
candidate_is_true_catalog_pair = ...
    logical(pose_result.candidate_is_true_catalog_pair(:));

if numel(candidate_is_true_catalog_pair) ~= original_candidate_count
    error('candidate_is_true_catalog_pair的数量与候选姿态数量不一致。');
end

true_candidate_count_before = nnz(candidate_is_true_catalog_pair);
true_candidate_count_after = ...
    nnz(candidate_is_true_catalog_pair(candidate_survivor_index));

if true_candidate_count_before > 0
    true_candidate_retention_rate = ...
        true_candidate_count_after/true_candidate_count_before;
else
    true_candidate_retention_rate = NaN;
end

%% 14. 整理并保存第一步筛选结果
first_stage_filter_result = struct();

first_stage_filter_result.att_num_test = att_num_test;
first_stage_filter_result.true_attitude_deg = ...
    attitude_all_deg(att_num_test,:);
first_stage_filter_result.selected_field_id = selected_fields;
first_stage_filter_result.scanned_field_id = scanned_field_ids;
first_stage_filter_result.empty_field_id = empty_field_ids;
first_stage_filter_result.observed_star_table = observed_star_table;

first_stage_filter_result.original_candidate_count = ...
    original_candidate_count;
first_stage_filter_result.surviving_candidate_count = ...
    surviving_candidate_count;
first_stage_filter_result.rejected_candidate_count = ...
    rejected_candidate_count;

first_stage_filter_result.candidate_survivor_index = ...
    candidate_survivor_index;
first_stage_filter_result.candidate_rejected_index = ...
    candidate_rejected_index;
first_stage_filter_result.candidate_has_star_in_empty_fields = ...
    candidate_has_star_in_empty_fields;
first_stage_filter_result.candidate_first_conflicting_empty_field_id = ...
    candidate_first_conflicting_empty_field_id;

first_stage_filter_result.candidate_predicted_field_star_count = ...
    candidate_predicted_field_star_count;
first_stage_filter_result.candidate_predicted_empty_field_star_count = ...
    candidate_predicted_empty_field_star_count;
first_stage_filter_result.candidate_predicted_empty_field_total_star_count = ...
    candidate_predicted_empty_field_total_star_count;

first_stage_filter_result.true_candidate_count_before = ...
    true_candidate_count_before;
first_stage_filter_result.true_candidate_count_after = ...
    true_candidate_count_after;
first_stage_filter_result.true_candidate_retention_rate = ...
    true_candidate_retention_rate;

first_stage_filter_result.filter_description = [ ...
    'Reject a candidate if the full H4 catalog predicts one or more ' ...
    'detector-valid stars in any previously scanned empty micro-FOV.'];

if save_result_mat
    save(output_mat_file, ...
        'att_num_test', ...
        'selected_fields', ...
        'empty_field_ids', ...
        'observed_star_table', ...
        'candidate_attitude_deg', ...
        'candidate_survivor_index', ...
        'candidate_rejected_index', ...
        'candidate_has_star_in_empty_fields', ...
        'candidate_predicted_field_star_count', ...
        'candidate_predicted_empty_field_star_count', ...
        'candidate_predicted_empty_field_total_star_count', ...
        'filtered_pose_result', ...
        'first_stage_filter_result', ...
        'star_data_parameters', ...
        '-v7.3');

end



%% 15. 显示原始候选姿态指定编号范围内的49微视场重投影图像
% start_show_num和end_show_num均对应筛选前的原始候选编号。
% 即使候选姿态已被空视场算法排除，也照常显示，供人工检查筛选是否误删。
full_half_width_mm = front_focal_length_mm*tand(full_fov_deg/2);

if original_candidate_count > 0 && ...
        start_show_num <= original_candidate_count

    actual_end_show_num = min(end_show_num,original_candidate_count);
    display_candidate_indices = start_show_num:actual_end_show_num;

    for candidate_index = display_candidate_indices

        R_candidate = candidate_rotation_matrix(:,:,candidate_index);

        % 对原始候选姿态逐一重投影完整H4星表，生成49视场图像。
        [~,projected_star_data] = predict_catalog_field_occupancy_1210( ...
            R_candidate,catalog_vectors,catalog_mag,catalog_searcher, ...
            catalog_search_radius_chord, ...
            field_center_x_mm,field_center_y_mm, ...
            field_radius_mm,field_pitch_mm,center_index, ...
            front_focal_length_mm,system_focal_length_mm, ...
            pixel_size_mm,detector_center_px, ...
            detector_width_px,detector_height_px,grid_size);

        candidate_is_kept = ~candidate_has_star_in_empty_fields(candidate_index);
        conflicting_empty_field_id = ...
            candidate_first_conflicting_empty_field_id(candidate_index);

        show_candidate_fov_reprojection_1210( ...
            projected_star_data, ...
            candidate_attitude_deg(candidate_index,:), ...
            candidate_index,candidate_is_kept, ...
            conflicting_empty_field_id, ...
            field_count,field_center_x_mm,field_center_y_mm, ...
            field_radius_mm,full_half_width_mm,image_size_px, ...
            psf_sigma_px,show_field_count_labels,show_field_id_labels);
    end
end

fprintf('空视场筛选后剩余候选姿态数量：%d；候选姿态数据见 filtered_pose_result.candidate_attitude_deg。\n', ...
    surviving_candidate_count);

%% ========================================================================
% 局部函数
%% ========================================================================

function file_path = locate_file_one_test_1210(file_name,root_dir)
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


function show_candidate_fov_reprojection_1210( ...
    projected_star_data,candidate_attitude_deg,candidate_index, ...
    candidate_is_kept,conflicting_empty_field_id, ...
    field_count,field_center_x_mm,field_center_y_mm, ...
    field_radius_mm,full_half_width_mm,image_size_px,psf_sigma_px, ...
    show_field_count_labels,show_field_id_labels)
% 按Get_star_data_in_H4.m的样式显示候选姿态对应的49微视场重投影图。
% 只创建MATLAB图窗，不保存图片文件。

image_now = render_star_map_h4_1210( ...
    projected_star_data.x_mm,projected_star_data.y_mm, ...
    projected_star_data.magnitude,full_half_width_mm, ...
    image_size_px,psf_sigma_px);
image_show = 255-image_now;

figure_position = [ ...
    100+25*mod(candidate_index-1,6), ...
     80+25*mod(candidate_index-1,6), ...
    950,900];

if candidate_is_kept
    filter_status_text = '保留';
    filter_status_color = [0.00,0.45,0.10];
else
    filter_status_text = '排除';
    filter_status_color = [0.80,0.05,0.05];
end

figure( ...
    'Name',sprintf('Original candidate %d - %s', ...
    candidate_index,filter_status_text), ...
    'NumberTitle','off', ...
    'Color','w', ...
    'Position',figure_position);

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

if candidate_is_kept
    filter_status_detail = '空视场筛选：保留';
else
    filter_status_detail = sprintf( ...
        '空视场筛选：排除（冲突视场%d）',conflicting_empty_field_id);
end

title(sprintf([ ...
    '原始候选%d：%s；RA=%.5f°，Dec=%.5f°，Roll=%.5f°；' ...
    '有效星点=%d，原始星点=%d，无效星点=%d'], ...
    candidate_index,filter_status_detail, ...
    candidate_attitude_deg(1),candidate_attitude_deg(2), ...
    candidate_attitude_deg(3),valid_star_count, ...
    raw_star_count,invalid_star_count), ...
    'Color',filter_status_color,'FontSize',11,'Interpreter','none');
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
