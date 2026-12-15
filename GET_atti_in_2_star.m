clc;
clear;
close all;

%% GET_atti_in_2_star
% =========================================================================
% 基于1000组Star_data_H4_1205.mat星图，执行带角距容差的双星候选匹配。
%
% 处理流程
%   1. 每组姿态对应一幅固定星图；对该图像中的全部有效星点各施加一次
%      独立的0.5 pixel高斯定位误差，不对同一幅图像重复进行噪声蒙特卡洛。
%   2. 找出该幅图像中编号最小的两个非空选通视场。
%   3. 取这两个视场内的全部有效星点，构造所有跨视场观测星对。
%   4. 根据两颗观测星的带噪像素坐标恢复相机方向矢量，并计算观测Angular
%      Distance。
%   5. 在全球H4星表中搜索所有Angular Distance落入观测角距±容差的有序
%      星表双星匹配。搜索时不使用star_data.catalog_index。
%   6. 每一组星表双星匹配分别与对应观测星对执行一次TRIAD双矢量定姿。
%   7. 不进行候选姿态择优、不截断候选数量；保存所有候选姿态及其匹配、
%      角距残差、旋转矩阵和姿态误差。
%   8. 对全部1000组图像重复处理，将所有数据保存到一个MAT文件。
%
% 角距搜索容差：
%   每个星点的x/y像素定位误差标准差为sigma_pixel。
%   单星角度测量标准差近似为：
%       sigma_theta = atan(sigma_pixel*pixel_size/system_focal_length)
%   两颗独立星点的Angular Distance误差标准差近似为：
%       sigma_pair = sqrt(2)*sigma_theta
%   搜索范围采用±angular_distance_gate_sigma*sigma_pair，默认3 sigma。
%
% 候选结果：
%   two_star_candidate_results{k}保存第k幅图像的全部候选姿态。
%   其中candidate_attitude_deg为Ncandidate×3矩阵，每行[RA,Dec,Roll]。
%   candidate_catalog_pair为Ncandidate×2星表索引，顺序对应观测星对。
%   candidate_rotation_matrix为3×3×Ncandidate旋转矩阵。
%   candidate_is_true_catalog_pair仅用于事后评价，不参与候选搜索。
%
% 本程序不会修改Star_data_H4_1205.mat，也不会调用PyramidADSS或QUEST。
% 输出MAT文件若已存在，程序会停止以避免覆盖已有结果。
% =========================================================================

%% 1. 参数设置
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir)
    root_dir = pwd;
end
addpath(root_dir,'-begin');

star_data_file_name = 'Star_data_H4_1205.mat';
catalog_file_name = '2Mass_uniform_H4_IN10_20260706.mat';

% 每个星点像素坐标轴的高斯定位误差标准差
sigma_pixel = 0.5;

% Angular Distance搜索门限倍数：±3 sigma
angular_distance_gate_sigma = 3.0;

% KD-tree批量检索参数
catalog_search_batch_size = 1024;

% 双矢量几何退化门限
minimum_pair_separation_deg = 0.05;

% 输出文件：保存1000幅图像的全部双星候选姿态
output_mat_file = fullfile(root_dir, ...
    'GET_atti_in_2_star_candidates.mat');

% 固定随机数种子，保证每次运行的单幅图像噪声可复现
random_seed = 1209;

%% 2. 读取1000组星图和姿态数据
star_data_file = locate_file_two_star(star_data_file_name,root_dir);
data_struct = load(star_data_file);

required_variables = {'star_data','attitude_all_deg','star_data_parameters'};
for k = 1:numel(required_variables)
    if ~isfield(data_struct,required_variables{k})
        error('%s中缺少变量%s。', ...
            star_data_file_name,required_variables{k});
    end
end

star_data = data_struct.star_data;
attitude_all_deg = double(data_struct.attitude_all_deg);
star_data_parameters = data_struct.star_data_parameters;

if ~iscell(star_data)
    error('star_data必须为cell数组，每个单元对应一幅姿态图像。');
end

sample_count = numel(star_data);
if size(attitude_all_deg,1) ~= sample_count
    error('star_data数量与attitude_all_deg行数不一致。');
end
if sample_count ~= 1000
    error('当前数据包含%d组姿态，而本任务要求处理1000组。',sample_count);
end

%% 3. 读取星图生成时使用的真实成像参数
grid_size = star_data_parameters.grid_size;
field_pitch_mm = star_data_parameters.field_pitch_mm;
front_focal_length_mm = star_data_parameters.front_focal_length_mm;
system_focal_length_mm = star_data_parameters.system_focal_length_mm;
detector_pixel_size_um = star_data_parameters.detector_pixel_size_um;
detector_width_px = star_data_parameters.detector_width_px;
detector_height_px = star_data_parameters.detector_height_px;
detector_center_px = double(star_data_parameters.detector_center_px(:)');

pixel_size_mm = detector_pixel_size_um*1e-3;

if grid_size ~= 7
    error('当前程序要求7×7共49个选通视场。');
end
if numel(detector_center_px) ~= 2
    error('detector_center_px必须为[x_center,y_center]。');
end

center_index = (grid_size+1)/2;
field_count = grid_size^2;
field_id_all = (1:field_count)';
field_row = ceil(field_id_all/grid_size);
field_col = mod(field_id_all-1,grid_size)+1;
field_center_x_mm = (field_col-center_index)*field_pitch_mm;
field_center_y_mm = (center_index-field_row)*field_pitch_mm;

%% 4. 根据0.5 pixel误差计算Angular Distance搜索容差
% 单星在局部微视场切平面内的角度测量标准差。
sigma_single_star_angle_deg = atan( ...
    sigma_pixel*pixel_size_mm/system_focal_length_mm)*180/pi;

% 两颗独立星点的角距误差标准差近似为sqrt(2)倍单星角度标准差。
sigma_pair_angular_distance_deg = ...
    sqrt(2)*sigma_single_star_angle_deg;

% 采用±3 sigma搜索范围，覆盖高斯角距误差的绝大部分概率质量。
angular_distance_tolerance_deg = ...
    angular_distance_gate_sigma*sigma_pair_angular_distance_deg;

fprintf('\n============================================================\n');
fprintf('GET_atti_in_2_star：双星角距候选匹配与双矢量定姿\n');
fprintf('姿态图像数量           : %d\n',sample_count);
fprintf('每颗星像素定位误差     : %.3f pixel/axis (1-sigma)\n',sigma_pixel);
fprintf('单星角度误差标准差     : %.6f arcsec\n', ...
    sigma_single_star_angle_deg*3600);
fprintf('双星角距误差标准差     : %.6f arcsec\n', ...
    sigma_pair_angular_distance_deg*3600);
fprintf('Angular Distance搜索范围: ±%.6f deg (±%.1f sigma)\n', ...
    angular_distance_tolerance_deg,angular_distance_gate_sigma);
fprintf('============================================================\n');

%% 5. 读取全球H4星表
catalog_file = locate_file_two_star(catalog_file_name,root_dir);
catalog_struct = load(catalog_file,'twoMASS_list');

if ~isfield(catalog_struct,'twoMASS_list')
    error('%s中不存在twoMASS_list变量。',catalog_file_name);
end

twoMASS_list_raw = double(catalog_struct.twoMASS_list);
if size(twoMASS_list_raw,2) < 4
    error('twoMASS_list至少需要4列：[星等,wx,wy,wz]。');
end

% 必须与Get_star_data_in_H4.m采用完全相同的有效行筛选顺序。
valid_catalog_row = all(isfinite(twoMASS_list_raw(:,1:4)),2);
twoMASS_list = twoMASS_list_raw(valid_catalog_row,1:4);
catalog_mag = twoMASS_list(:,1); %#ok<NASGU>
catalog_vectors = normalize_rows_two_star(twoMASS_list(:,2:4));
catalog_count = size(catalog_vectors,1);

fprintf('全球H4星表有效星数     : %d\n',catalog_count);

% 全部姿态共用一个KD-tree；只根据星表方向矢量建立索引。
catalog_searcher = KDTreeSearcher(catalog_vectors);

%% 6. 初始化输出变量
% 每个cell保存一幅图像中的所有双星候选结果。
two_star_candidate_results = cell(sample_count,1);

% 每个cell保存该幅图像全部星点施加一次定位噪声后的坐标。
noisy_star_data = cell(sample_count,1);

candidate_count_per_pose = zeros(sample_count,1);
true_candidate_count_per_pose = zeros(sample_count,1);
observed_pair_count_per_pose = zeros(sample_count,1);
selected_field_id_per_pose = nan(sample_count,2);
valid_noisy_star_count_per_pose = zeros(sample_count,1);

% 保存实验配置，方便后续分析和复现实验。
candidate_settings = struct( ...
    'sigma_pixel',sigma_pixel, ...
    'angular_distance_gate_sigma',angular_distance_gate_sigma, ...
    'sigma_single_star_angle_deg',sigma_single_star_angle_deg, ...
    'sigma_pair_angular_distance_deg',sigma_pair_angular_distance_deg, ...
    'angular_distance_tolerance_deg',angular_distance_tolerance_deg, ...
    'catalog_search_batch_size',catalog_search_batch_size, ...
    'minimum_pair_separation_deg',minimum_pair_separation_deg, ...
    'random_seed',random_seed, ...
    'catalog_file_name',catalog_file_name, ...
    'star_data_file_name',star_data_file_name);

%% 7. 对1000幅图像逐一进行噪声处理和双星候选搜索
rng(random_seed,'twister');

fprintf('\n开始处理1000幅星图...\n');

for pose_index = 1:sample_count

    sample_now = star_data{pose_index};

    required_fields = { ...
        'catalog_index','magnitude','x_mm','y_mm', ...
        'field_id','pixel_x','pixel_y','pixel_valid'};

    for field_index = 1:numel(required_fields)
        if ~isfield(sample_now,required_fields{field_index})
            error('第%d幅图像的star_data缺少字段%s。', ...
                pose_index,required_fields{field_index});
        end
    end

    % 统一为列向量。
    catalog_index_obs = double(sample_now.catalog_index(:));
    magnitude_obs = double(sample_now.magnitude(:));
    x_mm_original = double(sample_now.x_mm(:));
    y_mm_original = double(sample_now.y_mm(:));
    observed_field_id = double(sample_now.field_id(:));
    pixel_x_original = double(sample_now.pixel_x(:));
    pixel_y_original = double(sample_now.pixel_y(:));
    pixel_valid_original = logical(sample_now.pixel_valid(:));

    star_count = numel(observed_field_id);
    all_lengths = [numel(catalog_index_obs),numel(magnitude_obs), ...
        numel(x_mm_original),numel(y_mm_original), ...
        numel(pixel_x_original),numel(pixel_y_original), ...
        numel(pixel_valid_original)];

    if any(all_lengths ~= star_count)
        error('第%d幅图像的星点字段长度不一致。',pose_index);
    end

    %% 7.1 对该幅图像中的全部有效星点各施加一次0.5 pixel高斯噪声
    original_valid = pixel_valid_original & ...
        isfinite(pixel_x_original) & isfinite(pixel_y_original) & ...
        isfinite(observed_field_id) & ...
        observed_field_id >= 1 & observed_field_id <= field_count & ...
        abs(observed_field_id-round(observed_field_id)) < 1e-9 & ...
        pixel_x_original >= 1 & pixel_x_original <= detector_width_px & ...
        pixel_y_original >= 1 & pixel_y_original <= detector_height_px;

    pixel_noise_x = nan(star_count,1);
    pixel_noise_y = nan(star_count,1);

    pixel_x_noisy = pixel_x_original;
    pixel_y_noisy = pixel_y_original;

    valid_original_count = nnz(original_valid);
    if valid_original_count > 0
        pixel_noise_x(original_valid) = ...
            sigma_pixel*randn(valid_original_count,1);
        pixel_noise_y(original_valid) = ...
            sigma_pixel*randn(valid_original_count,1);

        pixel_x_noisy(original_valid) = ...
            pixel_x_original(original_valid)+pixel_noise_x(original_valid);
        pixel_y_noisy(original_valid) = ...
            pixel_y_original(original_valid)+pixel_noise_y(original_valid);
    end

    % 噪声后仍在640×512像素范围内的星点才作为有效观测。
    noisy_pixel_valid = original_valid & ...
        pixel_x_noisy >= 1 & pixel_x_noisy <= detector_width_px & ...
        pixel_y_noisy >= 1 & pixel_y_noisy <= detector_height_px;

    %% 7.2 使用微视场局部坐标系，将带噪像素坐标转换为相机方向矢量
    % 同时反算前端统一像面mm坐标，保持pixel与mm坐标由同一噪声决定。
    [camera_vector_noisy,x_mm_from_noisy_pixel,y_mm_from_noisy_pixel] = ...
        pixel_to_camera_vector_h4( ...
        pixel_x_noisy,pixel_y_noisy,observed_field_id,noisy_pixel_valid, ...
        field_center_x_mm,field_center_y_mm, ...
        front_focal_length_mm,system_focal_length_mm, ...
        pixel_size_mm,detector_center_px);

    [~,x_mm_from_original_pixel,y_mm_from_original_pixel] = ...
        pixel_to_camera_vector_h4( ...
        pixel_x_original,pixel_y_original,observed_field_id,original_valid, ...
        field_center_x_mm,field_center_y_mm, ...
        front_focal_length_mm,system_focal_length_mm, ...
        pixel_size_mm,detector_center_px);

    x_mm_noisy = nan(star_count,1);
    y_mm_noisy = nan(star_count,1);
    x_mm_noise = nan(star_count,1);
    y_mm_noise = nan(star_count,1);

    % 保留原始mm坐标作为基准，将同一像素噪声造成的位移叠加到原始mm坐标。
    x_mm_noisy(noisy_pixel_valid) = ...
        x_mm_original(noisy_pixel_valid) + ...
        x_mm_from_noisy_pixel(noisy_pixel_valid) - ...
        x_mm_from_original_pixel(noisy_pixel_valid);
    y_mm_noisy(noisy_pixel_valid) = ...
        y_mm_original(noisy_pixel_valid) + ...
        y_mm_from_noisy_pixel(noisy_pixel_valid) - ...
        y_mm_from_original_pixel(noisy_pixel_valid);

    x_mm_noise(noisy_pixel_valid) = ...
        x_mm_noisy(noisy_pixel_valid)-x_mm_original(noisy_pixel_valid);
    y_mm_noise(noisy_pixel_valid) = ...
        y_mm_noisy(noisy_pixel_valid)-y_mm_original(noisy_pixel_valid);

    %% 7.3 保存该幅图像中全部星点的带噪坐标
    sample_noisy = sample_now;
    sample_noisy.pixel_x_original = pixel_x_original;
    sample_noisy.pixel_y_original = pixel_y_original;
    sample_noisy.pixel_noise_x = pixel_noise_x;
    sample_noisy.pixel_noise_y = pixel_noise_y;
    sample_noisy.pixel_x_noisy = pixel_x_noisy;
    sample_noisy.pixel_y_noisy = pixel_y_noisy;
    sample_noisy.pixel_valid_after_noise = noisy_pixel_valid;
    sample_noisy.x_mm_original = x_mm_original;
    sample_noisy.y_mm_original = y_mm_original;
    sample_noisy.x_mm_noise = x_mm_noise;
    sample_noisy.y_mm_noise = y_mm_noise;
    sample_noisy.x_mm_noisy = x_mm_noisy;
    sample_noisy.y_mm_noisy = y_mm_noisy;
    sample_noisy.camera_vector_noisy = camera_vector_noisy;
    noisy_star_data{pose_index} = sample_noisy;

    valid_noisy_indices = find(noisy_pixel_valid);
    valid_noisy_star_count_per_pose(pose_index) = ...
        numel(valid_noisy_indices);

    %% 7.4 找出编号最小的两个非空选通视场
    nonempty_field_ids = unique( ...
        observed_field_id(valid_noisy_indices),'sorted');

    if numel(nonempty_field_ids) < 2
        two_star_candidate_results{pose_index} = ...
            make_empty_pose_result_two_star( ...
            pose_index,attitude_all_deg(pose_index,:), ...
            nonempty_field_ids);
        continue;
    end

    selected_fields = nonempty_field_ids(1:2);
    selected_field_id_per_pose(pose_index,:) = selected_fields(:)';

    % 不从每个视场中只挑一颗星，而是保留两个视场内的全部有效星点。
    stars_in_first_field = valid_noisy_indices( ...
        observed_field_id(valid_noisy_indices)==selected_fields(1));
    stars_in_second_field = valid_noisy_indices( ...
        observed_field_id(valid_noisy_indices)==selected_fields(2));

    %% 7.5 构造两个选通视场之间的全部观测星对
    [grid_first,grid_second] = ndgrid( ...
        stars_in_first_field,stars_in_second_field);

    observed_star_pairs = [grid_first(:),grid_second(:)];
    observed_pair_count = size(observed_star_pairs,1);
    observed_pair_count_per_pose(pose_index) = observed_pair_count;

    observed_pair_table = zeros(observed_pair_count,5);
    observed_pair_table(:,1:2) = observed_star_pairs;
    observed_pair_table(:,3) = selected_fields(1);
    observed_pair_table(:,4) = selected_fields(2);

    % 每种候选数据先按观测星对存入cell，最后一次性合并。
    pair_catalog_id_parts = cell(observed_pair_count,1);
    pair_catalog_angle_parts = cell(observed_pair_count,1);
    pair_observed_angle_parts = cell(observed_pair_count,1);
    pair_residual_parts = cell(observed_pair_count,1);
    pair_attitude_parts = cell(observed_pair_count,1);
    pair_rotation_parts = cell(observed_pair_count,1);
    pair_error_parts = cell(observed_pair_count,1);
    pair_error_angle_parts = cell(observed_pair_count,1);
    pair_true_flag_parts = cell(observed_pair_count,1);
    pair_observed_index_parts = cell(observed_pair_count,1);
    pair_observed_field_parts = cell(observed_pair_count,1);
    pair_number_parts = cell(observed_pair_count,1);

    %% 7.6 对每一组观测星对进行全球星表角距搜索
    for observed_pair_index = 1:observed_pair_count

        obs_index_1 = observed_star_pairs(observed_pair_index,1);
        obs_index_2 = observed_star_pairs(observed_pair_index,2);

        w1 = camera_vector_noisy(obs_index_1,:);
        w2 = camera_vector_noisy(obs_index_2,:);

        if any(~isfinite([w1,w2]))
            continue;
        end

        w1 = w1/norm(w1);
        w2 = w2/norm(w2);

        observed_angle_deg = acosd(max(-1,min(1,dot(w1,w2))));
        observed_pair_table(observed_pair_index,5) = observed_angle_deg;

        if observed_angle_deg < minimum_pair_separation_deg || ...
                observed_angle_deg > 180-minimum_pair_separation_deg
            continue;
        end

        % 只根据带噪观测Angular Distance搜索全球星表。
        % 此处不读取catalog_index_obs，避免将真实星点身份泄漏到识别过程。
        [catalog_pairs,catalog_pair_angles_deg] = ...
            search_catalog_pairs_by_angular_distance( ...
            observed_angle_deg,angular_distance_tolerance_deg, ...
            catalog_vectors,catalog_searcher,catalog_search_batch_size);

        if isempty(catalog_pairs)
            continue;
        end

        % 按角距残差从小到大排列，但保留全部落入门限的候选。
        angular_residual_deg = ...
            catalog_pair_angles_deg-observed_angle_deg;
        [~,candidate_order] = sort(abs(angular_residual_deg),'ascend');

        catalog_pairs = catalog_pairs(candidate_order,:);
        catalog_pair_angles_deg = ...
            catalog_pair_angles_deg(candidate_order);
        angular_residual_deg = angular_residual_deg(candidate_order);

        %% 7.7 对每一个星表双星匹配分别执行TRIAD定姿
        catalog_v1 = catalog_vectors(catalog_pairs(:,1),:);
        catalog_v2 = catalog_vectors(catalog_pairs(:,2),:);

        [candidate_rotation,candidate_attitude] = ...
            triad_candidate_attitudes_two_star( ...
            catalog_v1,catalog_v2,w1,w2);

        candidate_number = size(catalog_pairs,1);

        %% 7.8 计算每个候选姿态与真实姿态之间的误差
        true_attitude_deg = attitude_all_deg(pose_index,:);
        true_rotation = attitude_to_rotation_two_star( ...
            true_attitude_deg*pi/180);

        candidate_error_deg = zeros(candidate_number,3);
        candidate_error_deg(:,1) = wrap_angle_two_star( ...
            candidate_attitude(:,1)-true_attitude_deg(1));
        candidate_error_deg(:,2) = ...
            candidate_attitude(:,2)-true_attitude_deg(2);
        candidate_error_deg(:,3) = wrap_angle_two_star( ...
            candidate_attitude(:,3)-true_attitude_deg(3));

        trace_error = zeros(candidate_number,1);
        for matrix_row = 1:3
            for matrix_col = 1:3
                trace_error = trace_error + ...
                    reshape(candidate_rotation(matrix_row,matrix_col,:), ...
                    [],1)*true_rotation(matrix_row,matrix_col);
            end
        end

        candidate_error_angle_deg = acosd(max(-1,min(1, ...
            (trace_error-1)/2)));

        %% 7.9 真实星表索引只用于事后标记正确候选，不参与搜索
        true_catalog_pair = [ ...
            catalog_index_obs(obs_index_1), ...
            catalog_index_obs(obs_index_2)];

        true_pair_flag = all( ...
            catalog_pairs==repmat(true_catalog_pair,candidate_number,1),2);

        %% 7.10 暂存当前观测星对产生的全部候选结果
        pair_catalog_id_parts{observed_pair_index} = catalog_pairs;
        pair_catalog_angle_parts{observed_pair_index} = ...
            catalog_pair_angles_deg(:);
        pair_observed_angle_parts{observed_pair_index} = ...
            observed_angle_deg*ones(candidate_number,1);
        pair_residual_parts{observed_pair_index} = ...
            angular_residual_deg(:);
        pair_attitude_parts{observed_pair_index} = candidate_attitude;
        pair_rotation_parts{observed_pair_index} = candidate_rotation;
        pair_error_parts{observed_pair_index} = candidate_error_deg;
        pair_error_angle_parts{observed_pair_index} = ...
            candidate_error_angle_deg;
        pair_true_flag_parts{observed_pair_index} = true_pair_flag;
        pair_observed_index_parts{observed_pair_index} = ...
            repmat([obs_index_1,obs_index_2],candidate_number,1);
        pair_observed_field_parts{observed_pair_index} = ...
            repmat(selected_fields(:)',candidate_number,1);
        pair_number_parts{observed_pair_index} = ...
            observed_pair_index*ones(candidate_number,1);
    end

    %% 7.11 合并当前图像中所有观测星对产生的候选姿态
    candidate_catalog_pair = ...
        concatenate_candidate_rows(pair_catalog_id_parts,2);
    candidate_catalog_angle_deg = ...
        concatenate_candidate_rows(pair_catalog_angle_parts,1);
    candidate_observed_angle_deg = ...
        concatenate_candidate_rows(pair_observed_angle_parts,1);
    candidate_angular_distance_residual_deg = ...
        concatenate_candidate_rows(pair_residual_parts,1);
    candidate_attitude_deg = ...
        concatenate_candidate_rows(pair_attitude_parts,3);
    candidate_attitude_error_deg = ...
        concatenate_candidate_rows(pair_error_parts,3);
    candidate_attitude_error_angle_deg = ...
        concatenate_candidate_rows(pair_error_angle_parts,1);
    candidate_is_true_catalog_pair = ...
        concatenate_candidate_rows(pair_true_flag_parts,1);
    candidate_observed_star_data_index = ...
        concatenate_candidate_rows(pair_observed_index_parts,2);
    candidate_observed_field_id = ...
        concatenate_candidate_rows(pair_observed_field_parts,2);
    candidate_observed_pair_number = ...
        concatenate_candidate_rows(pair_number_parts,1);
    candidate_rotation_matrix = ...
        concatenate_candidate_rotations(pair_rotation_parts);

    candidate_count = size(candidate_catalog_pair,1);
    candidate_count_per_pose(pose_index) = candidate_count;
    true_candidate_count_per_pose(pose_index) = ...
        nnz(candidate_is_true_catalog_pair);

    %% 7.12 保存当前图像的完整候选结果
    pose_result = struct();

    pose_result.pose_index = pose_index;
    pose_result.true_attitude_deg = true_attitude_deg;
    pose_result.selected_field_id = selected_fields(:)';
    pose_result.stars_in_first_field = stars_in_first_field(:);
    pose_result.stars_in_second_field = stars_in_second_field(:);
    pose_result.observed_star_pair_table = observed_pair_table;
    pose_result.observed_pair_count = observed_pair_count;

    pose_result.candidate_count = candidate_count;
    pose_result.candidate_catalog_pair = candidate_catalog_pair;
    pose_result.candidate_observed_star_data_index = ...
        candidate_observed_star_data_index;
    pose_result.candidate_observed_field_id = candidate_observed_field_id;
    pose_result.candidate_observed_pair_number = ...
        candidate_observed_pair_number;

    pose_result.candidate_observed_angular_distance_deg = ...
        candidate_observed_angle_deg;
    pose_result.candidate_catalog_angular_distance_deg = ...
        candidate_catalog_angle_deg;
    pose_result.candidate_angular_distance_residual_deg = ...
        candidate_angular_distance_residual_deg;

    pose_result.candidate_attitude_deg = candidate_attitude_deg;
    pose_result.candidate_rotation_matrix = candidate_rotation_matrix;
    pose_result.candidate_attitude_error_deg = ...
        candidate_attitude_error_deg;
    pose_result.candidate_attitude_error_angle_deg = ...
        candidate_attitude_error_angle_deg;
    pose_result.candidate_is_true_catalog_pair = ...
        candidate_is_true_catalog_pair;

    two_star_candidate_results{pose_index} = pose_result;

    if mod(pose_index,10)==0 || pose_index==1 || pose_index==sample_count
        fprintf(['图像%4d/%4d：选通视场[%2d,%2d]，观测星对=%d，' ...
            '双星候选姿态=%d，真实星对候选=%d\n'], ...
            pose_index,sample_count, ...
            selected_fields(1),selected_fields(2), ...
            observed_pair_count,candidate_count, ...
            true_candidate_count_per_pose(pose_index));
    end
end

%% 8. 统计1000幅图像的候选姿态数量
total_candidate_count = sum(candidate_count_per_pose);
total_true_candidate_count = sum(true_candidate_count_per_pose);

fprintf('\n============================================================\n');
fprintf('双星角距候选匹配完成\n');
fprintf('处理图像数量           : %d\n',sample_count);
fprintf('有效带噪星点总数       : %d\n',sum(valid_noisy_star_count_per_pose));
fprintf('观测星对总数           : %d\n',sum(observed_pair_count_per_pose));
fprintf('全部双星候选姿态数量   : %d\n',total_candidate_count);
fprintf('真实星对命中候选数量   : %d\n',total_true_candidate_count);
fprintf('每幅图像平均候选数量   : %.3f\n',mean(candidate_count_per_pose));
fprintf('候选数量最大值         : %d\n',max(candidate_count_per_pose));
fprintf('候选数量最小值         : %d\n',min(candidate_count_per_pose));
fprintf('============================================================\n');

%% 9. 将1000幅图像的全部候选姿态保存到同一个MAT文件
if exist(output_mat_file,'file') == 2
    error(['结果文件已经存在，为避免覆盖已有数据，程序停止保存：\n%s\n' ...
        '如需重新生成，请修改output_mat_file为新的文件名。'], ...
        output_mat_file);
end

save(output_mat_file, ...
    'two_star_candidate_results', ...
    'noisy_star_data', ...
    'attitude_all_deg', ...
    'star_data_parameters', ...
    'candidate_settings', ...
    'candidate_count_per_pose', ...
    'true_candidate_count_per_pose', ...
    'observed_pair_count_per_pose', ...
    'selected_field_id_per_pose', ...
    'valid_noisy_star_count_per_pose', ...
    'total_candidate_count', ...
    'total_true_candidate_count', ...
    '-v7.3');

fprintf('\n全部候选姿态已保存至：\n%s\n',output_mat_file);
fprintf('读取第k幅图像的全部候选姿态：\n');
fprintf('S = load(''GET_atti_in_2_star_candidates.mat'');\n');
fprintf('S.two_star_candidate_results{k}.candidate_attitude_deg\n');
fprintf('本程序没有筛选唯一最优姿态，所有角距门限内候选均已保留。\n');

%% ========================================================================
% 局部函数
%% ========================================================================

function file_path = locate_file_two_star(file_name,root_dir)
% 在程序目录、当前目录及其子目录中查找文件。
search_roots = unique({root_dir,pwd},'stable');

for root_index = 1:numel(search_roots)
    root_now = search_roots{root_index};

    direct_path = fullfile(root_now,file_name);
    if exist(direct_path,'file') == 2
        file_path = direct_path;
        return;
    end

    recursive_files = dir(fullfile(root_now,'**',file_name));
    if ~isempty(recursive_files)
        file_path = fullfile(recursive_files(1).folder, ...
            recursive_files(1).name);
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

function X = normalize_rows_two_star(X)
% 将每行三维方向矢量归一化。
X = double(X);
row_norm = sqrt(sum(X.^2,2));

if any(~isfinite(row_norm)) || any(row_norm < eps)
    error('存在零方向矢量或非有限方向矢量。');
end

X = X./row_norm;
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

function [catalog_pairs,pair_angles_deg] = ...
    search_catalog_pairs_by_angular_distance( ...
    observed_angle_deg,tolerance_deg,catalog_vectors,catalog_searcher,batch_size)
% 搜索全球星表中与观测Angular Distance相差不超过tolerance_deg的所有有序星对。
%
% 对每一颗星表星作为观测星1的候选锚星，KD-tree查询观测角距上界球冠内
% 的星点，再用精确球面Angular Distance进行上下界环带筛选。
% 有序匹配(catalog1,catalog2)与(catalog2,catalog1)分别保留，因为它们
% 对应观测星对的两种不同身份分配，可能产生不同的姿态候选。
%
% 不使用星等门限，也不使用观测星的真实catalog_index，不对候选数量截断。

catalog_count = size(catalog_vectors,1);
lower_angle_deg = max(0,observed_angle_deg-tolerance_deg);
upper_angle_deg = min(180,observed_angle_deg+tolerance_deg);

% 球面角半径转换为三维单位球上的欧氏弦长半径。
query_radius = 2*sind(upper_angle_deg/2)+1e-12;

batch_count = ceil(catalog_count/batch_size);
batch_pair_parts = cell(batch_count,1);
batch_angle_parts = cell(batch_count,1);

for batch_index = 1:batch_count

    batch_start = (batch_index-1)*batch_size+1;
    batch_end = min(batch_index*batch_size,catalog_count);
    anchor_ids = (batch_start:batch_end)';

    neighbor_cells = rangesearch( ...
        catalog_searcher,catalog_vectors(anchor_ids,:),query_radius);

    local_pair_parts = cell(numel(anchor_ids),1);
    local_angle_parts = cell(numel(anchor_ids),1);

    for local_index = 1:numel(anchor_ids)

        catalog_id_1 = anchor_ids(local_index);
        neighbor_ids = neighbor_cells{local_index}(:);

        % 双矢量必须由两颗不同的星构成。
        neighbor_ids(neighbor_ids==catalog_id_1) = [];

        if isempty(neighbor_ids)
            continue;
        end

        cosine_values = catalog_vectors(neighbor_ids,:)* ...
            catalog_vectors(catalog_id_1,:)';
        angle_values_deg = acosd(max(-1,min(1,cosine_values)));

        in_angular_ring = ...
            angle_values_deg >= lower_angle_deg-1e-12 & ...
            angle_values_deg <= upper_angle_deg+1e-12;

        if any(in_angular_ring)
            selected_neighbor_ids = neighbor_ids(in_angular_ring);
            selected_angles = angle_values_deg(in_angular_ring);

            local_pair_parts{local_index} = [ ...
                repmat(catalog_id_1,numel(selected_neighbor_ids),1), ...
                selected_neighbor_ids];
            local_angle_parts{local_index} = selected_angles(:);
        end
    end

    batch_pair_parts{batch_index} = ...
        concatenate_candidate_rows(local_pair_parts,2);
    batch_angle_parts{batch_index} = ...
        concatenate_candidate_rows(local_angle_parts,1);
end

catalog_pairs = concatenate_candidate_rows(batch_pair_parts,2);
pair_angles_deg = concatenate_candidate_rows(batch_angle_parts,1);
end

function [rotation_all,attitude_all_deg] = ...
    triad_candidate_attitudes_two_star(catalog_v1,catalog_v2,observed_w1,observed_w2)
% 对一组有序星表双星匹配，向量化执行TRIAD双矢量定姿。
% catalog_v1和catalog_v2均为N×3；observed_w1、observed_w2为同一观测星对。
% 返回R满足w=R*v，即星表/惯性坐标系到相机坐标系的旋转矩阵。

candidate_count = size(catalog_v1,1);

t1 = normalize_rows_two_star(catalog_v1);
v2 = normalize_rows_two_star(catalog_v2);

t2_raw = v2-sum(v2.*t1,2).*t1;
t2_norm = sqrt(sum(t2_raw.^2,2));
if any(t2_norm<1e-10)
    error('角距筛选后仍出现近共线的星表双矢量。');
end
t2 = t2_raw./t2_norm;
t3 = cross(t1,t2,2);

b1 = repmat(observed_w1(:)',candidate_count,1);
w2 = repmat(observed_w2(:)',candidate_count,1);
b2_raw = w2-sum(w2.*b1,2).*b1;
b2_norm = sqrt(sum(b2_raw.^2,2));

if any(b2_norm<1e-10)
    error('观测双矢量近似共线，无法构造TRIAD正交基。');
end

b2 = b2_raw./b2_norm;
b3 = cross(b1,b2,2);

% R=B*T'，逐元素向量化构造3×3×N候选旋转矩阵。
rotation_all = zeros(3,3,candidate_count);
for row_index = 1:3
    for col_index = 1:3
        rotation_all(row_index,col_index,:) = reshape( ...
            b1(:,row_index).*t1(:,col_index)+ ...
            b2(:,row_index).*t2(:,col_index)+ ...
            b3(:,row_index).*t3(:,col_index), ...
            1,1,candidate_count);
    end
end

% 从旋转矩阵提取[RA,Dec,Roll]，角度单位为deg。
boresight = reshape(rotation_all(3,:,:),3,candidate_count)';
camera_x = reshape(rotation_all(1,:,:),3,candidate_count)';

ra = atan2(boresight(:,2),boresight(:,1));
dec = asin(max(-1,min(1,boresight(:,3))));

east = [-sin(ra),cos(ra),zeros(candidate_count,1)];
north = [-sin(dec).*cos(ra), ...
         -sin(dec).*sin(ra), ...
          cos(dec)];

roll = atan2(sum(camera_x.*north,2),sum(camera_x.*east,2));

attitude_all_deg = [ ...
    mod(ra*180/pi,360), ...
    dec*180/pi, ...
    mod(roll*180/pi,360)];
end

function R = attitude_to_rotation_two_star(attitude_rad)
% 与Get_star_data_in_H4.m中的姿态矩阵定义完全一致。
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

function angle_deg = wrap_angle_two_star(angle_deg)
% 将周期角差映射到[-180,180)。
angle_deg = mod(angle_deg+180,360)-180;
end

function output = concatenate_candidate_rows(parts,column_count)
% 合并候选结果cell，空结果统一返回0×column_count矩阵。
if isempty(parts)
    output = zeros(0,column_count);
    return;
end

nonempty = ~cellfun(@isempty,parts);
if ~any(nonempty)
    output = zeros(0,column_count);
else
    output = vertcat(parts{nonempty});
end
end

function output = concatenate_candidate_rotations(parts)
% 合并3×3×N候选旋转矩阵。
output = zeros(3,3,0);
for k = 1:numel(parts)
    if ~isempty(parts{k})
        output = cat(3,output,parts{k});
    end
end
end

function pose_result = make_empty_pose_result_two_star( ...
    pose_index,true_attitude_deg,nonempty_field_ids)
% 当前图像不足两个非空视场时，仍保留该图像的结果记录。
pose_result = struct();
pose_result.pose_index = pose_index;
pose_result.true_attitude_deg = true_attitude_deg;
pose_result.selected_field_id = nonempty_field_ids(:)';
pose_result.stars_in_first_field = zeros(0,1);
pose_result.stars_in_second_field = zeros(0,1);
pose_result.observed_star_pair_table = zeros(0,5);
pose_result.observed_pair_count = 0;
pose_result.candidate_count = 0;
pose_result.candidate_catalog_pair = zeros(0,2);
pose_result.candidate_observed_star_data_index = zeros(0,2);
pose_result.candidate_observed_field_id = zeros(0,2);
pose_result.candidate_observed_pair_number = zeros(0,1);
pose_result.candidate_observed_angular_distance_deg = zeros(0,1);
pose_result.candidate_catalog_angular_distance_deg = zeros(0,1);
pose_result.candidate_angular_distance_residual_deg = zeros(0,1);
pose_result.candidate_attitude_deg = zeros(0,3);
pose_result.candidate_rotation_matrix = zeros(3,3,0);
pose_result.candidate_attitude_error_deg = zeros(0,3);
pose_result.candidate_attitude_error_angle_deg = zeros(0,1);
pose_result.candidate_is_true_catalog_pair = false(0,1);
end
