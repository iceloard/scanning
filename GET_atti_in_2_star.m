clc;
close all;

%% GET_atti_in_2_star
% =========================================================================
% 使用Star_data_H4_1205.mat中每组姿态的两颗星点进行双矢量定姿。
%
% 本程序不调用PyramidADSS，不进行星图识别。
% 每颗观测星的catalog_index直接用于读取其对应的2MASS天球参考矢量，
% 因此本程序考察的是：已知两颗星身份时，双矢量定姿对质心定位误差
% 的敏感程度。
%
% 处理流程：
%   1. 读取Star_data_H4_1205.mat中的星点、姿态及成像参数；
%   2. 对所有有效星点的pixel_x、pixel_y施加独立高斯定位误差；
%      默认每个坐标轴的标准差sigma_pixel=0.5 pixel；
%   3. 根据微视场局部成像几何，将带噪像素坐标反算到前端一次像面，
%      得到与像素误差对应的x_mm_noisy、y_mm_noisy；
%   4. 按field_id从小到大排序，选取编号最小的两个不同选通视场；
%      若某视场内有多颗星，则选取其中星等数值最小（最亮）的一颗；
%   5. 利用这两颗星的天球参考矢量和带噪相机矢量，采用TRIAD双矢量法
%      求取姿态矩阵及RA、Dec、Roll；
%   6. 对全部姿态重复上述操作，记录每组姿态的候选定姿结果；
%   7. 与真实姿态比较，计算三轴误差及整体姿态误差角。
%
% 坐标转换说明：
%   后端像素坐标属于每个微视场各自的局部成像面；
%   x_mm、y_mm属于前端统一像面，二者不能直接用pixel_size相乘转换。
%   本程序先根据微视场局部坐标系和后端焦距，将像素坐标还原为相机
%   方向矢量，再通过前端焦距投影到统一的一次像面。
%
% 注意：
%   - 0.5 pixel表示pixel_x和pixel_y各自的1-sigma标准差；
%   - mm坐标误差由同一组像素噪声经光学几何换算得到，不再独立叠加
%     第二组随机误差，避免重复施加定位误差；
%   - 本程序使用catalog_index取得已知星点的参考矢量，不使用真实姿态
%     参与定姿；真实姿态仅用于事后精度评价；
%   - 结果保留在工作区变量two_star_result_1209中，不自动保存文件。
% =========================================================================

%% 1. 文件及仿真参数
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir)
    root_dir = pwd;
end
addpath(root_dir,'-begin');

star_data_file_name = 'Star_data_H4_1205.mat';
catalog_file_name = '2Mass_uniform_H4_IN10_20260706.mat';

% 星点定位误差：每个像素坐标轴的高斯标准差
sigma_pixel = 0.5;

% 固定随机数种子，便于重复比较；如需每次随机变化可改为rng('shuffle')
random_seed = 1209;

% 双矢量夹角过小时，TRIAD构造的正交基将严重病态
minimum_pair_separation_deg = 0.05;

% 误差曲线显示单位
plot_error_unit = 'arcsec';

%% 2. 读取星点数据及真实姿态
star_data_file = locate_file_two_star_1209( ...
    star_data_file_name,root_dir);
data_struct = load(star_data_file);

required_variables = {'star_data','attitude_all_deg'};
for k = 1:numel(required_variables)
    if ~isfield(data_struct,required_variables{k})
        error('%s中缺少变量%s。', ...
            star_data_file_name,required_variables{k});
    end
end

star_data = data_struct.star_data;
attitude_all_deg = double(data_struct.attitude_all_deg);

if ~iscell(star_data)
    error('star_data必须为cell数组，每个单元对应一组姿态。');
end

sample_count = min(numel(star_data),size(attitude_all_deg,1));
if sample_count < 1
    error('Star_data_H4_1205.mat中没有可用姿态样本。');
end

%% 3. 读取生成星点时使用的成像参数
% 默认值与Get_star_data_in_H4.m一致；若MAT文件包含参数结构，则优先读取。
grid_size = 7;
field_pitch_mm = 4.0;
front_focal_length_mm = 300.83;
system_focal_length_mm = 1489.0;
detector_pixel_size_um = 20.0;
detector_width_px = 640;
detector_height_px = 512;
detector_center_px = [320,256];

if isfield(data_struct,'star_data_parameters')
    p = data_struct.star_data_parameters;

    if isfield(p,'grid_size'), grid_size = p.grid_size; end
    if isfield(p,'field_pitch_mm'), field_pitch_mm = p.field_pitch_mm; end
    if isfield(p,'front_focal_length_mm')
        front_focal_length_mm = p.front_focal_length_mm;
    end
    if isfield(p,'system_focal_length_mm')
        system_focal_length_mm = p.system_focal_length_mm;
    end
    if isfield(p,'detector_pixel_size_um')
        detector_pixel_size_um = p.detector_pixel_size_um;
    end
    if isfield(p,'detector_width_px')
        detector_width_px = p.detector_width_px;
    end
    if isfield(p,'detector_height_px')
        detector_height_px = p.detector_height_px;
    end
    if isfield(p,'detector_center_px')
        detector_center_px = double(p.detector_center_px(:)');
    end
end

pixel_size_mm = detector_pixel_size_um*1e-3;

if grid_size ~= 7
    error('当前程序按7×7共49个选通视场建立几何模型。');
end
if numel(detector_center_px) ~= 2
    error('detector_center_px必须为[x_center,y_center]。');
end
if front_focal_length_mm <= 0 || system_focal_length_mm <= 0 || ...
        pixel_size_mm <= 0 || field_pitch_mm <= 0
    error('焦距、像元尺寸和视场间距必须为正数。');
end

%% 4. 读取2MASS H4星表
catalog_file = locate_file_two_star_1209(catalog_file_name,root_dir);
catalog_struct = load(catalog_file,'twoMASS_list');

if ~isfield(catalog_struct,'twoMASS_list')
    error('%s中不存在twoMASS_list变量。',catalog_file_name);
end

twoMASS_list_raw = double(catalog_struct.twoMASS_list);
if size(twoMASS_list_raw,2) < 4
    error('twoMASS_list至少需要4列：[星等,wx,wy,wz]。');
end

% 与Get_star_data_in_H4.m保持相同的有效星表行筛选顺序。
valid_catalog_row = all(isfinite(twoMASS_list_raw(:,1:4)),2);
twoMASS_list = twoMASS_list_raw(valid_catalog_row,1:4);
catalog_mag = twoMASS_list(:,1);
catalog_vector = normalize_rows_two_star_1209(twoMASS_list(:,2:4));
catalog_count = size(catalog_vector,1);

fprintf('\n============================================================\n');
fprintf('GET_atti_in_2_star：双矢量TRIAD姿态精度测试\n');
fprintf('姿态样本数量           : %d\n',sample_count);
fprintf('全球H4星表有效星数     : %d\n',catalog_count);
fprintf('像素定位误差标准差     : %.3f pixel/axis\n',sigma_pixel);
fprintf('前端焦距               : %.3f mm\n',front_focal_length_mm);
fprintf('后端焦距               : %.3f mm\n',system_focal_length_mm);
fprintf('像元尺寸               : %.3f um\n',detector_pixel_size_um);
fprintf('============================================================\n');

%% 5. 初始化结果数组
attitude_candidate_deg = nan(sample_count,3);
attitude_noiseless_deg = nan(sample_count,3);

attitude_error_deg = nan(sample_count,3);
attitude_error_arcsec = nan(sample_count,3);
attitude_error_angle_deg = nan(sample_count,1);
noiseless_error_angle_deg = nan(sample_count,1);

selected_field_id = nan(sample_count,2);
selected_star_data_index = nan(sample_count,2);
selected_catalog_index = nan(sample_count,2);
selected_magnitude = nan(sample_count,2);

selected_pixel_original = nan(sample_count,2,2);
selected_pixel_noisy = nan(sample_count,2,2);
selected_mm_original = nan(sample_count,2,2);
selected_mm_noisy = nan(sample_count,2,2);

catalog_vector_pair = nan(sample_count,2,3);
camera_vector_pair_noiseless = nan(sample_count,2,3);
camera_vector_pair_noisy = nan(sample_count,2,3);

catalog_pair_separation_deg = nan(sample_count,1);
measured_pair_separation_deg = nan(sample_count,1);
pair_separation_change_deg = nan(sample_count,1);

pixel_to_mm_consistency_rms = nan(sample_count,1);
pixel_noise_realized_rms = nan(sample_count,1);
mm_noise_realized_rms = nan(sample_count,1);

rotation_candidate_catalog_to_camera = cell(sample_count,1);
rotation_noiseless_catalog_to_camera = cell(sample_count,1);
star_data_noisy = cell(sample_count,1);

attitude_solution_valid = false(sample_count,1);
invalid_reason = strings(sample_count,1);

%% 6. 对每组星点施加像素定位误差并进行双矢量定姿
rng(random_seed,'twister');

fprintf('\n开始施加定位误差并进行双矢量定姿...\n');

for sample_index = 1:sample_count

    sample_now = star_data{sample_index};

    required_fields = { ...
        'catalog_index','magnitude','x_mm','y_mm', ...
        'field_id','pixel_x','pixel_y','pixel_valid'};

    for field_index = 1:numel(required_fields)
        if ~isfield(sample_now,required_fields{field_index})
            error('第%d组star_data缺少字段%s。', ...
                sample_index,required_fields{field_index});
        end
    end

    catalog_index_all = double(sample_now.catalog_index(:));
    magnitude_all = double(sample_now.magnitude(:));
    x_mm_all = double(sample_now.x_mm(:));
    y_mm_all = double(sample_now.y_mm(:));
    field_id_all = double(sample_now.field_id(:));
    pixel_x_all = double(sample_now.pixel_x(:));
    pixel_y_all = double(sample_now.pixel_y(:));
    pixel_valid_all = logical(sample_now.pixel_valid(:));

    observation_count = numel(field_id_all);
    if any([numel(catalog_index_all),numel(magnitude_all), ...
            numel(x_mm_all),numel(y_mm_all), ...
            numel(pixel_x_all),numel(pixel_y_all), ...
            numel(pixel_valid_all)] ~= observation_count)
        error('第%d组star_data中的星点字段长度不一致。',sample_index);
    end

    original_valid = pixel_valid_all & ...
        isfinite(catalog_index_all) & ...
        isfinite(magnitude_all) & ...
        isfinite(x_mm_all) & isfinite(y_mm_all) & ...
        isfinite(pixel_x_all) & isfinite(pixel_y_all) & ...
        field_id_all >= 1 & field_id_all <= grid_size^2 & ...
        abs(field_id_all-round(field_id_all)) < 1e-9;

    % 初始化带噪坐标；原始字段不被覆盖。
    pixel_noise_x = nan(observation_count,1);
    pixel_noise_y = nan(observation_count,1);
    pixel_x_noisy = pixel_x_all;
    pixel_y_noisy = pixel_y_all;

    valid_count = nnz(original_valid);
    if valid_count < 2
        invalid_reason(sample_index) = "有效像素星点不足2颗";
        star_data_noisy{sample_index} = sample_now;
        continue;
    end

    % 对每颗有效星的x、y像素坐标分别施加独立高斯噪声。
    pixel_noise_x(original_valid) = ...
        sigma_pixel*randn(valid_count,1);
    pixel_noise_y(original_valid) = ...
        sigma_pixel*randn(valid_count,1);

    pixel_x_noisy(original_valid) = ...
        pixel_x_all(original_valid)+pixel_noise_x(original_valid);
    pixel_y_noisy(original_valid) = ...
        pixel_y_all(original_valid)+pixel_noise_y(original_valid);

    % 噪声后仍落在640×512探测器范围内的星点才参与双矢量选星。
    noisy_pixel_valid = original_valid & ...
        pixel_x_noisy >= 1 & pixel_x_noisy <= detector_width_px & ...
        pixel_y_noisy >= 1 & pixel_y_noisy <= detector_height_px;

    %% 6.1 将原始像素坐标和带噪像素坐标分别反算到前端一次像面
    [x_mm_from_pixel,y_mm_from_pixel] = pixel_to_front_focal_plane_two_star( ...
        pixel_x_all,pixel_y_all,field_id_all,original_valid, ...
        grid_size,field_pitch_mm,front_focal_length_mm, ...
        system_focal_length_mm,pixel_size_mm,detector_center_px);

    [x_mm_from_noisy_pixel,y_mm_from_noisy_pixel] = ...
        pixel_to_front_focal_plane_two_star( ...
        pixel_x_noisy,pixel_y_noisy,field_id_all,original_valid, ...
        grid_size,field_pitch_mm,front_focal_length_mm, ...
        system_focal_length_mm,pixel_size_mm,detector_center_px);

    % 先由像素噪声计算其在前端像面的等效位移，再叠加到原始mm坐标。
    % 这样pixel和mm坐标对应同一组质心定位误差，不会重复施加噪声。
    x_mm_noise = x_mm_from_noisy_pixel-x_mm_from_pixel;
    y_mm_noise = y_mm_from_noisy_pixel-y_mm_from_pixel;

    x_mm_noisy = x_mm_all;
    y_mm_noisy = y_mm_all;
    x_mm_noisy(original_valid) = ...
        x_mm_all(original_valid)+x_mm_noise(original_valid);
    y_mm_noisy(original_valid) = ...
        y_mm_all(original_valid)+y_mm_noise(original_valid);

    consistency_now = hypot( ...
        x_mm_from_pixel(original_valid)-x_mm_all(original_valid), ...
        y_mm_from_pixel(original_valid)-y_mm_all(original_valid));
    pixel_to_mm_consistency_rms(sample_index) = ...
        sqrt(mean(consistency_now.^2));

    pixel_noise_now = [pixel_noise_x(original_valid); ...
                       pixel_noise_y(original_valid)];
    pixel_noise_realized_rms(sample_index) = ...
        sqrt(mean(pixel_noise_now.^2));

    mm_noise_now = [x_mm_noise(original_valid); ...
                    y_mm_noise(original_valid)];
    mm_noise_realized_rms(sample_index) = ...
        sqrt(mean(mm_noise_now.^2));

    %% 6.2 保存该组姿态的全部带噪星点数据
    sample_noisy = sample_now;
    sample_noisy.pixel_x_original = pixel_x_all;
    sample_noisy.pixel_y_original = pixel_y_all;
    sample_noisy.pixel_noise_x = pixel_noise_x;
    sample_noisy.pixel_noise_y = pixel_noise_y;
    sample_noisy.pixel_x_noisy = pixel_x_noisy;
    sample_noisy.pixel_y_noisy = pixel_y_noisy;
    sample_noisy.pixel_valid_after_noise = noisy_pixel_valid;
    sample_noisy.x_mm_original = x_mm_all;
    sample_noisy.y_mm_original = y_mm_all;
    sample_noisy.x_mm_noise = x_mm_noise;
    sample_noisy.y_mm_noise = y_mm_noise;
    sample_noisy.x_mm_noisy = x_mm_noisy;
    sample_noisy.y_mm_noisy = y_mm_noisy;

    %% 6.3 按视场编号排序，选取编号最小的两个不同视场
    valid_observation_index = find(noisy_pixel_valid);
    available_field_id = unique( ...
        field_id_all(valid_observation_index),'sorted');

    if numel(available_field_id) < 2
        invalid_reason(sample_index) = "噪声后有效星点未覆盖两个不同视场";
        star_data_noisy{sample_index} = sample_noisy;
        continue;
    end

    chosen_fields = available_field_id(1:2);
    chosen_star_index = zeros(2,1);

    for field_index = 1:2
        candidates_in_field = valid_observation_index( ...
            field_id_all(valid_observation_index) == chosen_fields(field_index));

        % 若同一视场内存在多颗星，选取星等数值最小的最亮星。
        [~,brightest_index] = min(magnitude_all(candidates_in_field));
        chosen_star_index(field_index) = ...
            candidates_in_field(brightest_index);
    end

    selected_field_id(sample_index,:) = chosen_fields(:)';
    selected_star_data_index(sample_index,:) = chosen_star_index(:)';
    selected_catalog_index(sample_index,:) = ...
        catalog_index_all(chosen_star_index)';
    selected_magnitude(sample_index,:) = ...
        magnitude_all(chosen_star_index)';

    selected_pixel_original(sample_index,:,:) = reshape( ...
        [pixel_x_all(chosen_star_index),pixel_y_all(chosen_star_index)], ...
        [1,2,2]);
    selected_pixel_noisy(sample_index,:,:) = reshape( ...
        [pixel_x_noisy(chosen_star_index),pixel_y_noisy(chosen_star_index)], ...
        [1,2,2]);
    selected_mm_original(sample_index,:,:) = reshape( ...
        [x_mm_all(chosen_star_index),y_mm_all(chosen_star_index)], ...
        [1,2,2]);
    selected_mm_noisy(sample_index,:,:) = reshape( ...
        [x_mm_noisy(chosen_star_index),y_mm_noisy(chosen_star_index)], ...
        [1,2,2]);

    sample_noisy.selected_field_id = chosen_fields(:)';
    sample_noisy.selected_star_data_index = chosen_star_index(:)';
    sample_noisy.selected_catalog_index = ...
        catalog_index_all(chosen_star_index)';
    star_data_noisy{sample_index} = sample_noisy;

    %% 6.4 通过catalog_index读取两颗星的天球参考方向矢量
    pair_catalog_index = catalog_index_all(chosen_star_index);

    if any(pair_catalog_index < 1) || ...
            any(pair_catalog_index > catalog_count) || ...
            any(abs(pair_catalog_index-round(pair_catalog_index)) > 1e-9)
        invalid_reason(sample_index) = "catalog_index超出有效H4星表范围";
        continue;
    end

    vv_pair = catalog_vector(pair_catalog_index,:);
    vv_pair = normalize_rows_two_star_1209(vv_pair);

    % 原始相机方向矢量（无定位误差），用于无噪声基准检查。
    ww_pair_original = normalize_rows_two_star_1209([ ...
        -x_mm_all(chosen_star_index)/front_focal_length_mm, ...
         y_mm_all(chosen_star_index)/front_focal_length_mm, ...
         ones(2,1)]);

    % 带噪mm坐标转换得到的相机方向矢量。
    ww_pair_noisy = normalize_rows_two_star_1209([ ...
        -x_mm_noisy(chosen_star_index)/front_focal_length_mm, ...
         y_mm_noisy(chosen_star_index)/front_focal_length_mm, ...
         ones(2,1)]);

    catalog_vector_pair(sample_index,:,:) = reshape(vv_pair,[1,2,3]);
    camera_vector_pair_noiseless(sample_index,:,:) = ...
        reshape(ww_pair_original,[1,2,3]);
    camera_vector_pair_noisy(sample_index,:,:) = ...
        reshape(ww_pair_noisy,[1,2,3]);

    %% 6.5 计算两颗星的夹角，检查双矢量几何条件
    catalog_separation = acosd(max(-1,min(1, ...
        dot(vv_pair(1,:),vv_pair(2,:)))));
    measured_separation = acosd(max(-1,min(1, ...
        dot(ww_pair_noisy(1,:),ww_pair_noisy(2,:)))));

    catalog_pair_separation_deg(sample_index) = catalog_separation;
    measured_pair_separation_deg(sample_index) = measured_separation;
    pair_separation_change_deg(sample_index) = ...
        measured_separation-catalog_separation;

    if catalog_separation < minimum_pair_separation_deg || ...
            measured_separation < minimum_pair_separation_deg
        invalid_reason(sample_index) = "双矢量夹角过小，姿态解算病态";
        continue;
    end

    %% 6.6 双矢量TRIAD定姿：无噪声基准与带噪候选姿态
    try
        R_noiseless = two_vector_triad_1209( ...
            vv_pair(1,:),vv_pair(2,:), ...
            ww_pair_original(1,:),ww_pair_original(2,:));

        R_candidate = two_vector_triad_1209( ...
            vv_pair(1,:),vv_pair(2,:), ...
            ww_pair_noisy(1,:),ww_pair_noisy(2,:));
    catch ME
        invalid_reason(sample_index) = string(ME.message);
        continue;
    end

    rotation_noiseless_catalog_to_camera{sample_index} = R_noiseless;
    rotation_candidate_catalog_to_camera{sample_index} = R_candidate;

    attitude_noiseless_deg(sample_index,:) = ...
        rotation_to_attitude_two_star_1209(R_noiseless);
    attitude_candidate_deg(sample_index,:) = ...
        rotation_to_attitude_two_star_1209(R_candidate);

    %% 6.7 与真实姿态比较
    true_attitude_deg = attitude_all_deg(sample_index,:);
    R_true = attitude_to_rotation_two_star_1209( ...
        true_attitude_deg*pi/180);

    % RA和Roll为周期角，误差映射到[-180,180)。
    attitude_error_deg(sample_index,1) = ...
        wrap_angle_two_star_1209( ...
        attitude_candidate_deg(sample_index,1)-true_attitude_deg(1));
    attitude_error_deg(sample_index,2) = ...
        attitude_candidate_deg(sample_index,2)-true_attitude_deg(2);
    attitude_error_deg(sample_index,3) = ...
        wrap_angle_two_star_1209( ...
        attitude_candidate_deg(sample_index,3)-true_attitude_deg(3));

    attitude_error_arcsec(sample_index,:) = ...
        attitude_error_deg(sample_index,:)*3600;

    attitude_error_angle_deg(sample_index) = ...
        rotation_error_angle_two_star_1209(R_candidate,R_true);
    noiseless_error_angle_deg(sample_index) = ...
        rotation_error_angle_two_star_1209(R_noiseless,R_true);

    attitude_solution_valid(sample_index) = true;

    if mod(sample_index,50) == 0 || ...
            sample_index == 1 || sample_index == sample_count
        fprintf(['样本%4d/%4d：视场[%2d,%2d]，星表索引[%d,%d]，' ...
            '两星夹角=%.5f deg，整体姿态误差=%.5f arcsec\n'], ...
            sample_index,sample_count, ...
            chosen_fields(1),chosen_fields(2), ...
            pair_catalog_index(1),pair_catalog_index(2), ...
            catalog_separation, ...
            attitude_error_angle_deg(sample_index)*3600);
    end
end

%% 7. 统计双矢量定姿精度
valid_solution_index = find(attitude_solution_valid);
valid_solution_count = numel(valid_solution_index);
success_rate = 100*valid_solution_count/sample_count;

fprintf('\n============================================================\n');
fprintf('双矢量TRIAD定姿统计\n');
fprintf('总姿态样本数量         : %d\n',sample_count);
fprintf('成功定姿样本数量       : %d\n',valid_solution_count);
fprintf('有效定姿比例           : %.3f %%\n',success_rate);
fprintf('像素定位误差设定       : %.3f pixel/axis (1-sigma)\n',sigma_pixel);

if valid_solution_count > 0
    angle_names = {'RA','Dec','Roll'};

    for angle_index = 1:3
        error_now = attitude_error_deg(valid_solution_index,angle_index);
        rmse_now = sqrt(mean(error_now.^2));
        mean_abs_now = mean(abs(error_now));
        max_abs_now = max(abs(error_now));

        fprintf(['%-5s：RMSE=%12.6f arcsec，' ...
            'MeanAbs=%12.6f arcsec，MaxAbs=%12.6f arcsec\n'], ...
            angle_names{angle_index}, ...
            rmse_now*3600,mean_abs_now*3600,max_abs_now*3600);
    end

    overall_rmse_arcsec = sqrt(mean( ...
        attitude_error_angle_deg(valid_solution_index).^2))*3600;
    noiseless_rmse_arcsec = sqrt(mean( ...
        noiseless_error_angle_deg(valid_solution_index).^2))*3600;

    fprintf('整体姿态误差角RMSE     : %.6f arcsec\n',overall_rmse_arcsec);
    fprintf('无噪声基准误差角RMSE   : %.6g arcsec\n',noiseless_rmse_arcsec);
    fprintf('两星夹角平均值         : %.6f deg\n', ...
        mean(catalog_pair_separation_deg(valid_solution_index)));
    fprintf('两星夹角变化RMS        : %.6f deg\n', ...
        sqrt(mean(pair_separation_change_deg(valid_solution_index).^2)));
    fprintf('像素到mm坐标一致性RMS  : %.9g mm\n', ...
        sqrt(mean(pixel_to_mm_consistency_rms(valid_solution_index).^2)));
end

fprintf('============================================================\n');

%% 8. 绘制三轴姿态误差曲线
figure( ...
    'Name','Two-vector TRIAD attitude errors', ...
    'NumberTitle','off', ...
    'Color','w', ...
    'Position',[120,80,1150,850]);

angle_names = {'RA误差','Dec误差','Roll误差'};

for angle_index = 1:3
    subplot(3,1,angle_index);

    if strcmpi(plot_error_unit,'arcsec')
        curve_data = attitude_error_arcsec(:,angle_index);
        y_label_text = '姿态误差 / arcsec';
    else
        curve_data = attitude_error_deg(:,angle_index);
        y_label_text = '姿态误差 / deg';
    end

    plot(1:sample_count,curve_data, ...
        'b-','LineWidth',0.9);
    hold on;
    plot([1,max(sample_count,2)],[0,0], ...
        'k--','LineWidth',0.8);

    if valid_solution_count > 0
        valid_curve = curve_data(valid_solution_index);
        rmse_curve = sqrt(mean(valid_curve.^2));
        title(sprintf('%s（RMSE = %.6g %s）', ...
            angle_names{angle_index},rmse_curve,plot_error_unit), ...
            'FontWeight','bold','Interpreter','none');
    else
        title(angle_names{angle_index},'FontWeight','bold');
    end

    xlabel('姿态样本编号');
    ylabel(y_label_text);
    xlim([1,max(sample_count,2)]);
    grid on;
    box on;
    hold off;
end

%% 9. 绘制整体姿态误差角
figure( ...
    'Name','Two-vector TRIAD overall attitude error', ...
    'NumberTitle','off', ...
    'Color','w', ...
    'Position',[180,130,1050,420]);

plot(1:sample_count,attitude_error_angle_deg*3600, ...
    'r-','LineWidth',0.9);
hold on;
plot([1,max(sample_count,2)],[0,0],'k--','LineWidth',0.8);
xlabel('姿态样本编号');
ylabel('整体姿态误差角 / arcsec');
title('双矢量TRIAD定姿结果与真实姿态之间的整体旋转误差');
xlim([1,max(sample_count,2)]);
grid on;
box on;
hold off;

%% 10. 汇总结果，保留在MATLAB工作区
two_star_result_1209 = struct();

two_star_result_1209.attitude_true_deg = attitude_all_deg(1:sample_count,:);
two_star_result_1209.attitude_candidate_deg = attitude_candidate_deg;
two_star_result_1209.attitude_noiseless_deg = attitude_noiseless_deg;
two_star_result_1209.attitude_error_deg = attitude_error_deg;
two_star_result_1209.attitude_error_arcsec = attitude_error_arcsec;
two_star_result_1209.attitude_error_angle_deg = attitude_error_angle_deg;
two_star_result_1209.noiseless_error_angle_deg = noiseless_error_angle_deg;

two_star_result_1209.selected_field_id = selected_field_id;
two_star_result_1209.selected_star_data_index = selected_star_data_index;
two_star_result_1209.selected_catalog_index = selected_catalog_index;
two_star_result_1209.selected_magnitude = selected_magnitude;

two_star_result_1209.selected_pixel_original = selected_pixel_original;
two_star_result_1209.selected_pixel_noisy = selected_pixel_noisy;
two_star_result_1209.selected_mm_original = selected_mm_original;
two_star_result_1209.selected_mm_noisy = selected_mm_noisy;

two_star_result_1209.catalog_vector_pair = catalog_vector_pair;
two_star_result_1209.camera_vector_pair_noiseless = ...
    camera_vector_pair_noiseless;
two_star_result_1209.camera_vector_pair_noisy = camera_vector_pair_noisy;

two_star_result_1209.catalog_pair_separation_deg = ...
    catalog_pair_separation_deg;
two_star_result_1209.measured_pair_separation_deg = ...
    measured_pair_separation_deg;
two_star_result_1209.pair_separation_change_deg = ...
    pair_separation_change_deg;

two_star_result_1209.pixel_to_mm_consistency_rms = ...
    pixel_to_mm_consistency_rms;
two_star_result_1209.pixel_noise_realized_rms = pixel_noise_realized_rms;
two_star_result_1209.mm_noise_realized_rms = mm_noise_realized_rms;

two_star_result_1209.rotation_candidate_catalog_to_camera = ...
    rotation_candidate_catalog_to_camera;
two_star_result_1209.rotation_noiseless_catalog_to_camera = ...
    rotation_noiseless_catalog_to_camera;
two_star_result_1209.star_data_noisy = star_data_noisy;

two_star_result_1209.attitude_solution_valid = attitude_solution_valid;
two_star_result_1209.invalid_reason = invalid_reason;
two_star_result_1209.sigma_pixel = sigma_pixel;
two_star_result_1209.random_seed = random_seed;
two_star_result_1209.minimum_pair_separation_deg = ...
    minimum_pair_separation_deg;
two_star_result_1209.success_rate = success_rate;

fprintf('\n候选姿态结果已保留在工作区变量two_star_result_1209中。\n');
fprintf('本程序不自动保存MAT文件或图像。\n');

%% ========================================================================
% 局部函数
%% ========================================================================

function file_path = locate_file_two_star_1209(file_name,root_dir)
% 在程序目录、当前目录、子目录及MATLAB搜索路径中查找文件。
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

function X = normalize_rows_two_star_1209(X)
% 对每行三维方向矢量归一化。
X = double(X);
row_norm = sqrt(sum(X.^2,2));

if any(~isfinite(row_norm)) || any(row_norm < eps)
    error('存在零方向矢量或非有限方向矢量。');
end

X = X./row_norm;
end

function [x_mm,y_mm] = pixel_to_front_focal_plane_two_star( ...
    pixel_x,pixel_y,field_id,valid_mask,grid_size,field_pitch_mm, ...
    front_focal_length_mm,system_focal_length_mm,pixel_size_mm,center_px)
% 将各微视场局部像素坐标反算为前端统一像面mm坐标。
%
% 对于field_id对应的微视场：
%   field_axis为微视场中心视轴；
%   local_x_axis、local_y_axis为局部像面横纵轴；
%   pixel坐标通过后端焦距和像元尺寸恢复局部光线方向。
%
% 该变换与Get_star_data_in_H4.m中的
% project_stars_to_micro_fov_pixels_h4()互为逆变换。

star_count = numel(pixel_x);
x_mm = nan(star_count,1);
y_mm = nan(star_count,1);

global_x_axis = [1;0;0];
center_index = (grid_size+1)/2;

valid_field_ids = unique(field_id(valid_mask),'sorted');

for field_id_now = valid_field_ids(:)'

    star_indices = find(valid_mask & field_id == field_id_now);
    if isempty(star_indices)
        continue;
    end

    field_row = ceil(field_id_now/grid_size);
    field_col = mod(field_id_now-1,grid_size)+1;

    field_center_x_mm = (field_col-center_index)*field_pitch_mm;
    field_center_y_mm = (center_index-field_row)*field_pitch_mm;

    field_axis = [ ...
        -field_center_x_mm/front_focal_length_mm; ...
         field_center_y_mm/front_focal_length_mm; ...
         1];
    field_axis = field_axis/norm(field_axis);

    local_x_axis = global_x_axis- ...
        dot(global_x_axis,field_axis)*field_axis;
    local_x_axis = local_x_axis/norm(local_x_axis);

    local_y_axis = cross(field_axis,local_x_axis);
    local_y_axis = local_y_axis/norm(local_y_axis);

    local_x_ratio = -(pixel_x(star_indices)-center_px(1))* ...
        pixel_size_mm/system_focal_length_mm;
    local_y_ratio = -(pixel_y(star_indices)-center_px(2))* ...
        pixel_size_mm/system_focal_length_mm;

    camera_vectors = field_axis + ...
        local_x_axis*local_x_ratio' + ...
        local_y_axis*local_y_ratio';

    camera_vectors = camera_vectors./ ...
        sqrt(sum(camera_vectors.^2,1));

    if any(camera_vectors(3,:) <= eps)
        continue;
    end

    x_mm(star_indices) = -front_focal_length_mm* ...
        camera_vectors(1,:)'./camera_vectors(3,:)';
    y_mm(star_indices) =  front_focal_length_mm* ...
        camera_vectors(2,:)'./camera_vectors(3,:)';
end
end

function R = two_vector_triad_1209(v1,v2,w1,w2)
% TRIAD双矢量定姿。
%
% v1、v2：两颗星在天球/惯性坐标系中的单位方向矢量；
% w1、w2：两颗星在相机坐标系中的单位方向矢量；
% R满足w = R*v，即R为天球坐标系到相机坐标系的旋转矩阵。
%
% 第一颗星作为主矢量，第二颗星用于构造正交基。

v1 = double(v1(:));
v2 = double(v2(:));
w1 = double(w1(:));
w2 = double(w2(:));

v1 = v1/norm(v1);
v2 = v2/norm(v2);
w1 = w1/norm(w1);
w2 = w2/norm(w2);

% 天球坐标系正交基
t1 = v1;
t2 = v2-dot(v2,t1)*t1;

if norm(t2) < 1e-10
    error('天球参考双矢量近似共线，无法构造TRIAD正交基。');
end

t2 = t2/norm(t2);
t3 = cross(t1,t2);
t3 = t3/norm(t3);

% 相机坐标系正交基
b1 = w1;
b2 = w2-dot(w2,b1)*b1;

if norm(b2) < 1e-10
    error('相机测量双矢量近似共线，无法构造TRIAD正交基。');
end

b2 = b2/norm(b2);
b3 = cross(b1,b2);
b3 = b3/norm(b3);

T = [t1,t2,t3];
B = [b1,b2,b3];

R = B*T';

% 数值正交化，避免舍入误差导致旋转矩阵轻微偏离SO(3)。
[U,~,V] = svd(R);
D = eye(3);
D(3,3) = sign(det(U*V'));
R = U*D*V';
end

function attitude_deg = rotation_to_attitude_two_star_1209(R)
% 按Get_star_data_in_H4.m中的RA、Dec、Roll定义反算欧拉姿态角。
boresight = R(3,:)';
boresight = boresight/norm(boresight);

ra = atan2(boresight(2),boresight(1));
dec = asin(max(-1,min(1,boresight(3))));

east = [-sin(ra);cos(ra);0];
north = [-sin(dec)*cos(ra); ...
         -sin(dec)*sin(ra); ...
          cos(dec)];

camera_x = R(1,:)';
roll = atan2(dot(camera_x,north),dot(camera_x,east));

attitude_deg = [ ...
    mod(ra*180/pi,360), ...
    dec*180/pi, ...
    mod(roll*180/pi,360)];
end

function R = attitude_to_rotation_two_star_1209(attitude_rad)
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

function error_angle_deg = rotation_error_angle_two_star_1209(R_est,R_true)
% SO(3)测地旋转误差角。
R_error = R_est*R_true';
cos_error = (trace(R_error)-1)/2;
cos_error = max(-1,min(1,cos_error));
error_angle_deg = acosd(cos_error);
end

function angle_deg = wrap_angle_two_star_1209(angle_deg)
% 将周期角差映射到[-180,180)。
angle_deg = mod(angle_deg+180,360)-180;
end
