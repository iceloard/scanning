clc;
close all;
clearvars;

%% get_atti_test_1209
% =========================================================================
% 基于Star_data_H4_1205.mat中的一次像面mm坐标，使用全球2MASS H4星表
% 进行PyramidADSS星图识别，并调用Quest_2Mass.m进行姿态解算。
%
% 本版本直接使用2Mass_uniform_H4_IN10_20260706.mat中的完整twoMASS_list，
% 不再加载此前小星表所需的SubPairLib、SubPairLUT或SubCatalog。
%
% 处理流程：
%   1. 读取1000组星点数据及其真实姿态；
%   2. 根据一次像面mm坐标重建相机坐标系单位方向矢量；
%   3. 对全球H4星表建立一次KD-tree空间索引；
%   4. 使用PyramidADSS对四颗观测星进行六组角距约束匹配；
%   5. 对每个四星候选调用Quest_2Mass解算姿态；
%   6. 利用初始姿态预测其余观测星在天球坐标系中的方向，
%      通过全球星表最近邻检索补充星点匹配；
%   7. 使用全部已匹配星点重新进行QUEST姿态解算；
%   8. 计算RA、Dec、Roll三轴误差并绘制曲线。
%
% 注意：
%   - catalog_index不参与星图识别，仅在识别完成后用于统计正确率；
%   - 星等仅用于全球星表候选预筛选，四星识别仍由六组Angular Distance
%     几何约束决定；
%   - 本程序不修改、删除或保存任何输入数据文件。
% =========================================================================

%% 1. 文件与参数
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir)
    root_dir = pwd;
end
addpath(root_dir,'-begin');

star_data_file_name = 'Star_data_H4_1205.mat';
catalog_file_name = '2Mass_uniform_H4_IN10_20260706.mat';

% Get_star_data_in_H4.m中的前端焦距
front_focal_length_mm = 300.83;

% 金字塔角距参数，与原PyramidADSS中的lambda=0.02、e=3保持一致
pyramid_options = struct();
pyramid_options.lambda_deg = 0.02;
pyramid_options.bin_tolerance = 3;
% 当前Star_data由星表直接投影生成，星等与星表值相同；0.05用于快速预筛选。
% 若后续加入星等测量噪声，可适当增大此门限。
pyramid_options.magnitude_tolerance = 0.05;
pyramid_options.max_anchor_candidates = 50000;
pyramid_options.max_candidates = 1000;
pyramid_options.anchor_batch_size = 1024;

% 姿态预测后补充其他观测星的门限
extension_angle_tolerance_deg = 0.15;
extension_magnitude_tolerance = 0.75;
extension_nearest_neighbor_count = 8;

% 绘图误差单位
plot_error_unit = 'arcsec';

%% 2. 读取Star_data_H4_1205.mat
star_data_file = locate_file_atti_1209(star_data_file_name,root_dir);
data_struct = load(star_data_file);

required_data_variables = {'star_data','attitude_all_deg'};
for k = 1:numel(required_data_variables)
    if ~isfield(data_struct,required_data_variables{k})
        error('%s中缺少变量%s。', ...
            star_data_file_name,required_data_variables{k});
    end
end

star_data = data_struct.star_data;
attitude_all_deg = double(data_struct.attitude_all_deg);

if ~iscell(star_data)
    error('star_data必须为cell数组，每个单元对应一组姿态。');
end

sample_count = min(numel(star_data),size(attitude_all_deg,1));
if sample_count < 1
    error('Star_data_H4_1205.mat中没有可用样本。');
end

if isfield(data_struct,'star_data_parameters') && ...
        isfield(data_struct.star_data_parameters,'front_focal_length_mm')
    front_focal_length_mm = ...
        data_struct.star_data_parameters.front_focal_length_mm;
end

%% 3. 读取全球H4星表
catalog_file = locate_file_atti_1209(catalog_file_name,root_dir);
catalog_struct = load(catalog_file,'twoMASS_list');

if ~isfield(catalog_struct,'twoMASS_list')
    error('%s中不存在twoMASS_list变量。',catalog_file_name);
end

twoMASS_list_raw = double(catalog_struct.twoMASS_list);
if size(twoMASS_list_raw,2) < 4
    error('twoMASS_list至少需要4列：[星等,wx,wy,wz]。');
end

% 与Get_star_data_in_H4.m使用相同的有效星表行筛选方式
valid_catalog_row = all(isfinite(twoMASS_list_raw(:,1:4)),2);
catalog_original_row = find(valid_catalog_row);
twoMASS_list = twoMASS_list_raw(valid_catalog_row,1:4);

catalog_mag = twoMASS_list(:,1);
catalog_vector = normalize_rows_atti_1209(twoMASS_list(:,2:4));
catalog_count = size(catalog_vector,1);

% PyramidADSS输入格式：[星等,天球方向矢量x,y,z]
global_catalog = [catalog_mag,catalog_vector];

fprintf('\n============================================================\n');
fprintf('全球H4星表 PyramidADSS + QUEST 姿态精度测试\n');
fprintf('数据样本数量           : %d\n',sample_count);
fprintf('全球H4星表有效星数     : %d\n',catalog_count);
fprintf('前端焦距               : %.3f mm\n',front_focal_length_mm);
fprintf('Pyramid角距量化间隔    : %.4f deg\n',pyramid_options.lambda_deg);
fprintf('Pyramid角距容差        : %.4f deg\n', ...
    pyramid_options.lambda_deg*(pyramid_options.bin_tolerance+1));
fprintf('星等预筛选容差         : %.3f mag\n', ...
    pyramid_options.magnitude_tolerance);
fprintf('============================================================\n');

%% 4. 建立全球星表KD-tree，只建立一次，后续样本重复使用
if exist('KDTreeSearcher','class') ~= 8 && ...
        exist('KDTreeSearcher','file') ~= 2
    error(['当前MATLAB环境未检测到KDTreeSearcher。' ...
        '本程序的全球星表检索需要Statistics and Machine Learning Toolbox。']);
end
if exist('rangesearch','file') ~= 2 || exist('knnsearch','file') ~= 2
    error(['当前MATLAB环境缺少rangesearch或knnsearch。' ...
        '请确认Statistics and Machine Learning Toolbox已安装。']);
end

fprintf('\n正在为全球H4星表建立KD-tree...\n');
catalog_searcher = KDTreeSearcher(catalog_vector,'Distance','euclidean');
fprintf('全球星表KD-tree建立完成。\n');

%% 5. 初始化姿态解算结果
attitude_estimated_deg = nan(sample_count,3);
attitude_error_deg = nan(sample_count,3);
attitude_error_arcsec = nan(sample_count,3);
attitude_error_angle_deg = nan(sample_count,1);

quest_residual_rms_deg = nan(sample_count,1);
recognized_star_count = zeros(sample_count,1);
pyramid_candidate_count = zeros(sample_count,1);
recognition_success = false(sample_count,1);
star_id_accuracy = nan(sample_count,1);

recognized_observation_index = cell(sample_count,1);
recognized_catalog_index = cell(sample_count,1);
recognized_catalog_original_row = cell(sample_count,1);
estimated_rotation_matrix = cell(sample_count,1);
estimated_quaternion = cell(sample_count,1);
pyramid_diagnostics = cell(sample_count,1);

%% 6. 逐组进行星图识别和姿态解算
fprintf('\n开始逐组进行全球星表星图识别...\n');

for sample_index = 1:sample_count

    sample_now = star_data{sample_index};

    required_fields = {'x_mm','y_mm','magnitude','pixel_valid'};
    for field_index = 1:numel(required_fields)
        if ~isfield(sample_now,required_fields{field_index})
            error('第%d组star_data缺少字段%s。', ...
                sample_index,required_fields{field_index});
        end
    end

    x_mm_all = double(sample_now.x_mm(:));
    y_mm_all = double(sample_now.y_mm(:));
    magnitude_all = double(sample_now.magnitude(:));
    pixel_valid_all = logical(sample_now.pixel_valid(:));

    valid_mask = pixel_valid_all & ...
        isfinite(x_mm_all) & isfinite(y_mm_all) & ...
        isfinite(magnitude_all);

    observation_original_index = find(valid_mask);
    x_mm = x_mm_all(valid_mask);
    y_mm = y_mm_all(valid_mask);
    magnitude = magnitude_all(valid_mask);

    observation_count = numel(x_mm);
    if observation_count < 4
        continue;
    end

    % 由一次像面mm坐标恢复相机坐标系方向矢量。
    % 星点投影关系：x=-f*vx/vz，y=f*vy/vz。
    ww_all = [-x_mm/front_focal_length_mm, ...
               y_mm/front_focal_length_mm, ...
               ones(observation_count,1)];
    ww_all = normalize_rows_atti_1209(ww_all);

    %% 6.1 选择几何分布较好的四颗星
    quad_index = select_pyramid_quad_atti_1209(ww_all);

    StarList = [ ...
        x_mm(quad_index), ...
        y_mm(quad_index), ...
        magnitude(quad_index), ...
        ww_all(quad_index,:)];

    %% 6.2 使用全球星表调用PyramidADSS
    try
        [Iden4,pyramid_info] = PyramidADSS( ...
            StarList,global_catalog,catalog_searcher,pyramid_options);
    catch ME
        warning('样本%d调用全球星表PyramidADSS失败：%s', ...
            sample_index,ME.message);
        continue;
    end

    pyramid_candidate_count(sample_index) = size(Iden4,1);
    pyramid_diagnostics{sample_index} = pyramid_info;

    if isempty(Iden4)
        if mod(sample_index,50) == 0
            fprintf('样本%4d/%4d：未找到四星金字塔匹配。\n', ...
                sample_index,sample_count);
        end
        continue;
    end

    %% 6.3 对金字塔候选逐一进行QUEST解算
    best_match_count = -inf;
    best_residual_rms = inf;
    best_attitude = [nan,nan,nan];
    best_rotation = nan(3,3);
    best_quaternion = nan(4,1);
    best_obs_index = [];
    best_catalog_index = [];

    for candidate_index = 1:size(Iden4,1)

        quad_catalog_index = Iden4(candidate_index,:);

        if numel(unique(quad_catalog_index)) ~= 4 || ...
                any(quad_catalog_index < 1) || ...
                any(quad_catalog_index > catalog_count)
            continue;
        end

        % 四颗金字塔参考星的观测方向和全球星表方向
        matched_obs_index = quad_index(:);
        matched_catalog_index = quad_catalog_index(:);

        ww_quad = ww_all(matched_obs_index,:);
        vv_quad = catalog_vector(matched_catalog_index,:);

        try
            [cal_att_4,current_att_4,qout_4] = ...
                Quest_2Mass(ww_quad,vv_quad);
        catch
            continue;
        end

        if numel(cal_att_4) ~= 3 || ...
                any(~isfinite(cal_att_4)) || ...
                any(~isfinite(current_att_4(:))) || ...
                any(~isfinite(qout_4(:)))
            continue;
        end

        % 根据四星初始姿态预测其余观测星的天球方向，并在全球星表中检索。
        [matched_obs_index,matched_catalog_index] = ...
            extend_matches_by_attitude_1209( ...
                ww_all,magnitude,quad_index,quad_catalog_index, ...
                current_att_4,catalog_searcher,catalog_vector,catalog_mag, ...
                extension_angle_tolerance_deg, ...
                extension_magnitude_tolerance, ...
                extension_nearest_neighbor_count);

        % 使用四星及补充识别出的星点重新进行QUEST姿态解算
        ww_cal = ww_all(matched_obs_index,:);
        vv_cal = catalog_vector(matched_catalog_index,:);

        try
            [cal_att,current_att,qout] = Quest_2Mass(ww_cal,vv_cal);
        catch
            continue;
        end

        if numel(cal_att) ~= 3 || any(~isfinite(cal_att)) || ...
                any(~isfinite(current_att(:))) || ...
                any(~isfinite(qout(:)))
            continue;
        end

        % 计算QUEST解算后的星方向残差
        predicted_camera_vectors = (current_att*vv_cal')';
        dot_residual = sum(predicted_camera_vectors.*ww_cal,2);
        dot_residual = max(-1,min(1,dot_residual));
        angular_residual_deg = acosd(dot_residual);
        residual_rms_now = sqrt(mean(angular_residual_deg.^2));

        match_count_now = numel(matched_obs_index);

        % 优先选择匹配星数最多的候选；匹配数相同时选择QUEST残差最小者
        is_better = match_count_now > best_match_count || ...
            (match_count_now == best_match_count && ...
             residual_rms_now < best_residual_rms);

        if is_better
            best_match_count = match_count_now;
            best_residual_rms = residual_rms_now;
            best_attitude = double(cal_att(:)');
            best_rotation = current_att;
            best_quaternion = qout(:);
            best_obs_index = matched_obs_index(:);
            best_catalog_index = matched_catalog_index(:);
        end
    end

    if best_match_count < 4 || any(~isfinite(best_attitude))
        continue;
    end

    %% 6.4 保存姿态结果并与真实姿态比较
    truth_attitude = attitude_all_deg(sample_index,:);
    attitude_estimated_deg(sample_index,:) = best_attitude;

    % RA和Roll为周期角，误差映射到[-180,180)；Dec直接相减
    attitude_error_deg(sample_index,1) = ...
        wrap_angle_atti_1209(best_attitude(1)-truth_attitude(1));
    attitude_error_deg(sample_index,2) = ...
        best_attitude(2)-truth_attitude(2);
    attitude_error_deg(sample_index,3) = ...
        wrap_angle_atti_1209(best_attitude(3)-truth_attitude(3));

    attitude_error_arcsec(sample_index,:) = ...
        attitude_error_deg(sample_index,:)*3600;

    % 计算估计姿态矩阵与真实姿态矩阵之间的整体旋转误差角
    true_rotation = attitude_to_rotation_atti_1209( ...
        truth_attitude*pi/180);
    rotation_error_matrix = best_rotation*true_rotation';
    cos_error_angle = (trace(rotation_error_matrix)-1)/2;
    cos_error_angle = max(-1,min(1,cos_error_angle));
    attitude_error_angle_deg(sample_index) = acosd(cos_error_angle);

    quest_residual_rms_deg(sample_index) = best_residual_rms;
    recognized_star_count(sample_index) = best_match_count;
    recognition_success(sample_index) = true;

    recognized_observation_index{sample_index} = ...
        observation_original_index(best_obs_index);
    recognized_catalog_index{sample_index} = best_catalog_index;
    recognized_catalog_original_row{sample_index} = ...
        catalog_original_row(best_catalog_index);

    estimated_rotation_matrix{sample_index} = best_rotation;
    estimated_quaternion{sample_index} = best_quaternion;

    %% 6.5 识别完成后，使用真实catalog_index统计匹配正确率
    if isfield(sample_now,'catalog_index')
        true_catalog_index = double(sample_now.catalog_index(:));
        true_catalog_index = true_catalog_index(valid_mask);

        correct_count = sum( ...
            best_catalog_index(:) == true_catalog_index(best_obs_index));

        star_id_accuracy(sample_index) = ...
            correct_count/numel(best_obs_index);
    end

    if mod(sample_index,50) == 0 || ...
            sample_index == 1 || sample_index == sample_count
        fprintf(['样本%4d/%4d：成功=%d，四星候选=%d，' ...
            '最终匹配星数=%d，QUEST残差RMS=%.6g deg，' ...
            '整体姿态误差=%.6g arcsec\n'], ...
            sample_index,sample_count, ...
            recognition_success(sample_index), ...
            pyramid_candidate_count(sample_index), ...
            recognized_star_count(sample_index), ...
            quest_residual_rms_deg(sample_index), ...
            attitude_error_angle_deg(sample_index)*3600);
    end
end

%% 7. 姿态精度统计
success_index = find(recognition_success);
success_count = numel(success_index);
success_rate = 100*success_count/sample_count;

fprintf('\n============================================================\n');
fprintf('全球H4星表金字塔识别与姿态解算统计\n');
fprintf('总测试样本             : %d\n',sample_count);
fprintf('成功解算样本           : %d\n',success_count);
fprintf('姿态解算成功率         : %.3f %%\n',success_rate);

if success_count > 0
    angle_names = {'RA','Dec','Roll'};
    for angle_index = 1:3
        error_now = attitude_error_deg(success_index,angle_index);
        error_now = error_now(isfinite(error_now));

        if isempty(error_now)
            continue;
        end

        rmse_now = sqrt(mean(error_now.^2));
        mean_abs_now = mean(abs(error_now));
        max_abs_now = max(abs(error_now));

        fprintf(['%-5s：RMSE=%12.6f arcsec，' ...
            'MeanAbs=%12.6f arcsec，MaxAbs=%12.6f arcsec\n'], ...
            angle_names{angle_index}, ...
            rmse_now*3600,mean_abs_now*3600,max_abs_now*3600);
    end

    valid_id_accuracy = star_id_accuracy(isfinite(star_id_accuracy));
    if ~isempty(valid_id_accuracy)
        fprintf('平均星点匹配正确率     : %.3f %%\n', ...
            100*mean(valid_id_accuracy));
    end

    fprintf('整体姿态误差角RMSE     : %.6f arcsec\n', ...
        sqrt(mean(attitude_error_angle_deg(success_index).^2))*3600);
    fprintf('平均最终匹配星数       : %.3f\n', ...
        mean(recognized_star_count(success_index)));
else
    warning(['没有样本成功完成金字塔识别和QUEST解算。' ...
        '请检查全球星表格式、星等门限及角距容差。']);
end
fprintf('============================================================\n');

%% 8. 绘制RA、Dec、Roll三轴姿态误差曲线
figure( ...
    'Name','Global H4 PyramidADSS + QUEST attitude errors', ...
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

    if success_count > 0
        valid_curve = curve_data(isfinite(curve_data));
        rmse_curve = sqrt(mean(valid_curve.^2));
        title(sprintf('%s（RMSE = %.6g %s，成功样本 %d/%d）', ...
            angle_names{angle_index},rmse_curve,plot_error_unit, ...
            success_count,sample_count), ...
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

%% 9. 绘制整体姿态误差角曲线
figure( ...
    'Name','Global H4 overall attitude angular error', ...
    'NumberTitle','off', ...
    'Color','w', ...
    'Position',[180,130,1050,420]);

plot(1:sample_count,attitude_error_angle_deg*3600, ...
    'r-','LineWidth',0.9);
hold on;
plot([1,max(sample_count,2)],[0,0],'k--','LineWidth',0.8);
xlabel('姿态样本编号');
ylabel('整体姿态误差角 / arcsec');
title('QUEST解算姿态与真实姿态之间的整体旋转误差');
xlim([1,max(sample_count,2)]);
grid on;
box on;
hold off;

%% 10. 汇总结果，保留在MATLAB工作区
atti_test_result_1209 = struct();
atti_test_result_1209.attitude_true_deg = attitude_all_deg(1:sample_count,:);
atti_test_result_1209.attitude_estimated_deg = attitude_estimated_deg;
atti_test_result_1209.attitude_error_deg = attitude_error_deg;
atti_test_result_1209.attitude_error_arcsec = attitude_error_arcsec;
atti_test_result_1209.attitude_error_angle_deg = attitude_error_angle_deg;
atti_test_result_1209.quest_residual_rms_deg = quest_residual_rms_deg;
atti_test_result_1209.recognized_star_count = recognized_star_count;
atti_test_result_1209.pyramid_candidate_count = pyramid_candidate_count;
atti_test_result_1209.recognition_success = recognition_success;
atti_test_result_1209.star_id_accuracy = star_id_accuracy;
atti_test_result_1209.recognized_observation_index = recognized_observation_index;
atti_test_result_1209.recognized_catalog_index = recognized_catalog_index;
atti_test_result_1209.recognized_catalog_original_row = ...
    recognized_catalog_original_row;
atti_test_result_1209.estimated_rotation_matrix = estimated_rotation_matrix;
atti_test_result_1209.estimated_quaternion = estimated_quaternion;
atti_test_result_1209.pyramid_diagnostics = pyramid_diagnostics;
atti_test_result_1209.catalog_file = catalog_file;
atti_test_result_1209.catalog_star_count = catalog_count;
atti_test_result_1209.pyramid_options = pyramid_options;

fprintf('\n结果变量atti_test_result_1209已保留在工作区。\n');
fprintf('误差曲线已生成，本程序不自动保存图像或结果文件。\n');

%% ========================================================================
% 局部函数
%% ========================================================================

function file_path = locate_file_atti_1209(file_name,root_dir)
% 在程序目录、当前工作目录及其子目录中查找文件。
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

error('找不到文件%s。请将文件放在scanning目录或当前工作目录下。', ...
    file_name);
end

function X = normalize_rows_atti_1209(X)
% 对方向矢量逐行归一化。
X = double(X);
row_norm = sqrt(sum(X.^2,2));
if any(~isfinite(row_norm)) || any(row_norm < eps)
    error('方向矢量中存在零向量或非有限值。');
end
X = X./row_norm;
end

function quad_index = select_pyramid_quad_atti_1209(ww)
% 先选角距离最大的星对，再逐次加入与已选星最分散的星。
star_count = size(ww,1);
if star_count < 4
    error('选择金字塔四星组合时至少需要4颗星。');
end

cos_matrix = max(-1,min(1,ww*ww'));
angle_matrix = acosd(cos_matrix);
angle_matrix(1:star_count+1:end) = 0;

[~,linear_index] = max(angle_matrix(:));
[first_index,second_index] = ind2sub( ...
    [star_count,star_count],linear_index);

quad_index = [first_index,second_index];

while numel(quad_index) < 4
    remaining_index = setdiff(1:star_count,quad_index,'stable');
    min_angle = min(angle_matrix(remaining_index,quad_index),[],2);
    [~,best_index] = max(min_angle);
    quad_index(end+1) = remaining_index(best_index); %#ok<AGROW>
end
end

function [matched_obs_index,matched_catalog_index] = ...
    extend_matches_by_attitude_1209( ...
    ww_all,magnitude_all,quad_index,quad_catalog_index, ...
    current_att,catalog_searcher,catalog_vector,catalog_mag, ...
    angle_tolerance_deg,magnitude_tolerance,neighbor_count)
% 先用四星QUEST姿态把其余观测方向变换到天球系，再进行全星表最近邻检索。
matched_obs_index = quad_index(:);
matched_catalog_index = quad_catalog_index(:);

other_obs_index = setdiff(1:size(ww_all,1),quad_index,'stable');
if isempty(other_obs_index)
    return;
end

% current_att将天球方向变换到相机方向，因此使用其转置反变换。
predicted_celestial = ...
    (current_att'*ww_all(other_obs_index,:)')';
predicted_celestial = normalize_rows_atti_1209(predicted_celestial);

K = min(neighbor_count,size(catalog_vector,1));
[nearest_index,nearest_distance] = knnsearch( ...
    catalog_searcher,predicted_celestial,'K',K);

if K == 1
    nearest_index = nearest_index(:);
    nearest_distance = nearest_distance(:);
end

best_candidate_id = zeros(numel(other_obs_index),1);
best_candidate_error = inf(numel(other_obs_index),1);

for observation_index = 1:numel(other_obs_index)
    obs_id = other_obs_index(observation_index);

    candidate_ids = nearest_index(observation_index,:);
    candidate_distances = nearest_distance(observation_index,:);

    angular_errors = 2*asind(min(1,candidate_distances/2));
    magnitude_errors = abs( ...
        catalog_mag(candidate_ids(:))'-magnitude_all(obs_id));

    valid_candidate = angular_errors <= angle_tolerance_deg & ...
        magnitude_errors <= magnitude_tolerance & ...
        ~ismember(candidate_ids,matched_catalog_index);

    if any(valid_candidate)
        candidate_positions = find(valid_candidate);
        [~,best_local] = min(angular_errors(candidate_positions));
        best_position = candidate_positions(best_local);

        best_candidate_id(observation_index) = candidate_ids(best_position);
        best_candidate_error(observation_index) = ...
            angular_errors(best_position);
    end
end

% 按角距离残差从小到大分配，确保观测星与星表星一对一匹配。
[~,assignment_order] = sort(best_candidate_error,'ascend');

for k = 1:numel(assignment_order)
    observation_index = assignment_order(k);
    candidate_id = best_candidate_id(observation_index);

    if candidate_id < 1 || ...
            ismember(candidate_id,matched_catalog_index)
        continue;
    end

    matched_obs_index(end+1,1) = ...
        other_obs_index(observation_index); %#ok<AGROW>
    matched_catalog_index(end+1,1) = candidate_id; %#ok<AGROW>
end
end

function wrapped_angle = wrap_angle_atti_1209(angle_deg)
% 将周期角误差映射到[-180,180)。
wrapped_angle = mod(angle_deg+180,360)-180;
end

function R = attitude_to_rotation_atti_1209(attitude_rad)
% 与Get_star_data_in_H4.m中的姿态矩阵定义保持一致。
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
