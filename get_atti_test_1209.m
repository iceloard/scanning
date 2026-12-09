clc;
close all;
clearvars;

%% get_atti_test_1209
% =========================================================================
% 使用Star_data_H4_1205.mat中的一次像面mm坐标进行金字塔星图识别，
% 再调用Quest_2Mass.m进行姿态解算，并与数据生成时的真实姿态比较。
%
% 处理流程：
%   1. 读取star_data、attitude_all_deg及H4星表；
%   2. 由一次像面(x_mm,y_mm)和前端焦距重建相机坐标系星方向；
%   3. 选择几何分布较好的4颗星，调用PyramidADSS进行前两颗星的候选匹配；
%   4. 使用金字塔算法中的其余角距约束补全第3、4颗星的匹配；
%   5. 利用预计算SubPairLib为其余观测星进行辅助匹配；
%   6. 调用Quest_2Mass解算姿态；
%   7. 计算RA、Dec、Roll误差，绘制三条姿态误差曲线。
%
% 重要说明：
%   - 星图识别过程不使用star_data.catalog_index作为识别输入；
%     catalog_index只在识别结束后用于统计星点匹配正确率。
%   - SubPairLib和SubPairLUT必须与H4星表/对应SubCatalog的行索引一致。
%   - 如果SubCatalog第一列保存的是H4星表行号，则程序自动建立映射；
%     如果没有SubCatalog，则默认SubPairLib直接对应H4星表原始行顺序。
% =========================================================================

%% 1. 文件和算法参数
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir)
    root_dir = pwd;
end
addpath(root_dir,'-begin');

star_data_file_name = 'Star_data_H4_1205.mat';
catalog_file_name = '2Mass_uniform_H4_IN10_20260706.mat';

% 若配对库不在扫描目录及当前目录下，可在此填写完整路径。
pair_library_file = '';
pair_lut_file = '';
subcatalog_file = '';

% Get_star_data_in_H4.m使用的前端一次像面焦距
front_focal_length_mm = 300.83;

% PyramidADSS中的角距量化参数
pair_bin_lambda_deg = 0.02;
pair_bin_tolerance = 3;
pair_match_tolerance_deg = ...
    pair_bin_lambda_deg*(pair_bin_tolerance+1)+1e-5;

% 结果变量单位：角度误差同时保留deg和arcsec
plot_error_unit = 'arcsec';

%% 2. 读取姿态和星点数据
star_data_file = locate_file_atti_1209( ...
    star_data_file_name,root_dir);
data_struct = load(star_data_file);

if ~isfield(data_struct,'star_data') || ...
        ~isfield(data_struct,'attitude_all_deg')
    error(['%s中必须包含star_data和attitude_all_deg。' ...
        '请确认使用最新版本Get_star_data_in_H4.m生成数据。'], ...
        star_data_file_name);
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

% 优先读取数据文件中记录的焦距，确保与生成星点数据时一致
if isfield(data_struct,'star_data_parameters') && ...
        isfield(data_struct.star_data_parameters,'front_focal_length_mm')
    front_focal_length_mm = ...
        data_struct.star_data_parameters.front_focal_length_mm;
end

%% 3. 读取H4星表，并建立星表方向矢量
catalog_file = locate_file_atti_1209(catalog_file_name,root_dir);
catalog_struct = load(catalog_file,'twoMASS_list');

if ~isfield(catalog_struct,'twoMASS_list')
    error('星表文件中不存在twoMASS_list变量。');
end

twoMASS_list = double(catalog_struct.twoMASS_list);
if size(twoMASS_list,2) < 4
    error('twoMASS_list至少需要4列：[星等,wx,wy,wz]。');
end

% 与Get_star_data_in_H4.m保持完全一致的有效行筛选顺序
valid_catalog_row = all(isfinite(twoMASS_list(:,1:4)),2);
twoMASS_list = twoMASS_list(valid_catalog_row,1:4);

catalog_mag = twoMASS_list(:,1);
catalog_vector = normalize_rows_atti_1209(twoMASS_list(:,2:4));
catalog_count = size(catalog_vector,1);

fprintf('\n============================================================\n');
fprintf('get_atti_test_1209：金字塔识别与QUEST姿态精度测试\n');
fprintf('姿态样本数量           : %d\n',sample_count);
fprintf('H4星表有效星数         : %d\n',catalog_count);
fprintf('前端焦距               : %.3f mm\n',front_focal_length_mm);
fprintf('角距量化间隔           : %.4f deg\n',pair_bin_lambda_deg);
fprintf('配对角距匹配容差       : %.4f deg\n',pair_match_tolerance_deg);
fprintf('============================================================\n');

%% 4. 加载PyramidADSS所需的预计算配对库
[SubPairLib,SubPairLUT,SubCatalog,catalog_row_map, ...
    pair_library_source,pair_lut_source,subcatalog_source] = ...
    load_pyramid_library_atti_1209( ...
        root_dir,pwd,pair_library_file,pair_lut_file, ...
        subcatalog_file,catalog_count,catalog_mag,catalog_vector);

subcatalog_count = size(SubCatalog,1);

if isempty(SubPairLib) || isempty(SubPairLUT)
    error('SubPairLib或SubPairLUT为空，无法执行金字塔识别。');
end

pair_index_values = SubPairLib(:,1:2);
if any(~isfinite(pair_index_values(:))) || ...
        any(abs(pair_index_values(:)-round(pair_index_values(:))) > 1e-9) || ...
        max(pair_index_values(:)) > subcatalog_count || ...
        min(pair_index_values(:)) < 1
    error(['SubPairLib中的星表索引无效或超出SubCatalog范围。' ...
        '请检查配对库与SubCatalog是否来自同一星表及相同行顺序。']);
end

if numel(catalog_row_map) ~= subcatalog_count
    error('SubCatalog到H4星表的索引映射长度不正确。');
end

% SubCatalog每一行对应的天球方向矢量，供匹配和QUEST使用
subcatalog_vector = catalog_vector(catalog_row_map,:);

fprintf('SubPairLib文件          : %s\n',pair_library_source);
fprintf('SubPairLUT文件          : %s\n',pair_lut_source);
fprintf('SubCatalog文件         : %s\n',subcatalog_source);
fprintf('SubCatalog星数          : %d\n',subcatalog_count);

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
estimated_rotation_matrix = cell(sample_count,1);
estimated_quaternion = cell(sample_count,1);

%% 6. 逐组姿态进行星图识别和QUEST解算
fprintf('\n开始逐组进行星图识别与姿态解算...\n');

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

    % 由一次像面mm坐标反算相机坐标系单位方向矢量。
    % 与数据生成程序的关系x=-f*vx/vz、y=f*vy/vz一致。
    ww_all = [-x_mm/front_focal_length_mm, ...
               y_mm/front_focal_length_mm, ...
               ones(observation_count,1)];
    ww_all = normalize_rows_atti_1209(ww_all);

    %% 6.1 选择空间分布较好的4颗星作为金字塔输入
    quad_index = select_pyramid_quad_atti_1209(ww_all);

    StarList = [ ...
        x_mm(quad_index), ...
        y_mm(quad_index), ...
        magnitude(quad_index), ...
        ww_all(quad_index,:)];

    %% 6.2 调用库中的PyramidADSS，得到前两颗星的候选匹配
    try
        Iden12 = PyramidADSS( ...
            StarList,SubCatalog,SubPairLib,SubPairLUT);
    catch ME
        warning('样本%d调用PyramidADSS失败：%s', ...
            sample_index,ME.message);
        continue;
    end

    if isempty(Iden12)
        continue;
    end

    %% 6.3 根据剩余角距约束补全第3、4颗星的候选匹配
    Iden4 = complete_pyramid_quadruples_atti_1209( ...
        Iden12,ww_all(quad_index,:), ...
        SubCatalog,SubPairLib,SubPairLUT, ...
        pair_bin_lambda_deg,pair_bin_tolerance);

    if isempty(Iden4)
        continue;
    end

    pyramid_candidate_count(sample_index) = size(Iden4,1);

    %% 6.4 逐个候选四星匹配，扩展其他星点并进行QUEST解算
    best_match_count = -inf;
    best_residual_rms = inf;
    best_attitude = [nan,nan,nan];
    best_rotation = nan(3,3);
    best_quaternion = nan(4,1);
    best_obs_index = [];
    best_subcatalog_index = [];

    for candidate_index = 1:size(Iden4,1)

        quad_subcatalog_index = Iden4(candidate_index,:);

        if numel(unique(quad_subcatalog_index)) ~= 4 || ...
                any(quad_subcatalog_index < 1) || ...
                any(quad_subcatalog_index > subcatalog_count)
            continue;
        end

        % 先固定金字塔识别出的4颗星
        matched_obs_index = quad_index(:);
        matched_subcatalog_index = quad_subcatalog_index(:);

        % 利用四颗已识别星的角距约束，尝试识别图像中的其他星点
        [matched_obs_index,matched_subcatalog_index] = ...
            extend_star_matches_atti_1209( ...
                ww_all,quad_index,quad_subcatalog_index, ...
                matched_obs_index,matched_subcatalog_index, ...
                subcatalog_vector,SubPairLib,SubPairLUT, ...
                pair_bin_lambda_deg,pair_bin_tolerance, ...
                pair_match_tolerance_deg);

        if numel(matched_obs_index) < 4
            continue;
        end

        ww_cal = ww_all(matched_obs_index,:);
        vv_cal = subcatalog_vector(matched_subcatalog_index,:);

        % 使用库中Quest_2Mass.m的QUEST实现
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

        % QUEST残差：估计旋转矩阵作用于天球矢量后与实测相机矢量比较
        predicted_camera_vectors = (current_att*vv_cal')';
        dot_residual = sum(predicted_camera_vectors.*ww_cal,2);
        dot_residual = max(-1,min(1,dot_residual));
        angular_residual_deg = acosd(dot_residual);
        residual_rms_now = sqrt(mean(angular_residual_deg.^2));

        % 优先保留匹配星数更多的候选；星数相同时选择QUEST残差更小者
        match_count_now = numel(matched_obs_index);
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
            best_subcatalog_index = matched_subcatalog_index(:);
        end
    end

    if best_match_count < 4 || any(~isfinite(best_attitude))
        continue;
    end

    %% 6.5 保存当前姿态解算结果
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

    % 计算旋转矩阵整体误差角，作为三个欧拉角误差之外的补充指标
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

    % 转换为H4星表行号，便于与数据生成时的catalog_index比较
    recognized_catalog_index{sample_index} = ...
        catalog_row_map(best_subcatalog_index);

    estimated_rotation_matrix{sample_index} = best_rotation;
    estimated_quaternion{sample_index} = best_quaternion;

    %% 6.6 仅在识别完成后使用真实catalog_index统计匹配正确率
    if isfield(sample_now,'catalog_index')
        true_catalog_index = double(sample_now.catalog_index(:));
        true_catalog_index = true_catalog_index(valid_mask);

        predicted_catalog_index = ...
            catalog_row_map(best_subcatalog_index);

        correct_count = sum( ...
            predicted_catalog_index(:) == true_catalog_index(best_obs_index));

        star_id_accuracy(sample_index) = ...
            correct_count/numel(best_obs_index);
    end

    if mod(sample_index,50) == 0 || sample_index == 1 || ...
            sample_index == sample_count
        fprintf(['样本%4d/%4d：识别成功=%d，使用星数=%d，' ...
            'QUEST残差RMS=%.6g deg，姿态误差角=%.6g deg\n'], ...
            sample_index,sample_count, ...
            recognition_success(sample_index), ...
            recognized_star_count(sample_index), ...
            quest_residual_rms_deg(sample_index), ...
            attitude_error_angle_deg(sample_index));
    end
end

%% 7. 姿态误差统计
success_index = find(recognition_success);
success_count = numel(success_index);
success_rate = 100*success_count/sample_count;

fprintf('\n============================================================\n');
fprintf('星图识别与姿态解算统计\n');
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
else
    warning(['没有样本成功完成金字塔识别和QUEST解算。' ...
        '请检查SubPairLib、SubPairLUT与H4星表的对应关系。']);
end
fprintf('============================================================\n');

%% 8. 绘制RA、Dec、Roll三轴姿态误差曲线
figure( ...
    'Name','PyramidADSS + QUEST attitude errors', ...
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
    plot([1,max(sample_count,2)],[0,0],'k--','LineWidth',0.8);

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

%% 9. 额外绘制整体姿态误差角
figure( ...
    'Name','Overall attitude angular error', ...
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

%% 10. 汇总结果结构体，保留在MATLAB工作区中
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
atti_test_result_1209.estimated_rotation_matrix = estimated_rotation_matrix;
atti_test_result_1209.estimated_quaternion = estimated_quaternion;
atti_test_result_1209.pair_library_source = pair_library_source;
atti_test_result_1209.pair_lut_source = pair_lut_source;
atti_test_result_1209.subcatalog_source = subcatalog_source;
atti_test_result_1209.catalog_row_map = catalog_row_map;

fprintf('\n结果变量atti_test_result_1209已保留在工作区。\n');
fprintf('姿态误差曲线已生成；本程序不保存图像或结果文件。\n');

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

function [SubPairLib,SubPairLUT,SubCatalog,catalog_row_map, ...
    pair_library_source,pair_lut_source,subcatalog_source] = ...
    load_pyramid_library_atti_1209( ...
    root_dir,current_dir,pair_library_file,pair_lut_file, ...
    subcatalog_file,catalog_count,catalog_mag,catalog_vector)
% 从MAT文件中查找SubPairLib、SubPairLUT和可选SubCatalog。
SubPairLib = [];
SubPairLUT = [];
SubCatalog = [];
pair_library_source = '';
pair_lut_source = '';
subcatalog_source = '';

mat_file_list = {};
search_roots = unique({root_dir,current_dir},'stable');

for root_index = 1:numel(search_roots)
    files_now = dir(fullfile(search_roots{root_index},'**','*.mat'));
    for file_index = 1:numel(files_now)
        mat_file_list{end+1,1} = fullfile( ...
            files_now(file_index).folder,files_now(file_index).name); %#ok<AGROW>
    end
end

% 也检查MATLAB搜索路径中的常见独立配对库文件
path_entries = strsplit(path,pathsep);
known_names = {'SubPairLib.mat','SubPairLUT.mat','SubCatalog.mat'};
for path_index = 1:numel(path_entries)
    if isempty(path_entries{path_index}) || ...
            exist(path_entries{path_index},'dir') ~= 7
        continue;
    end
    for name_index = 1:numel(known_names)
        candidate_file = fullfile(path_entries{path_index}, ...
            known_names{name_index});
        if exist(candidate_file,'file') == 2
            mat_file_list{end+1,1} = candidate_file; %#ok<AGROW>
        end
    end
end

if ~isempty(pair_library_file)
    if exist(pair_library_file,'file') ~= 2
        error('指定的SubPairLib文件不存在：%s',pair_library_file);
    end
    mat_file_list = [{pair_library_file};mat_file_list(:)];
end
if ~isempty(pair_lut_file)
    if exist(pair_lut_file,'file') ~= 2
        error('指定的SubPairLUT文件不存在：%s',pair_lut_file);
    end
    mat_file_list = [{pair_lut_file};mat_file_list(:)];
end
if ~isempty(subcatalog_file)
    if exist(subcatalog_file,'file') ~= 2
        error('指定的SubCatalog文件不存在：%s',subcatalog_file);
    end
    mat_file_list = [{subcatalog_file};mat_file_list(:)];
end

mat_file_list = unique(mat_file_list,'stable');

for file_index = 1:numel(mat_file_list)
    file_now = mat_file_list{file_index};

    try
        variable_info = whos('-file',file_now);
        variable_names = {variable_info.name};
    catch
        continue;
    end

    need_pair = isempty(SubPairLib) && any(strcmp(variable_names,'SubPairLib'));
    need_lut = isempty(SubPairLUT) && any(strcmp(variable_names,'SubPairLUT'));
    need_catalog = isempty(SubCatalog) && any(strcmp(variable_names,'SubCatalog'));

    if ~(need_pair || need_lut || need_catalog)
        continue;
    end

    try
        load_names = {};
        if need_pair, load_names{end+1} = 'SubPairLib'; end %#ok<AGROW>
        if need_lut, load_names{end+1} = 'SubPairLUT'; end %#ok<AGROW>
        if need_catalog, load_names{end+1} = 'SubCatalog'; end %#ok<AGROW>

        loaded_now = load(file_now,load_names{:});

        if need_pair && isfield(loaded_now,'SubPairLib')
            SubPairLib = loaded_now.SubPairLib;
            pair_library_source = file_now;
        end
        if need_lut && isfield(loaded_now,'SubPairLUT')
            SubPairLUT = loaded_now.SubPairLUT;
            pair_lut_source = file_now;
        end
        if need_catalog && isfield(loaded_now,'SubCatalog')
            SubCatalog = loaded_now.SubCatalog;
            subcatalog_source = file_now;
        end
    catch
        % 若某MAT文件无法读取，则继续搜索其他文件。
    end
end

if isempty(SubPairLib) || isempty(SubPairLUT)
    error(['未找到PyramidADSS所需的SubPairLib和/或SubPairLUT。' ...
        '\n当前scanning仓库中没有这两个配对库文件。' ...
        '\n请将包含变量SubPairLib、SubPairLUT的MAT文件放入scanning目录，' ...
        '或在程序参数区指定pair_library_file和pair_lut_file。']);
end

if istable(SubPairLib), SubPairLib = table2array(SubPairLib); end
if istable(SubPairLUT), SubPairLUT = table2array(SubPairLUT); end
SubPairLib = double(SubPairLib);
SubPairLUT = double(SubPairLUT);

if size(SubPairLib,2) < 3 || size(SubPairLUT,2) < 2
    error('SubPairLib必须至少3列，SubPairLUT必须至少2列。');
end

if isempty(SubCatalog)
    % 默认配对库索引与H4星表原始有效行顺序一致
    SubCatalog = [(1:catalog_count)',catalog_mag,catalog_vector];
    catalog_row_map = (1:catalog_count)';
    subcatalog_source = '由H4星表按原始行顺序构建';
else
    if istable(SubCatalog)
        if width(SubCatalog) < 1
            error('SubCatalog没有可用于索引映射的列。');
        end
        first_column = SubCatalog{:,1};
    else
        if size(SubCatalog,2) < 1
            error('SubCatalog没有可用于索引映射的列。');
        end
        first_column = SubCatalog(:,1);
    end

    first_column = double(first_column(:));

    % SubCatalog第一列若为H4星表行号，则按该映射使用；
    % 若其不是合法行号但行数与H4星表相同，则按同序索引处理。
    if all(isfinite(first_column)) && ...
            all(abs(first_column-round(first_column)) < 1e-9) && ...
            all(first_column >= 1) && ...
            all(first_column <= catalog_count) && ...
            numel(unique(first_column)) == numel(first_column)
        catalog_row_map = round(first_column);
    elseif size(SubCatalog,1) == catalog_count
        catalog_row_map = (1:catalog_count)';
        warning(['SubCatalog第一列不是有效H4星表行号；' ...
            '暂按SubCatalog与H4星表行顺序完全一致处理。']);
    else
        error(['无法将SubCatalog映射到H4星表。' ...
            '请确认SubCatalog第一列保存的是H4星表有效行号。']);
    end
end

if size(SubCatalog,1) ~= numel(catalog_row_map)
    error('SubCatalog行数与catalog_row_map长度不一致。');
end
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

function Iden4 = complete_pyramid_quadruples_atti_1209( ...
    Iden12,quad_vectors,SubCatalog,SubPairLib,SubPairLUT,lambda,e)
% 根据PyramidADSS原文件中注释掉的第三、第四颗星匹配步骤补全四星结果。
N = size(SubCatalog,1);

Pair13 = build_pair_matrix_atti_1209( ...
    quad_vectors(1,:),quad_vectors(3,:), ...
    N,SubPairLib,SubPairLUT,lambda,e);
Pair23 = build_pair_matrix_atti_1209( ...
    quad_vectors(2,:),quad_vectors(3,:), ...
    N,SubPairLib,SubPairLUT,lambda,e);
Pair14 = build_pair_matrix_atti_1209( ...
    quad_vectors(1,:),quad_vectors(4,:), ...
    N,SubPairLib,SubPairLUT,lambda,e);
Pair24 = build_pair_matrix_atti_1209( ...
    quad_vectors(2,:),quad_vectors(4,:), ...
    N,SubPairLib,SubPairLUT,lambda,e);
Pair34 = build_pair_matrix_atti_1209( ...
    quad_vectors(3,:),quad_vectors(4,:), ...
    N,SubPairLib,SubPairLUT,lambda,e);

Iden4 = zeros(0,4);

for candidate_index = 1:size(Iden12,1)
    id1 = Iden12(candidate_index,1);
    id2 = Iden12(candidate_index,2);

    if id1 < 1 || id1 > N || id2 < 1 || id2 > N || id1 == id2
        continue;
    end

    % 星3必须同时满足与星1、星2的角距约束
    Star3_12 = Pair13(:,id1).*Pair23(:,id2);

    % 星4必须同时满足与星1、星2的角距约束
    Star4_12 = Pair14(id1,:).*Pair24(id2,:);

    % 星3与星4还必须满足两者之间的角距约束
    Star34 = (Star3_12*Star4_12).*Pair34;
    [id3,id4] = find(Star34);

    for match_index = 1:numel(id3)
        candidate_quad = [id1,id2,id3(match_index),id4(match_index)];

        if numel(unique(candidate_quad)) == 4
            Iden4(end+1,:) = candidate_quad; %#ok<AGROW>
        end
    end
end

if ~isempty(Iden4)
    Iden4 = unique(Iden4,'rows','stable');
end
end

function Pair = build_pair_matrix_atti_1209( ...
    vector1,vector2,N,SubPairLib,SubPairLUT,lambda,e)
% 按PyramidADSS相同的量化间隔和容差建立对称稀疏角距矩阵。
angle_deg = acosd(max(-1,min(1,dot(vector1,vector2))));
row_range = get_pair_library_range_atti_1209( ...
    angle_deg,SubPairLib,SubPairLUT,lambda,e);

if isempty(row_range)
    Pair = sparse(N,N);
    return;
end

pair_rows = SubPairLib(row_range,1:3);
valid_pair = all(isfinite(pair_rows),2) & ...
    pair_rows(:,1) >= 1 & pair_rows(:,1) <= N & ...
    pair_rows(:,2) >= 1 & pair_rows(:,2) <= N;
pair_rows = pair_rows(valid_pair,:);

if isempty(pair_rows)
    Pair = sparse(N,N);
else
    Pair = sparse(pair_rows(:,1),pair_rows(:,2),pair_rows(:,3),N,N) + ...
        sparse(pair_rows(:,2),pair_rows(:,1),pair_rows(:,3),N,N);
end
end

function neighbor_index = query_pair_neighbors_atti_1209( ...
    anchor_index,angle_deg,SubPairLib,SubPairLUT,lambda,e)
% 从角距查找表中提取与指定锚星构成该角距的所有星表索引。
row_range = get_pair_library_range_atti_1209( ...
    angle_deg,SubPairLib,SubPairLUT,lambda,e);

if isempty(row_range)
    neighbor_index = zeros(0,1);
    return;
end

pair_ids = SubPairLib(row_range,1:2);
neighbor_1 = pair_ids(pair_ids(:,1)==anchor_index,2);
neighbor_2 = pair_ids(pair_ids(:,2)==anchor_index,1);
neighbor_index = unique([neighbor_1;neighbor_2]);
end

function row_range = get_pair_library_range_atti_1209( ...
    angle_deg,SubPairLib,SubPairLUT,lambda,e)
% 读取角距所在bin及其前后e个bin对应的连续配对库行范围。
NLut = size(SubPairLUT,1);
distance_bin = ceil(angle_deg/lambda);
bin_low = max(distance_bin-e,1);
bin_high = min(distance_bin+e,NLut);

if bin_low > bin_high || NLut < 1
    row_range = [];
    return;
end

lookup_range = SubPairLUT(bin_low:bin_high,1:2);
valid_range = isfinite(lookup_range(:,1)) & ...
    isfinite(lookup_range(:,2)) & ...
    lookup_range(:,1) >= 1 & ...
    lookup_range(:,2) >= lookup_range(:,1);

if ~any(valid_range)
    row_range = [];
    return;
end

first_row = max(1,round(min(lookup_range(valid_range,1))));
last_row = min(size(SubPairLib,1), ...
    round(max(lookup_range(valid_range,2))));

if first_row > last_row
    row_range = [];
else
    row_range = first_row:last_row;
end
end

function [matched_obs_index,matched_subcatalog_index] = ...
    extend_star_matches_atti_1209( ...
    ww_all,quad_index,quad_subcatalog_index, ...
    matched_obs_index,matched_subcatalog_index, ...
    subcatalog_vector,SubPairLib,SubPairLUT,lambda,e,tolerance_deg)
% 利用已识别的四颗锚星，对其他观测星进行多角距联合匹配。
observation_count = size(ww_all,1);
extra_obs_index = setdiff(1:observation_count,quad_index,'stable');

if isempty(extra_obs_index)
    return;
end

candidate_sets = cell(numel(extra_obs_index),1);
candidate_scores = cell(numel(extra_obs_index),1);

for extra_index = 1:numel(extra_obs_index)
    obs_index = extra_obs_index(extra_index);
    candidate_now = [];

    % 先分别用四个已识别锚星的角距约束缩小候选集合
    for anchor_index = 1:4
        anchor_obs = quad_index(anchor_index);
        anchor_cat = quad_subcatalog_index(anchor_index);

        angle_now = acosd(max(-1,min(1, ...
            dot(ww_all(obs_index,:),ww_all(anchor_obs,:)))));

        neighbors = query_pair_neighbors_atti_1209( ...
            anchor_cat,angle_now,SubPairLib,SubPairLUT,lambda,e);

        if anchor_index == 1
            candidate_now = neighbors;
        else
            candidate_now = intersect(candidate_now,neighbors);
        end

        if isempty(candidate_now)
            break;
        end
    end

    candidate_now = setdiff(candidate_now,matched_subcatalog_index);
    if isempty(candidate_now)
        candidate_sets{extra_index} = zeros(0,1);
        candidate_scores{extra_index} = zeros(0,1);
        continue;
    end

    % 用四个锚星的精确角距残差给候选排序
    observed_angles = zeros(4,1);
    for anchor_index = 1:4
        observed_angles(anchor_index) = acosd(max(-1,min(1, ...
            dot(ww_all(obs_index,:),ww_all(quad_index(anchor_index),:)))));
    end

    score_now = zeros(numel(candidate_now),1);
    for candidate_index = 1:numel(candidate_now)
        candidate_id = candidate_now(candidate_index);
        catalog_angles = acosd(max(-1,min(1, ...
            subcatalog_vector(candidate_id,:)* ...
            subcatalog_vector(quad_subcatalog_index,:)')));

        score_now(candidate_index) = sqrt(mean( ...
            (catalog_angles(:)-observed_angles).^2));
    end

    keep = score_now <= tolerance_deg;
    candidate_sets{extra_index} = candidate_now(keep);
    candidate_scores{extra_index} = score_now(keep);
end

% 优先处理候选集合最小的观测星，降低一对一分配冲突
candidate_count = cellfun(@numel,candidate_sets);
[~,processing_order] = sort(candidate_count,'ascend');

for order_index = 1:numel(processing_order)
    extra_index = processing_order(order_index);
    obs_index = extra_obs_index(extra_index);

    candidate_now = candidate_sets{extra_index};
    score_now = candidate_scores{extra_index};

    if isempty(candidate_now)
        continue;
    end

    % 与此前已匹配的所有星点再次进行角距一致性检查
    available_mask = ~ismember(candidate_now,matched_subcatalog_index);
    candidate_now = candidate_now(available_mask);
    score_now = score_now(available_mask);

    if isempty(candidate_now)
        continue;
    end

    refined_score = inf(numel(candidate_now),1);
    for candidate_index = 1:numel(candidate_now)
        candidate_id = candidate_now(candidate_index);

        observed_angles = acosd(max(-1,min(1, ...
            ww_all(obs_index,:)*ww_all(matched_obs_index,:)')));
        catalog_angles = acosd(max(-1,min(1, ...
            subcatalog_vector(candidate_id,:)* ...
            subcatalog_vector(matched_subcatalog_index,:)')));

        refined_score(candidate_index) = sqrt(mean( ...
            (catalog_angles(:)-observed_angles(:)).^2));
    end

    [best_score,best_index] = min(refined_score);
    if best_score <= tolerance_deg
        matched_obs_index(end+1,1) = obs_index;
        matched_subcatalog_index(end+1,1) = candidate_now(best_index);
    end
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
