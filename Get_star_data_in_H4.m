clc;
clear;
close all;

%% Get_star_data_in_H4
% =========================================================================
% 基于4等星星表和rand_att.m，生成1000组满足条件的随机姿态及49个圆形
% 选通微视场内的星点数据。
%
% 主要要求：
%   1. 7×7共49个圆形微视场，阵列中心与随机姿态的光轴中心重合；
%   2. 每个圆形微视场的角直径为0.4°，相邻中心间距为4 mm；
%   3. 前端焦距300.83 mm，前端总视场7°×7°；
%   4. 49个圆形微视场内的星点总数不少于4颗，才接受该姿态；
%   5. 最终生成1000组有效姿态；
%   6. img_show_num指定需要显示的样本编号，默认显示第1组；
%   7. 每个微视场内的星点进一步投影到640×512像素平面；
%   8. 仅保留像素坐标有效的星点，至少4颗有效星才接受姿态；
%   9. 将全部姿态和星点数据写入可运行的数据脚本Star_data_H4_1205.m；
%  10. 同时将数据保存至 Star_data_H4_1205.mat，供后续双星匹配和定姿测试读取。
%  11. 两幅图像仅显示，不保存到本地文件。
%
% 星表格式：
%   twoMASS_list(:,1:4) = [星等, wx, wy, wz]
%
% 姿态格式：
%   rand_att输出[RA, Dec, Roll]，单位为rad。
%   姿态矩阵及投影关系与Probability_star_in_FOV.m保持一致：
%       v_camera = R * w_catalog
%       x_image = -f * v_camera(1) / v_camera(3)
%       y_image =  f * v_camera(2) / v_camera(3)
%
% 圆形微视场判断：
%   (x-x_center)^2 + (y-y_center)^2 <= field_radius_mm^2
% =========================================================================

%% 1. 参数设置
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir)
    root_dir = pwd;
end

% 确保调用本库中的rand_att.m
if exist(fullfile(root_dir,'rand_att.m'),'file') ~= 2
    error('当前程序目录中未找到rand_att.m，请确认两个程序位于同一目录。');
end
addpath(root_dir,'-begin');

catalog_file_name = '2Mass_uniform_H4_IN10_20260706.mat';

grid_size = 7;
field_count = grid_size^2;
field_fov_deg = 0.4;
field_radius_deg = field_fov_deg/2;
field_pitch_mm = 4.0;

front_focal_length_mm = 300.83;
full_fov_deg = 7.0;

% 后端微视场成像参数，沿用Probability_star_in_FOV.m中的光学参数
system_focal_length_mm = 1489.0;
detector_pixel_size_um = 20.0;
detector_pixel_size_mm = detector_pixel_size_um*1e-3;
detector_width_px = 640;
detector_height_px = 512;
detector_center_x_px = 320;
detector_center_y_px = 256;
detector_fov_x_deg = 2*atand( ...
    detector_width_px*detector_pixel_size_mm/(2*system_focal_length_mm));
detector_fov_y_deg = 2*atand( ...
    detector_height_px*detector_pixel_size_mm/(2*system_focal_length_mm));

% 同时输出MATLAB脚本和MAT文件；MAT文件可直接load调用star_data
data_output_file = fullfile(root_dir,'Star_data_H4_1205.m');
data_output_file_mat = fullfile(root_dir,'Star_data_H4_1205.mat');

target_pose_count = 1000;
minimum_star_count = 4;

% 随机数种子：固定种子便于重复实验；如需每次随机变化，可改为rng('shuffle')
random_seed = 42006;

% 姿态批量生成和最大尝试次数
batch_size = 500;
max_attempts = 2000000;
show_progress_step = 1000;

% 星表赤经/赤纬网格索引步长
catalog_index_step_deg = 1.0;

% 图像显示参数
img_show_num = 1;             % 修改该变量即可显示第1～1000组姿态
image_size_px = 1024;
psf_sigma_px = 1.15;
show_field_count_labels = true;     % 仅显示星点数大于0的视场
show_field_id_labels = true;        % 显示1～49号视场编号

%% 2. 建立49个圆形微视场的像面几何模型
if grid_size ~= 7
    error('本程序固定采用7×7共49个微视场。');
end
if field_fov_deg <= 0 || field_fov_deg >= 180
    error('微视场角度参数不合法。');
end
if field_pitch_mm <= 0 || front_focal_length_mm <= 0 || ...
        system_focal_length_mm <= 0 || detector_pixel_size_mm <= 0
    error('视场中心间距和焦距、像元尺寸必须为正数。');
end
if detector_width_px < 1 || detector_height_px < 1 || ...
        detector_center_x_px <= 0 || detector_center_y_px <= 0
    error('后端探测器尺寸或像素中心设置不合法。');
end
if target_pose_count < 1 || fix(target_pose_count) ~= target_pose_count
    error('target_pose_count必须为正整数。');
end
if minimum_star_count < 1 || fix(minimum_star_count) ~= minimum_star_count
    error('minimum_star_count必须为正整数。');
end

center_index = (grid_size+1)/2;

% 圆形视场在前端一次像面上的半径
field_radius_mm = front_focal_length_mm*tand(field_radius_deg);

% 49个视场中心的位置，以阵列中心为原点
field_id = (1:field_count)';
field_row = ceil(field_id/grid_size);
field_col = mod(field_id-1,grid_size)+1;

field_center_x_mm = (field_col-center_index)*field_pitch_mm;
field_center_y_mm = (center_index-field_row)*field_pitch_mm;

% 前端7°×7°总视场的像面半宽
full_half_width_mm = front_focal_length_mm*tand(full_fov_deg/2);

% 49个圆形视场最外侧边缘到阵列中心的最大距离
array_outer_radius_mm = ...
    sqrt(max(abs(field_center_x_mm))^2 + ...
         max(abs(field_center_y_mm))^2) + field_radius_mm;

% 星表候选检索角半径，额外留出少量余量
search_radius_deg = atand(array_outer_radius_mm/front_focal_length_mm)+0.05;

% 检查49个圆形视场均位于前端总视场内
if array_outer_radius_mm > full_half_width_mm
    error('49个圆形视场超出前端总视场，请检查几何参数。');
end

% 检查相邻圆形视场不发生重叠
if field_pitch_mm <= 2*field_radius_mm
    error('相邻圆形微视场发生重叠，请检查视场中心间距。');
end

fprintf('\n============================================================\n');
fprintf('Get_star_data_in_H4\n');
fprintf('微视场排列             : %d×%d，共%d个\n', ...
    grid_size,grid_size,field_count);
fprintf('单个圆形微视场角直径   : %.3f°\n',field_fov_deg);
fprintf('单个圆形微视场像面半径 : %.6f mm\n',field_radius_mm);
fprintf('相邻视场中心间距       : %.3f mm\n',field_pitch_mm);
fprintf('前端望远镜焦距         : %.3f mm\n',front_focal_length_mm);
fprintf('前端总视场             : %.3f°×%.3f°\n', ...
    full_fov_deg,full_fov_deg);
fprintf('后端探测器尺寸         : %d×%d pixels\n', ...
    detector_width_px,detector_height_px);
fprintf('后端焦距/像元尺寸      : %.1f mm / %.1f um\n', ...
    system_focal_length_mm,detector_pixel_size_um);
fprintf('后端像素视场           : %.4f°×%.4f°\n', ...
    detector_fov_x_deg,detector_fov_y_deg);
fprintf('有效姿态目标数量       : %d\n',target_pose_count);
fprintf('每组姿态最少星点数     : %d\n',minimum_star_count);
fprintf('============================================================\n');

%% 3. 加载4等星星表
catalog_file = locate_catalog_file_h4(catalog_file_name,root_dir);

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
catalog_vector = normalize_rows_h4(twoMASS_list(:,2:4));
catalog_star_count = size(catalog_vector,1);

fprintf('星表文件               : %s\n',catalog_file);
fprintf('有效星表星数           : %d\n',catalog_star_count);

%% 4. 建立星表空间索引，提高随机姿态检索效率
% 只提取阵列圆形视场包络附近的候选星，再执行姿态旋转和精确圆形判断。
catalog_index = build_catalog_index_h4( ...
    catalog_vector,catalog_index_step_deg);

%% 5. 初始化结果变量
attitude_all_rad = zeros(target_pose_count,3);
attitude_all_deg = zeros(target_pose_count,3);

% field_star_count_all和total_star_count仅统计像素坐标有效的星点
field_star_count_all = zeros(field_count,target_pose_count);
total_star_count = zeros(target_pose_count,1);

% 同时保留圆形视场内的原始星点数量，便于区分无效星点
raw_field_star_count_all = zeros(field_count,target_pose_count);
raw_total_star_count_all = zeros(target_pose_count,1);
invalid_star_count_all = zeros(target_pose_count,1);

% 每组姿态对应的星点信息
star_data = cell(target_pose_count,1);

accepted_pose_count = 0;
attempt_count = 0;

%% 6. 随机生成姿态并筛选满足星点数量要求的样本
rng(random_seed,'twister');

fprintf('\n开始生成满足条件的随机姿态...\n');

while accepted_pose_count < target_pose_count && attempt_count < max_attempts

    % 使用库中已有的rand_att函数生成随机姿态
    attitude_batch_rad = rand_att(batch_size);

    for batch_index = 1:size(attitude_batch_rad,1)

        if accepted_pose_count >= target_pose_count || ...
                attempt_count >= max_attempts
            break;
        end

        attempt_count = attempt_count+1;
        attitude_rad = attitude_batch_rad(batch_index,:);

        %% 6.1 根据随机姿态建立姿态矩阵
        R = attitude_to_rotation_h4(attitude_rad);

        %% 6.2 检索当前姿态附近的候选星
        candidate_catalog_index = query_catalog_index_h4( ...
            catalog_index, ...
            mod(attitude_rad(1)*180/pi,360), ...
            attitude_rad(2)*180/pi, ...
            search_radius_deg);

        % 当前姿态下49个圆形微视场内的星点信息
        star_x_now = zeros(0,1);
        star_y_now = zeros(0,1);
        star_mag_now = zeros(0,1);
        star_catalog_index_now = zeros(0,1);
        star_field_id_now = zeros(0,1);
        camera_vector_star = zeros(3,0);

        %% 6.3 星表方向矢量投影到相机像面
        if ~isempty(candidate_catalog_index)

            camera_vector = R*catalog_vector(candidate_catalog_index,:)';

            % 只保留相机前方的星点
            front_mask = camera_vector(3,:) > 0;

            if any(front_mask)

                camera_vector_front = camera_vector(:,front_mask);
                catalog_index_front = candidate_catalog_index(front_mask);

                x_image_mm = -front_focal_length_mm * ...
                    camera_vector_front(1,:)' ./ camera_vector_front(3,:)';
                y_image_mm =  front_focal_length_mm * ...
                    camera_vector_front(2,:)' ./ camera_vector_front(3,:)';

                %% 6.4 将星点分配到最近的微视场中心
                % 由于相邻中心间距4 mm，圆形视场直径约2.10 mm，
                % 各圆形视场不重叠，因此最近中心分配不会造成重复计数。
                candidate_col = round(x_image_mm/field_pitch_mm)+center_index;
                candidate_row = round(-y_image_mm/field_pitch_mm)+center_index;

                valid_candidate = candidate_col >= 1 & ...
                    candidate_col <= grid_size & ...
                    candidate_row >= 1 & ...
                    candidate_row <= grid_size;

                if any(valid_candidate)

                    candidate_field_id = ...
                        (candidate_row(valid_candidate)-1)*grid_size + ...
                        candidate_col(valid_candidate);

                    x_candidate = x_image_mm(valid_candidate);
                    y_candidate = y_image_mm(valid_candidate);
                    catalog_index_candidate = catalog_index_front(valid_candidate);
                    camera_vector_candidate = camera_vector_front(:,valid_candidate);

                    %% 6.5 使用圆形边界判断星点是否落入选通视场
                    dx = x_candidate-field_center_x_mm(candidate_field_id);
                    dy = y_candidate-field_center_y_mm(candidate_field_id);

                    inside_circle = ...
                        dx.^2+dy.^2 <= field_radius_mm^2;

                    if any(inside_circle)

                        star_x_now = x_candidate(inside_circle);
                        star_y_now = y_candidate(inside_circle);
                        star_catalog_index_now = ...
                            catalog_index_candidate(inside_circle);
                        star_field_id_now = ...
                            candidate_field_id(inside_circle);
                        camera_vector_star = ...
                            camera_vector_candidate(:,inside_circle);

                        star_mag_now = catalog_mag(star_catalog_index_now);
                    end
                end
            end
        end

        %% 6.6 将每颗星投影到其所属微视场的640×512像素平面
        raw_total_star_count_now = numel(star_x_now);
        raw_field_star_count_now = zeros(field_count,1);
        valid_field_star_count_now = zeros(field_count,1);
        pixel_x_now = nan(raw_total_star_count_now,1);
        pixel_y_now = nan(raw_total_star_count_now,1);
        pixel_valid_now = false(raw_total_star_count_now,1);

        if raw_total_star_count_now > 0
            raw_field_star_count_now = accumarray( ...
                star_field_id_now,1,[field_count,1]);

            [pixel_x_now,pixel_y_now] = project_stars_to_micro_fov_pixels_h4( ...
                camera_vector_star,star_field_id_now, ...
                field_center_x_mm,field_center_y_mm, ...
                front_focal_length_mm,system_focal_length_mm, ...
                detector_pixel_size_mm, ...
                detector_center_x_px,detector_center_y_px);

            % MATLAB图像坐标采用1-based坐标，像素中心按用户指定为(320,256)
            pixel_valid_now = isfinite(pixel_x_now) & isfinite(pixel_y_now) & ...
                pixel_x_now >= 1 & pixel_x_now <= detector_width_px & ...
                pixel_y_now >= 1 & pixel_y_now <= detector_height_px;

            if any(pixel_valid_now)
                valid_field_star_count_now = accumarray( ...
                    star_field_id_now(pixel_valid_now),1,[field_count,1]);
            end
        end

        % 无效像素坐标的星点不参与有效星数统计和姿态接受判断
        current_total_star_count = nnz(pixel_valid_now);
        current_invalid_star_count = ...
            raw_total_star_count_now-current_total_star_count;

        %% 6.7 判断当前姿态是否满足最少有效星点数量要求
        if current_total_star_count >= minimum_star_count

            accepted_pose_count = accepted_pose_count+1;

            attitude_all_rad(accepted_pose_count,:) = attitude_rad;
            attitude_all_deg(accepted_pose_count,:) = attitude_rad*180/pi;

            field_star_count_all(:,accepted_pose_count) = ...
                valid_field_star_count_now;
            total_star_count(accepted_pose_count) = ...
                current_total_star_count;

            raw_field_star_count_all(:,accepted_pose_count) = ...
                raw_field_star_count_now;
            raw_total_star_count_all(accepted_pose_count) = ...
                raw_total_star_count_now;
            invalid_star_count_all(accepted_pose_count) = ...
                current_invalid_star_count;

            % 保留原star_data中的全部字段，并补充像素坐标及有效性信息。
            % field_star_count/total_star_count保留原始圆形视场计数；
            % valid_field_star_count/valid_total_star_count为有效像素计数。
            star_data{accepted_pose_count} = struct( ...
                'catalog_index',star_catalog_index_now, ...
                'magnitude',star_mag_now, ...
                'x_mm',star_x_now, ...
                'y_mm',star_y_now, ...
                'field_id',star_field_id_now, ...
                'field_star_count',raw_field_star_count_now, ...
                'total_star_count',raw_total_star_count_now, ...
                'pixel_x',pixel_x_now, ...
                'pixel_y',pixel_y_now, ...
                'pixel_valid',pixel_valid_now, ...
                'valid_field_star_count',valid_field_star_count_now, ...
                'valid_total_star_count',current_total_star_count, ...
                'invalid_star_count',current_invalid_star_count);

            if mod(accepted_pose_count,50) == 0 || ...
                    accepted_pose_count == 1 || ...
                    accepted_pose_count == target_pose_count
                fprintf(['已接受姿态 %4d/%4d，有效星点数=%d，原始星点数=%d，' ...
                    '无效星点数=%d，累计尝试次数=%d\n'], ...
                    accepted_pose_count,target_pose_count, ...
                    current_total_star_count,raw_total_star_count_now, ...
                    current_invalid_star_count,attempt_count);
            end
        end

        if mod(attempt_count,show_progress_step) == 0
            fprintf('已尝试姿态数：%d，已接受：%d/%d\n', ...
                attempt_count,accepted_pose_count,target_pose_count);
        end
    end
end

%% 7. 检查是否成功生成目标数量的有效姿态
if accepted_pose_count < target_pose_count
    error(['达到最大尝试次数%d后，仅生成%d组有效姿态。' ...
        '请检查星表、视场参数或适当增大max_attempts。'], ...
        max_attempts,accepted_pose_count);
end

fprintf('\n============================================================\n');
fprintf('随机姿态生成完成\n');
fprintf('有效姿态数量           : %d\n',accepted_pose_count);
fprintf('总尝试次数             : %d\n',attempt_count);
fprintf('姿态接受率             : %.4f%%\n', ...
    100*accepted_pose_count/attempt_count);
fprintf('平均每组有效星点数     : %.4f\n',mean(total_star_count));
fprintf('最少有效星点数         : %d\n',min(total_star_count));
fprintf('最多有效星点数         : %d\n',max(total_star_count));
fprintf('无效星点总数           : %d\n',sum(invalid_star_count_all));
fprintf('============================================================\n');

%% 7.1 将1000组姿态及星点数据写入Star_data_H4_1205.m
write_star_data_script_h4( ...
    data_output_file,attitude_all_rad,attitude_all_deg, ...
    field_star_count_all,total_star_count, ...
    raw_field_star_count_all,raw_total_star_count_all, ...
    invalid_star_count_all,star_data, ...
    grid_size,field_fov_deg,field_pitch_mm, ...
    front_focal_length_mm,system_focal_length_mm, ...
    detector_pixel_size_um,detector_width_px,detector_height_px, ...
    detector_center_x_px,detector_center_y_px, ...
    detector_fov_x_deg,detector_fov_y_deg, ...
    attempt_count,random_seed);

fprintf('数据脚本已生成           : %s\n',data_output_file);

%% 7.2 将star_data及相关姿态、统计参数保存为MAT文件
% star_data作为独立变量保存，后续可直接使用：
% load('Star_data_H4_1205.mat','star_data')
% 每个star_data{k}包含星表索引、星等、原始像面坐标、视场编号、
% 640×512像素坐标、像素有效性以及各视场有效星点数量等信息。
star_data_parameters = struct( ...
    'grid_size',grid_size, ...
    'field_fov_deg',field_fov_deg, ...
    'field_pitch_mm',field_pitch_mm, ...
    'front_focal_length_mm',front_focal_length_mm, ...
    'system_focal_length_mm',system_focal_length_mm, ...
    'detector_pixel_size_um',detector_pixel_size_um, ...
    'detector_width_px',detector_width_px, ...
    'detector_height_px',detector_height_px, ...
    'detector_center_px',[detector_center_x_px,detector_center_y_px], ...
    'detector_fov_x_deg',detector_fov_x_deg, ...
    'detector_fov_y_deg',detector_fov_y_deg);

star_data_generation_info = struct( ...
    'accepted_pose_count',accepted_pose_count, ...
    'target_pose_count',target_pose_count, ...
    'minimum_valid_star_count',minimum_star_count, ...
    'attempt_count',attempt_count, ...
    'random_seed',random_seed);

save(data_output_file_mat, ...
    'star_data', ...
    'attitude_all_rad','attitude_all_deg', ...
    'field_star_count_all','total_star_count', ...
    'raw_field_star_count_all','raw_total_star_count_all', ...
    'invalid_star_count_all', ...
    'star_data_parameters','star_data_generation_info', ...
    '-v7.3');

fprintf('MAT数据文件已生成       : %s\n',data_output_file_mat);

%% 8. 输出每组姿态的基本统计信息
% 姿态矩阵单位为deg，列依次为RA、Dec、Roll。
% star_data{k}保存第k组姿态中所有落入49个圆形视场的星点信息。
% field_star_count_all(:,k)保存第k组姿态下49个视场各自的星点数量。

fprintf('\n前10组有效姿态及其星点数量：\n');
display_count = min(10,target_pose_count);
for k = 1:display_count
    fprintf(['%4d: RA=%10.5f°, Dec=%10.5f°, Roll=%10.5f°，' ...
        '星点数=%d\n'], ...
        k,attitude_all_deg(k,1),attitude_all_deg(k,2), ...
        attitude_all_deg(k,3),total_star_count(k));
end

%% 9. 根据img_show_num显示指定姿态的49个圆形选通视场图像
if ~isscalar(img_show_num) || ~isfinite(img_show_num) || ...
        fix(img_show_num) ~= img_show_num || ...
        img_show_num < 1 || img_show_num > target_pose_count
    error('img_show_num必须是1～%d之间的整数。',target_pose_count);
end

selected_index = img_show_num;
selected_attitude_deg = attitude_all_deg(selected_index,:);
selected_star_data = star_data{selected_index};

% 生成星点PSF图像，仅用于屏幕显示，不进行本地保存
image_now = render_star_map_h4( ...
    selected_star_data.x_mm, ...
    selected_star_data.y_mm, ...
    selected_star_data.magnitude, ...
    full_half_width_mm, ...
    image_size_px, ...
    psf_sigma_px);

figure_handle = figure( ...
    'Name',sprintf('Get_star_data_in_H4 - Sample %d',selected_index), ...
    'NumberTitle','off', ...
    'Color','w', ...
    'Position',[100,80,950,900]);

% 使用白色背景显示星图，星点以较暗灰度呈现
image_show = 255-image_now;
imagesc(image_show);
axis image;
set(gca,'YDir','reverse', ...
    'XTick',[],'YTick',[], ...
    'Color','w','XColor','k','YColor','k','FontSize',10);
colormap(gca,gray(256));
caxis([0,255]);
hold on;

% 绘制49个圆形选通视场边界
theta = linspace(0,2*pi,181);

for k = 1:field_count

    circle_x_mm = field_center_x_mm(k) + ...
        field_radius_mm*cos(theta);
    circle_y_mm = field_center_y_mm(k) + ...
        field_radius_mm*sin(theta);

    [circle_u,circle_v] = map_mm_to_pixel_h4( ...
        circle_x_mm,circle_y_mm, ...
        full_half_width_mm,image_size_px);

    plot(circle_u,circle_v, ...
        'Color',[0.00,0.60,0.18], ...
        'LineWidth',1.0);

    % 计算当前视场中心在显示图像中的像素位置
    [center_u,center_v] = map_mm_to_pixel_h4( ...
        field_center_x_mm(k),field_center_y_mm(k), ...
        full_half_width_mm,image_size_px);

    % 显示视场编号：按行优先编号，左上角为1，右下角为49
    if show_field_id_labels
        text(center_u,center_v-13, ...
            sprintf('%d',k), ...
            'Color',[0.00,0.25,0.75], ...
            'FontSize',8, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle');
    end

    % 仅当视场内星点数量大于0时显示数量，不显示0
    if show_field_count_labels && ...
            selected_star_data.valid_field_star_count(k) > 0
        text(center_u,center_v+7, ...
            sprintf('%d',selected_star_data.valid_field_star_count(k)), ...
            'Color',[0.80,0.05,0.05], ...
            'FontSize',8, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle');
    end
end

% 叠加有效星点；像素平面越界的星点用灰色叉号标出，但不计入有效星数
[star_u,star_v] = map_mm_to_pixel_h4( ...
    selected_star_data.x_mm,selected_star_data.y_mm, ...
    full_half_width_mm,image_size_px);

valid_star_mask = selected_star_data.pixel_valid;
if any(valid_star_mask)
    scatter(star_u(valid_star_mask),star_v(valid_star_mask),20, ...
        [0.95,0.48,0.02],'filled', ...
        'MarkerEdgeColor',[0.25,0.25,0.25]);
end
if any(~valid_star_mask)
    plot(star_u(~valid_star_mask),star_v(~valid_star_mask), ...
        'x','Color',[0.45,0.45,0.45],'LineWidth',1.2,'MarkerSize',7);
end

hold off;

xlabel('像面 x / pixel','Color','k');
ylabel('像面 y / pixel','Color','k');

title(sprintf(['样本%d：RA=%.5f°，Dec=%.5f°，Roll=%.5f°；' ...
    '有效星点=%d，原始星点=%d，无效星点=%d'], ...
    selected_index, ...
    selected_attitude_deg(1), ...
    selected_attitude_deg(2), ...
    selected_attitude_deg(3), ...
    selected_star_data.valid_total_star_count, ...
    selected_star_data.total_star_count, ...
    selected_star_data.invalid_star_count), ...
    'Color','k','FontSize',11,'Interpreter','none');

%% 10. 在640×512后端像素平面中显示所有有效星点，并标注所属视场编号
valid_star_mask = selected_star_data.pixel_valid;
valid_pixel_x = selected_star_data.pixel_x(valid_star_mask);
valid_pixel_y = selected_star_data.pixel_y(valid_star_mask);
valid_star_mag = selected_star_data.magnitude(valid_star_mask);
valid_star_field_id = selected_star_data.field_id(valid_star_mask);

detector_image_now = render_detector_star_map_h4( ...
    valid_pixel_x,valid_pixel_y,valid_star_mag, ...
    detector_width_px,detector_height_px,psf_sigma_px);

figure( ...
    'Name',sprintf('Star data on 640x512 detector - Sample %d',selected_index), ...
    'NumberTitle','off', ...
    'Color','w', ...
    'Position',[180,120,1000,760]);

imagesc(1:detector_width_px,1:detector_height_px,detector_image_now);
axis image;
set(gca,'YDir','reverse', ...
    'XLim',[0.5,detector_width_px+0.5], ...
    'YLim',[0.5,detector_height_px+0.5], ...
    'Color','w','XColor','k','YColor','k','FontSize',10);
colormap(gca,gray(256));
caxis([0,255]);
hold on;

% 标记星点中心，并在每颗星旁标注其所属微视场编号
if ~isempty(valid_pixel_x)
    scatter(valid_pixel_x,valid_pixel_y,22, ...
        [0.90,0.30,0.05],'filled', ...
        'MarkerEdgeColor',[0.15,0.15,0.15]);

    for star_index = 1:numel(valid_pixel_x)
        text(valid_pixel_x(star_index)+5, ...
            valid_pixel_y(star_index)-5, ...
            sprintf('%d',valid_star_field_id(star_index)), ...
            'Color',[0.00,0.25,0.80], ...
            'FontSize',9, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','left', ...
            'VerticalAlignment','middle', ...
            'Clipping','on');
    end
end

hold off;
xlabel('像素列 x / pixel','Color','k');
ylabel('像素行 y / pixel','Color','k');
title(sprintf(['样本%d：640×512后端像素平面；有效星点数=%d；' ...
    '每颗星旁标注所属微视场编号'], ...
    selected_index,selected_star_data.valid_total_star_count), ...
    'Color','k','FontSize',11,'Interpreter','none');

% 两幅图像均仅显示在MATLAB窗口中，不进行本地保存。

fprintf('\n当前显示姿态编号：%d\n',selected_index);
fprintf('RA   = %.8f deg\n',selected_attitude_deg(1));
fprintf('Dec  = %.8f deg\n',selected_attitude_deg(2));
fprintf('Roll = %.8f deg\n',selected_attitude_deg(3));
fprintf('圆形视场内原始星点数：%d\n', ...
    selected_star_data.total_star_count);
fprintf('像素平面内有效星点数：%d\n', ...
    selected_star_data.valid_total_star_count);
fprintf('像素平面内无效星点数：%d\n', ...
    selected_star_data.invalid_star_count);

%% ========================================================================
% 局部函数
%% ========================================================================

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

function [pixel_x,pixel_y] = project_stars_to_micro_fov_pixels_h4( ...
    camera_vectors,star_field_id,field_center_x_mm,field_center_y_mm, ...
    front_focal_length_mm,system_focal_length_mm,pixel_size_mm, ...
    center_x_px,center_y_px)
% 将前端相机坐标系中的星方向，转换为对应微视场后端像素平面坐标。
% 每个微视场中心对应自身局部坐标系的光轴，像素中心为(center_x_px,center_y_px)。
star_count = size(camera_vectors,2);
pixel_x = nan(star_count,1);
pixel_y = nan(star_count,1);

if star_count == 0
    return;
end

global_x_axis = [1;0;0];
unique_field_id = unique(star_field_id(:))';

for field_id_now = unique_field_id
    star_indices = find(star_field_id == field_id_now);

    % 该微视场中心在前端相机坐标系中的视轴方向
    field_axis = [ ...
        -field_center_x_mm(field_id_now)/front_focal_length_mm; ...
         field_center_y_mm(field_id_now)/front_focal_length_mm; ...
         1];
    field_axis = field_axis/norm(field_axis);

    % 将前端相机x轴投影到微视场切平面，定义局部横向轴
    local_x_axis = global_x_axis- ...
        dot(global_x_axis,field_axis)*field_axis;
    local_x_axis = local_x_axis/norm(local_x_axis);

    % 构造右手局部坐标系，中心视轴为局部z轴
    local_y_axis = cross(field_axis,local_x_axis);
    local_y_axis = local_y_axis/norm(local_y_axis);

    star_vectors_now = camera_vectors(:,star_indices);
    local_x = local_x_axis'*star_vectors_now;
    local_y = local_y_axis'*star_vectors_now;
    local_z = field_axis'*star_vectors_now;

    in_front = local_z > eps;
    if any(in_front)
        local_image_x_mm = -system_focal_length_mm* ...
            local_x(in_front)./local_z(in_front);
        local_image_y_mm = system_focal_length_mm* ...
            local_y(in_front)./local_z(in_front);

        pixel_x(star_indices(in_front)) = ...
            center_x_px+local_image_x_mm/pixel_size_mm;
        pixel_y(star_indices(in_front)) = ...
            center_y_px-local_image_y_mm/pixel_size_mm;
    end
end
end

function image_out = render_detector_star_map_h4( ...
    pixel_x,pixel_y,magnitude,image_width_px,image_height_px,psf_sigma_px)
% 在640×512像素平面生成白底星图，仅供显示，不写入本地文件。
image_double = 255*ones(image_height_px,image_width_px);

if isempty(pixel_x)
    image_out = uint8(image_double);
    return;
end

pixel_x = double(pixel_x(:));
pixel_y = double(pixel_y(:));
magnitude = double(magnitude(:));

relative_flux = 10.^(-0.4*(magnitude-min(magnitude)));
relative_flux = relative_flux/max(relative_flux);
amplitude = 220*relative_flux;
radius = max(2,ceil(3*psf_sigma_px));

for k = 1:numel(pixel_x)
    x0 = round(pixel_x(k));
    y0 = round(pixel_y(k));

    x1 = max(1,x0-radius);
    x2 = min(image_width_px,x0+radius);
    y1 = max(1,y0-radius);
    y2 = min(image_height_px,y0+radius);

    [dx,dy] = meshgrid((x1-x0):(x2-x0),(y1-y0):(y2-y0));
    psf = amplitude(k)*exp( ...
        -(dx.^2+dy.^2)/(2*psf_sigma_px^2));

    image_double(y1:y2,x1:x2) = max( ...
        0,image_double(y1:y2,x1:x2)-psf);
end

image_out = uint8(round(image_double));
end

function write_star_data_script_h4( ...
    file_path,attitude_all_rad,attitude_all_deg, ...
    field_star_count_all,total_star_count, ...
    raw_field_star_count_all,raw_total_star_count_all, ...
    invalid_star_count_all,star_data, ...
    grid_size,field_fov_deg,field_pitch_mm, ...
    front_focal_length_mm,system_focal_length_mm, ...
    detector_pixel_size_um,detector_width_px,detector_height_px, ...
    detector_center_x_px,detector_center_y_px, ...
    detector_fov_x_deg,detector_fov_y_deg, ...
    attempt_count,random_seed)
% 将完整数据写成可直接运行的MATLAB .m脚本。
fid = fopen(file_path,'w');
if fid < 0
    error('无法创建数据文件：%s',file_path);
end

try
    fprintf(fid,'%% 自动生成的H4星点数据文件。运行本文件即可载入变量。\n');
    fprintf(fid,'%% 数据由Get_star_data_in_H4.m生成。\n\n');
    fprintf(fid,'Star_data_H4_1205 = struct();\n');
    fprintf(fid,'Star_data_H4_1205.parameters = struct();\n');
    fprintf(fid,'Star_data_H4_1205.parameters.grid_size = %d;\n',grid_size);
    fprintf(fid,'Star_data_H4_1205.parameters.field_fov_deg = %.15g;\n',field_fov_deg);
    fprintf(fid,'Star_data_H4_1205.parameters.field_pitch_mm = %.15g;\n',field_pitch_mm);
    fprintf(fid,'Star_data_H4_1205.parameters.front_focal_length_mm = %.15g;\n',front_focal_length_mm);
    fprintf(fid,'Star_data_H4_1205.parameters.system_focal_length_mm = %.15g;\n',system_focal_length_mm);
    fprintf(fid,'Star_data_H4_1205.parameters.detector_pixel_size_um = %.15g;\n',detector_pixel_size_um);
    fprintf(fid,'Star_data_H4_1205.parameters.detector_width_px = %d;\n',detector_width_px);
    fprintf(fid,'Star_data_H4_1205.parameters.detector_height_px = %d;\n',detector_height_px);
    fprintf(fid,'Star_data_H4_1205.parameters.detector_center_px = [%d %d];\n',detector_center_x_px,detector_center_y_px);
    fprintf(fid,'Star_data_H4_1205.parameters.detector_fov_x_deg = %.15g;\n',detector_fov_x_deg);
    fprintf(fid,'Star_data_H4_1205.parameters.detector_fov_y_deg = %.15g;\n',detector_fov_y_deg);
    fprintf(fid,'Star_data_H4_1205.generation.attempt_count = %d;\n',attempt_count);
    fprintf(fid,'Star_data_H4_1205.generation.random_seed = %d;\n',random_seed);
    fprintf(fid,'\n');

    write_assignment_h4(fid,'Star_data_H4_1205.attitude_all_rad',attitude_all_rad);
    write_assignment_h4(fid,'Star_data_H4_1205.attitude_all_deg',attitude_all_deg);
    write_assignment_h4(fid,'Star_data_H4_1205.field_star_count_all',field_star_count_all);
    write_assignment_h4(fid,'Star_data_H4_1205.total_star_count',total_star_count);
    write_assignment_h4(fid,'Star_data_H4_1205.raw_field_star_count_all',raw_field_star_count_all);
    write_assignment_h4(fid,'Star_data_H4_1205.raw_total_star_count',raw_total_star_count_all);
    write_assignment_h4(fid,'Star_data_H4_1205.invalid_star_count',invalid_star_count_all);

    fprintf(fid,'Star_data_H4_1205.star_data = cell(%d,1);\n',numel(star_data));

    for sample_index = 1:numel(star_data)
        sample = star_data{sample_index};
        base = sprintf('Star_data_H4_1205.star_data{%d}',sample_index);

        fprintf(fid,'%s = struct();\n',base);
        write_assignment_h4(fid,[base '.attitude_rad'],attitude_all_rad(sample_index,:));
        write_assignment_h4(fid,[base '.attitude_deg'],attitude_all_deg(sample_index,:));

        fields_to_write = { ...
            'catalog_index','magnitude','x_mm','y_mm','field_id', ...
            'field_star_count','total_star_count','pixel_x','pixel_y', ...
            'pixel_valid','valid_field_star_count','valid_total_star_count', ...
            'invalid_star_count'};

        for field_index = 1:numel(fields_to_write)
            field_name = fields_to_write{field_index};
            write_assignment_h4(fid,[base '.' field_name],sample.(field_name));
        end
    end

    fprintf(fid,'\n%% 字段说明：pixel_valid为有效像素坐标标志；\n');
    fprintf(fid,'%% field_star_count和total_star_count为原始圆形视场计数；\n');
    fprintf(fid,'%% valid_field_star_count和valid_total_star_count为有效像素星点计数。\n');
catch write_error
    fclose(fid);
    rethrow(write_error);
end

fclose(fid);
end

function write_assignment_h4(fid,variable_name,value)
% 将数值或逻辑数组按矩阵逐行写入MATLAB脚本，避免产生超长代码行。
if isempty(value)
    fprintf(fid,'%s = [];\n',variable_name);
    return;
end

if isscalar(value)
    if islogical(value)
        fprintf(fid,'%s = logical(%d);\n',variable_name,value);
    else
        fprintf(fid,'%s = %.15g;\n',variable_name,value);
    end
    return;
end

if islogical(value)
    fprintf(fid,'%s = logical([\n',variable_name);
else
    fprintf(fid,'%s = [\n',variable_name);
end

value_double = double(value);
for row_index = 1:size(value_double,1)
    fprintf(fid,'    ');
    fprintf(fid,'%.15g ',value_double(row_index,:));
    fprintf(fid,';\n');
end
fprintf(fid,']);\n');
end

function index = build_catalog_index_h4(catalog_vector,step_deg)
% 按赤经、赤纬建立星表网格索引。
n_ra = round(360/step_deg);
n_dec = round(180/step_deg);

ra_deg = mod(atan2d(catalog_vector(:,2), ...
    catalog_vector(:,1)),360);
dec_deg = asind(max(-1,min(1,catalog_vector(:,3))));

ra_bin = min(max(floor(ra_deg/step_deg)+1,1),n_ra);
dec_bin = min(max(floor((dec_deg+90)/step_deg)+1,1),n_dec);

cell_id = (dec_bin-1)*n_ra+ra_bin;
[cell_id_sorted,sort_order] = sort(cell_id);

cell_count = accumarray(cell_id_sorted,1,[n_ra*n_dec,1]);
cell_start = [1;cumsum(cell_count(1:end-1))+1];

index = struct( ...
    'step_deg',step_deg, ...
    'n_ra',n_ra, ...
    'n_dec',n_dec, ...
    'sorted_catalog_index',sort_order, ...
    'cell_count',cell_count, ...
    'cell_start',cell_start);
end

function candidate_index = query_catalog_index_h4( ...
    index,ra_center_deg,dec_center_deg,radius_deg)
% 查询指定姿态中心附近球面角半径内的星表候选星。
step = index.step_deg;
n_ra = index.n_ra;
n_dec = index.n_dec;

dec_low = max(-90,dec_center_deg-radius_deg-step);
dec_high = min(90,dec_center_deg+radius_deg+step);

dec_bin_low = max(1,floor((dec_low+90)/step)+1);
dec_bin_high = min(n_dec,floor((dec_high+90)/step)+1);
dec_bins = dec_bin_low:dec_bin_high;

% 搜索区域接近天极时，检索全部赤经区间
if abs(dec_center_deg)+radius_deg+step >= 90
    ra_bins = 1:n_ra;
else
    cos_dec = max(cosd(dec_center_deg),eps);
    ra_half_width = asind(min(1, ...
        sind(radius_deg+step)/cos_dec))+step;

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

        candidate_index(write_position: ...
            write_position+count_now-1) = source_index;

        write_position = write_position+count_now;
    end
end
end

function X = normalize_rows_h4(X)
% 将星表方向矢量归一化。
X = double(X);
row_norm = sqrt(sum(X.^2,2));

if any(row_norm < eps) || any(~isfinite(row_norm))
    error('星表方向矢量中存在零向量或非有限值。');
end

X = X./row_norm;
end

function file_path = locate_catalog_file_h4(file_name,root_dir)
% 优先在程序目录查找星表，再在当前目录及其子目录中查找。
file_path = '';

folder_list = {root_dir,pwd,fileparts(root_dir)};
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

function image_out = render_star_map_h4( ...
    x_mm,y_mm,mag,half_width_mm,image_size_px,psf_sigma_px)
% 根据星点像面位置和星等生成仅用于显示的灰度星图。
image_double = zeros(image_size_px,image_size_px);

if isempty(x_mm)
    image_out = uint8(image_double);
    return;
end

[u,v] = map_mm_to_pixel_h4( ...
    x_mm,y_mm,half_width_mm,image_size_px);

mag = double(mag(:));
flux = 10.^(-0.4*(mag-min(mag)));
flux = flux/max(flux);
amplitude = 240*flux;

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

function [u,v] = map_mm_to_pixel_h4( ...
    x_mm,y_mm,half_width_mm,image_size_px)
% 将前端像面mm坐标转换为图像像素坐标。
u = 1+(double(x_mm)+half_width_mm)./ ...
    (2*half_width_mm)*(image_size_px-1);

v = 1+(half_width_mm-double(y_mm))./ ...
    (2*half_width_mm)*(image_size_px-1);
end
