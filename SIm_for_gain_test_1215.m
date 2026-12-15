%% 空场筛选后的选通视场增益测试（先运行 Sim_for_one_test_1210.m）
% 只读输入，仅在工作区保留结果并显示真实星图。需 Statistics and Machine Learning Toolbox。
% 候选按 filtered_pose_result 中的顺序排列，original_id 对应筛选前编号。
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

%% 逐候选重投影。仅用有效像素，星等与边缘系数共同近似单星有效检出率
% p_hit(q,j) = 1 - prod_i(1-P_qij)，假设各星独立检出，不计假星。
p_hit = zeros(N,field_count);
for q = 1:N
    [counts,stars] = predict_catalog_field_occupancy_1210(R_set(:,:,q),projection_args{:});
    if any(counts ~= stage.candidate_predicted_field_star_count(original_id(q),:)')
        error('原候选 %d 重投影星数与1210结果不符，请检查星表和参数。',original_id(q));
    end
    valid = stars.pixel_valid;
    j = stars.field_id(valid);
    if isempty(j), continue; end
    rho = hypot(stars.x_mm(valid)-field_center_x_mm(j), ...
                stars.y_mm(valid)-field_center_y_mm(j))/field_radius_mm;
    edge = 1-(1-edge_floor)*max(0,(rho-edge_start)/(1-edge_start)).^2;
    p = edge./(1+exp((stars.magnitude(valid)-mag50)/mag_scale));
    p_hit(q,:) = 1-accumarray(j,1-p,[field_count,1],@prod,1)';
end

%% 按互信息排序，假定保留的候选等概率，所有视场的开启成本一致
fprintf('空场筛选后剩余 %d 个候选，尚有 %d 个未扫描视场。\n',N,numel(remaining));
gain_table = table();
next_field_id = [];
if_hit = [];
if_empty = [];
prior = ones(N,1)/max(N,1);
if N==0
    fprintf('无剩余候选，请复核双星匹配与空场筛选中的漏检。\n');
elseif isempty(remaining)
    fprintf('所有视场已扫描，需利用已有星点验证姿态。\n');
else
    gain_table = rank_fields(prior,p_hit,remaining);
    next_field_id = choose_field(gain_table);
    if isempty(next_field_id)
        fprintf('所有未扫描视场的二值增益均为零，建议用星点位置验证候选。\n');
    else
        fprintf('建议下一步开启 %d 号视场，增益 %.5f bit，预计检出概率 %.2f%%。\n', ...
            next_field_id,gain_table.Gain_bit(1),100*gain_table.P_hit(1));
        if gain_table.Gain_bit(1)<=1e-12
            fprintf('二值观测无法进一步区分候选，按检出概率选择验证视场。\n');
        end
        % 两个分支只假设是否检出，尚未使用新星的实测坐标。
        rest = remaining(remaining~=next_field_id);
        L = p_hit(:,next_field_id);
        if_hit = update_branch(prior,L,p_hit,rest,original_id, ...
            '若检出星点，提取质心并与候选重投影匹配，用新增星点验证姿态');
        if_empty = update_branch(prior,1-L,p_hit,rest,original_id, ...
            '若未检出，按漏检概率降低预测有星的候选权重');
    end
end

%% 真实姿态只在决策完成后使用，不参与增益计算
true_attitude_deg = double(stage.true_attitude_deg);
R_true = attitude_to_rotation_h4(deg2rad(true_attitude_deg));
[true_counts,true_stars] = predict_catalog_field_occupancy_1210(R_true,projection_args{:});
if ~isempty(next_field_id)
    fprintf('真值核对：%d 号视场内有 %d 颗像素有效星，实际检出还受漏检影响。\n', ...
        next_field_id,true_counts(next_field_id));
end
show_true_map(true_stars,true_attitude_deg,field_count,field_center_x_mm, ...
    field_center_y_mm,field_radius_mm,front_focal_length_mm*tand(7/2),1024,1.15,true,true);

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
if ~isempty(t) && t.P_hit(1)>0
    id = t.FieldID(1);
end
end

function b = update_branch(w,L,P,ids,original_id,description)
% 贝叶斯更新。每个分支均从同一先验出发，且排除本轮已选视场。
joint = w.*L;
b.probability = sum(joint);
b.posterior = [];
b.next_field_id = [];
b.gain_table = table();
fprintf('%s。',description);
if b.probability<=0
    fprintf('该观测与模型矛盾，请检查假星、漏检和候选集。\n');
    return;
end
post = joint/b.probability;
b.posterior = table(original_id,post,'VariableNames',{'OriginalID','Weight'});
b.gain_table = rank_fields(post,P,ids);
b.next_field_id = choose_field(b.gain_table);
if isempty(ids)
    fprintf('已无未扫描视场，转入姿态验证。\n');
elseif isempty(b.next_field_id)
    fprintf('其余视场均无预测可检出星，请复核已有观测。\n');
elseif b.gain_table.Gain_bit(1)==0
    fprintf('仅凭有无星已无法区分，建议开启 %d 号视场验证位置。\n',b.next_field_id);
else
    fprintf('仅按有无星更新后，建议再开 %d 号视场（%.5f bit）。\n', ...
        b.next_field_id,b.gain_table.Gain_bit(1));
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
