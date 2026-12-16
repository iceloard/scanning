clc;
clear;
close all;

%% Simulation_for_all_new3
% =========================================================================
% 在相同星图、质心误差及星等误差下比较12种选通策略，每档默认1000组。
% 1. 沿用new2的七种基准，复算共享投影以保证同一次运行内的配对计时。
% 2. 新增自适应多步、联合覆盖、加权位置区分、渐进重投影、自适应星等。
% 3. 渐进法从原始双星候选独立分批投影，不读取完整投影或真实星号。
%    发现新星后，先以弦长必要条件筛查未投影候选，再逐一验证剩余候选。
% 4. 正确率和计算时间统计全部样本，开启数及串行采集估时统计共同正确样本。
% 5. 保存三档结果供 img_for_simulation_for_all 显示。自检模式不需要外部数据。
% =========================================================================
%% 1. 参数设置
self_test_only = false;
test_position_gain();
test_new2();
test_new3();
if self_test_only
    fprintf('new2及new3选场自检通过。\n');
    return;
end
batch_clock = tic;
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir), root_dir = pwd; end
sample_count = 1000;
sigma_list = [0.5 1 1.5];
seed = 1209;
noise_mag = 0.5; % 单星H星等测量误差标准差（mag）
validateattributes(noise_mag,{'numeric'},{'real','scalar','finite','positive'});
cfg.mag_sigma = noise_mag;
cfg.opt = struct('low',0.1,'high',0.3,'lambda',0.5,'alpha',0.7, ...
    'scale',sqrt(2),'batch',32,'field_ms',[10 20 50 100]);
% scale乘以质心噪声作为预测位置相似度的近似标准差，单位为像素。
validateattributes(cfg.opt.batch,{'numeric'},{'scalar','integer','positive'});
assert(cfg.opt.low>=0 && cfg.opt.high>cfg.opt.low && cfg.opt.high<=1 && ...
    cfg.opt.alpha>=0 && cfg.opt.alpha<=1 && cfg.opt.scale>0 && cfg.opt.lambda>=0);
cfg.mag_seed = seed+1;
cfg.top_k = 8; % 多步预测备选视场数
cfg.horizon = 3; % 最大预测步数 1~3
cfg.miss_cost = 1; % 末步仍未检出的附加代价，单位为一次开启
assert(isfinite(cfg.mag_sigma) && cfg.mag_sigma>0 && ismember(cfg.horizon,1:3) && ...
    cfg.top_k>=cfg.horizon && cfg.top_k<=49 && cfg.top_k==fix(cfg.top_k) && ...
    isfinite(cfg.miss_cost) && cfg.miss_cost>=0,'请检查星等和多步预测参数。');
progress_step = 50;  % 每档每完成50组刷新一次进度，逐组结果保存在MAT文件中
stop_count = 4;
response = [4.0 0.35 0.80 0.50]; % H星等50%检出点、宽度、边缘起点、边界系数
result_stem = sprintf('Simulation_for_all_results_new3_%gmag',noise_mag);
out_file = fullfile(root_dir,[result_stem '.mat']);
input_file = locate_file_one_test_1210('GET_atti_in_2_star_candidates.mat',root_dir);
data = load(input_file,'noisy_star_data','attitude_all_deg','star_data_parameters');
assert(numel(data.noisy_star_data)>=sample_count && size(data.attitude_all_deg,1)>=sample_count, ...
    '双星文件中的数据组数不足。');
catalog_file_name = '2Mass_uniform_H4_IN10_20260706.mat';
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
ray_args = {field_center_x_mm,field_center_y_mm,front_focal_length_mm, ...
    system_focal_length_mm,pixel_size_mm,detector_center_px};
cfg.projection = projection_args;
cfg.ray = ray_args;
cfg.response = response;
cfg.stop = stop_count;
cfg.pitch = pixel_size_mm;
cfg.focal = system_focal_length_mm;
cfg.width = detector_width_px;
cfg.height = detector_height_px;
cfg.V = catalog_vectors;
cfg.mag = catalog_mag;
% 任意阵列内星对角距不超过两倍检索半径，另留噪声及搜索门限余量。
fprintf('建立H4星对角距索引...\n');
pair_index = build_index(catalog_vectors,catalog_searcher,2*catalog_search_radius_deg+0.1);
setup_s = toc(batch_clock);
total_trials = numel(sigma_list)*sample_count;
groups = cell(1,3);
for group_id = 1:3
    group_clock = tic;
    sigma = sigma_list(group_id);
    cfg.sigma = sigma;
    cfg.position_gate_px = 5*sigma; % 用于预测位置相容性，独立于实际定姿残差判定
    cfg.tol = 3*sqrt(2)*atand(sigma*cfg.pitch/cfg.focal);
    cfg.gate = 2*sin(atan(5*sigma*cfg.pitch/cfg.focal)/2);
    % 共用标准正态样本以便配对比较，分别缩放，绝不累加前一档噪声。
    cfg.mag_stream = RandStream('mt19937ar','Seed',cfg.mag_seed);
    stream = RandStream('mt19937ar','Seed',seed);
    done = (group_id-1)*sample_count;
    msg = sprintf('%d/%d  |  %d/%d  (%5.1f%%)',0,sample_count,done,total_trials,100*done/total_trials);
    fprintf('噪声 %.1f px  本档 / 总进度  %s',sigma,msg);
    progress_len = length(msg);
    rows = cell(sample_count,1);
    for k = 1:sample_count
        r = run_case(data.noisy_star_data{k},double(data.attitude_all_deg(k,:)),cfg,pair_index,stream);
        r.index = k;
        rows{k} = r;
        if mod(k,progress_step)==0 || k==sample_count
            done = (group_id-1)*sample_count+k;
            msg = sprintf('%d/%d  |  %d/%d  (%5.1f%%)',k,sample_count,done,total_trials,100*done/total_trials);
            fprintf('%s%s',repmat(char(8),1,progress_len),msg);
            progress_len = length(msg);
            if k==sample_count, fprintf('\n'); end
            drawnow limitrate;
        end
    end
    G = struct();
    G.opt = cfg.opt;
    G.sigma_px = sigma;
    G.detector_sigma_mm = sigma*pixel_size_mm;
    G.pair_tolerance_deg = cfg.tol;
    G.fit_gate_px = 5*sigma;
    G.position_gate_px = cfg.position_gate_px;
    G.seed = seed;
    G.noise_mag = noise_mag;
    G.mag_sigma = cfg.mag_sigma;
    G.mag_seed = cfg.mag_seed;
    G.top_k = cfg.top_k;
    G.horizon = cfg.horizon;
    G.miss_cost = cfg.miss_cost;
    G.stop_count = stop_count;
    G.response = response;
    G.star_data_parameters = star_data_parameters;
    G.cases = vertcat(rows{:});
    A = [G.cases.gain]; B = [G.cases.serial];
    G.comparison = table((1:sample_count)',vertcat(G.cases.true_deg), ...
        vertcat(A.final_deg),vertcat(A.delta_arcsec),[A.error_arcsec]',[A.correct]', ...
        vertcat(B.final_deg),[B.error_arcsec]',[B.correct]',[A.open_count]',[B.open_count]', ...
        [G.cases.saved_full]',[G.cases.saved_serial]',[A.compute_s]',[B.compute_s]', ...
        'VariableNames',{'Index','True_deg','Gain_deg','Delta_arcsec','Error_arcsec','Correct', ...
        'Serial_deg','SerialError_arcsec','SerialCorrect','GainOpen','SerialOpen', ...
        'SavedFull','SavedSerial','Gain_s','Serial_s'});
    G.summary = summarize_group(G.cases);
    G.paired = compare_methods(G.cases,cfg.opt);
    G.summary.wall_s = toc(group_clock);
    groups{group_id} = G;

end
result_05px = groups{1};
result_10px = groups{2};
result_15px = groups{3};
batch_summary.noise_mag = noise_mag;
batch_summary.setup_s = setup_s;
batch_summary.input_file = input_file;
batch_summary.catalog_file = catalog_file;
batch_summary.wall_before_save_s = toc(batch_clock);
batch_summary.gain_compute_s = sum(cellfun(@(g) g.summary.gain_compute_s,groups));
batch_summary.n_trials = 3*sample_count;
if isfile(out_file)
    backup = fullfile(root_dir,[result_stem '_' datestr(now,'yyyymmdd_HHMMSSFFF') '.mat']);
    copyfile(out_file,backup);
end
save(out_file,'result_05px','result_10px','result_15px','batch_summary','-v7.3');
wall_with_save_s = toc(batch_clock);
fprintf('\n================ 最终分析 ================\n');
for j = 1:numel(groups)
    report_group(groups{j});
end
fprintf('\n%d 次测试，多步法计算合计 %.3f s，保存前总耗时 %.3f s，含保存 %.3f s。\n结果文件 %s\n', ...
    batch_summary.n_trials,batch_summary.gain_compute_s,batch_summary.wall_before_save_s,wall_with_save_s,out_file);

function report_group(G)
D = G.paired;
fprintf('\n--- %.1f px，星等噪声 %.2f mag，%d 组，耗时 %.3f s ---\n', ...
    G.sigma_px,G.mag_sigma,numel(G.cases),G.summary.wall_s);
fprintf('平均初始化分项（ms） 星对查询 %.3f，TRIAD %.3f，初始重投影 %.3f，空场判断 %.3f\n',D.mean_init_ms);
fprintf('各法共同正确 %d 组，初始两星且均找到第三星 %d 组。无适用样本时为 NaN。\n', ...
    D.common_n,nnz(D.third_mask));
fprintf('方法 | 正确率(%%) | 平均总开启 | 追加开启 | 获取第三星 | 策略耗时(ms) | 含初始化(ms)\n');
for k = 1:numel(D.methods)
    fprintf('%s | %.2f | %.3f | %.3f | %.3f | %.3f | %.3f\n',D.methods{k}, ...
        D.success_pct(k),D.mean_open(k),D.mean_additional(k),D.mean_third(k), ...
        D.mean_policy_ms(k),D.mean_compute_ms(k));
end
fprintf('渐进法对比联合加权，初始候选累计少投影 %.2f%%，平均计算时间减少 %+.2f%%，开启顺序或匹配结果不同 %d 组。\n', ...
    D.projection_saved_pct,D.time_saved_pct,D.mismatch_n);
fprintf('新方法 | 相对顺序扫描追加开启降幅(%%) | 相对联合加权平均少开 | 少开/持平/多开(%%)\n');
for j = 7:numel(D.methods)-1
    fprintf('%s | %.2f | %+.3f | %.1f / %.1f / %.1f\n',D.methods{j},D.saved_pct(j), ...
        D.mean_additional(2)-D.mean_additional(j),D.vs_joint_pct(j,:));
end
fprintf('多步预测相对完整遍历平均少开 %.3f 个（全部样本）。\n',G.summary.saved_full_mean);
print_time('多步预测检出新星至下次选场',G.summary.hit_ms);
print_time('多步预测未检出至下次选场',G.summary.empty_ms);
end

function db = build_index(V,tree,max_angle)
% 只存一份无序星对，查询时恢复两种有序匹配。
blocks = cell(ceil(size(V,1)/1024),1);
for b = 1:numel(blocks)
    ids = ((b-1)*1024+1:min(b*1024,size(V,1)))';
    nbr = rangesearch(tree,V(ids,:),2*sind(max_angle/2)+1e-12);
    left = repelem(ids,cellfun(@numel,nbr(:)));
    nbr = cellfun(@(v) v(:),nbr(:),'UniformOutput',false);
    right = vertcat(nbr{:});
    mask = right>left;
    blocks{b} = [left(mask) right(mask)];
end
pairs = vertcat(blocks{:});
dots = sum(V(pairs(:,1),:).*V(pairs(:,2),:),2);
[db.angle,idx] = sort(acosd(max(-1,min(1,dots))));
db.pairs = pairs(idx,:);
assert(~isempty(db.angle),'星对索引为空。');
end

function ix = lower_bound(a,x)
lo = 1; hi = numel(a)+1;
while lo<hi
    mid = floor((lo+hi)/2);
    if a(mid)<x
        lo = mid+1;
    else
        hi = mid;
    end
end
ix = lo;
end

function r = run_case(s,truth,c,db,stream)
f = double(s.field_id(:));
x = double(s.pixel_x_original(:)); y = double(s.pixel_y_original(:));
valid = logical(s.pixel_valid(:)) & f>=1 & f<=49 & f==fix(f) & ...
    x>=1 & x<=c.width & y>=1 & y<=c.height;
dx = zeros(size(x)); dy = zeros(size(y));
dx(valid) = c.sigma*randn(stream,nnz(valid),1);
dy(valid) = c.sigma*randn(stream,nnz(valid),1);
xn = x+dx; yn = y+dy;
seen = valid & xn>=1 & xn<=c.width & yn>=1 & yn<=c.height;
[~,x0,y0] = pixel_to_camera_vector_h4(x,y,f,valid,c.ray{:});
[~,x1,y1] = pixel_to_camera_vector_h4(xn,yn,f,seen,c.ray{:});
r.true_deg = truth;
r.noise.source_index = find(valid);
r.noise.field_id = f(valid);
r.noise.delta_px = [dx(valid) dy(valid)];
r.noise.delta_detector_mm = r.noise.delta_px*c.pitch;
r.noise.delta_front_mm = [x1(valid)-x0(valid) y1(valid)-y0(valid)];
r.noise.noisy_front_mm = [reshape(double(s.x_mm_original(valid)),[],1) reshape(double(s.y_mm_original(valid)),[],1)] + r.noise.delta_front_mm;
r.noise.valid_after_noise = seen(valid);
% 所有原始星点各加一次独立的高斯星等误差。像素越界的星仍保留记录，不参与观测。
% 独立随机流保证三个版本和三档质心噪声共用同一组星等误差，不改变像素噪声序列。
mag0 = double(s.magnitude(:));
assert(numel(mag0)==numel(f) && all(isfinite(mag0)),'原始星等缺失或无效。');
r.noise.delta_mag_all = c.mag_sigma*randn(c.mag_stream,numel(f),1);
r.noise.observed_mag_all = mag0+r.noise.delta_mag_all;
% 以下两个字段与 source_index 和 delta_px 对齐，兼容原有有效星点索引。
r.noise.delta_mag = r.noise.delta_mag_all(valid);
r.noise.observed_mag = r.noise.observed_mag_all(valid);
obs = [f(seen) xn(seen) yn(seen) r.noise.observed_mag_all(seen)];
clock0 = tic;
fields = unique(obs(:,1));
if numel(fields)<2
    last = 49;
else
    last = fields(2);
end
start_rows = find(obs(:,1)<=last);
initial = obs(start_rows,:);
r.initial_fields = 1:last;
r.empty_fields = setdiff(1:last,initial(:,1));
r.initial_stars = size(initial,1);
rays = pixel_to_camera_vector_h4(initial(:,2),initial(:,3),initial(:,1), ...
    true(size(initial,1),1),c.ray{:});
prefix_s = toc(clock0);
[R,pairs,P,cache,r.n_raw,r.n_after_empty,r.init_ms] = initialize(initial(:,1),rays,r.empty_fields,c,db);
r.n_initial = size(pairs,1);
r.shared_s = toc(clock0);
c.initial_mag = initial(:,4);
a = scan(6,last,start_rows,obs,rays,R,pairs,P,cache,c);
joint = scan(5,last,start_rows,obs,rays,R,pairs,P,cache,c);
angular = scan(4,last,start_rows,obs,rays,R,pairs,P,cache,c);
uniform = scan(3,last,start_rows,obs,rays,R,pairs,P,cache,c);
position = scan(2,last,start_rows,obs,rays,R,pairs,P,cache,c);
old = scan(1,last,start_rows,obs,rays,R,pairs,P,cache,c);
b = scan(0,last,start_rows,obs,rays,R,pairs,P,cache,c);
adaptive = scan(7,last,start_rows,obs,rays,R,pairs,P,cache,c);
coverage = scan(8,last,start_rows,obs,rays,R,pairs,P,cache,c);
distinct = scan(9,last,start_rows,obs,rays,R,pairs,P,cache,c);
magadapt = scan(10,last,start_rows,obs,rays,R,pairs,P,cache,c);
% 渐进法只共享观测射线。初始多星需额外匹配和去重，直接走完整联合加权。
if r.initial_stars==2 && last<49
    tpartial = tic;
    [T,B,prob,maps] = initialize(initial(:,1),rays,r.empty_fields,c,db,true);
    partial_s = prefix_s+toc(tpartial);
    c.empty = r.empty_fields;
    if isempty(B)
        progressive = scan(5,last,start_rows,obs,rays,T,B,prob,maps,c);
        progressive.projected = 0; progressive.first_projected = 0;
    else
        progressive = scan(11,last,start_rows,obs,rays,T,B,prob,maps,c);
    end
else
    progressive = joint;
    progressive.projected = r.n_raw;
    progressive.first_projected = r.n_raw;
    partial_s = r.shared_s;
end
% 真值仅在所有决策结束后用于评价。

true_ids = double(s.catalog_index(seen));
R0 = attitude_to_rotation_h4(deg2rad(truth));
r.adaptive = evaluate(adaptive,truth,R0,true_ids,r.shared_s);
r.coverage = evaluate(coverage,truth,R0,true_ids,r.shared_s);
r.distinct = evaluate(distinct,truth,R0,true_ids,r.shared_s);
r.magadapt = evaluate(magadapt,truth,R0,true_ids,r.shared_s);
r.progressive = evaluate(progressive,truth,R0,true_ids,partial_s);
r.gain = evaluate(a,truth,R0,true_ids,r.shared_s);
r.joint = evaluate(joint,truth,R0,true_ids,r.shared_s);
r.angular = evaluate(angular,truth,R0,true_ids,r.shared_s);
r.uniform = evaluate(uniform,truth,R0,true_ids,r.shared_s);
r.position = evaluate(position,truth,R0,true_ids,r.shared_s);
r.binary = evaluate(old,truth,R0,true_ids,r.shared_s);
r.saved_binary = old.open_count-a.open_count;
r.serial = evaluate(b,truth,R0,true_ids,r.shared_s);
r.saved_full = 49-r.gain.open_count;
r.saved_serial = r.serial.open_count-r.gain.open_count;
r.saved_full_pct = 100*r.saved_full/49;
r.saved_serial_pct = 100*r.saved_serial/r.serial.open_count;
end

function [R,pairs,P,cache,nraw,nafter,init_ms] = initialize(f,rays,empty,c,db,defer)
% 枚举前两个非空视场的所有跨场星对。若有额外星点，则验证并按观测顺序去重。
m = numel(f);
R = zeros(3,3,0); pairs = zeros(0,m);
P = zeros(0,49); cache = cell(0,1);
nraw = 0; nafter = 0;
init_ms = zeros(1,4); % 双星查询、TRIAD、初始重投影、空场判断，单位ms
fields = unique(f);
if numel(fields)<2, return; end
for i = find(f==fields(1))'
    for j = find(f==fields(2))'
        tick_init = tic;
        a = acosd(max(-1,min(1,dot(rays(i,:),rays(j,:)))));
        if a<0.05, continue; end
        lo = lower_bound(db.angle,a-c.tol-1e-12);
        hi = lower_bound(db.angle,a+c.tol+1e-12)-1;
        init_ms(1) = init_ms(1)+1000*toc(tick_init);
        if hi<lo, continue; end
        B = db.pairs(lo:hi,:);
        B = [B;B(:,[2 1])];
        nraw = nraw+size(B,1);
        tick_init = tic;
        T = triad_candidate_attitudes_two_star(c.V(B(:,1),:),c.V(B(:,2),:),rays(i,:),rays(j,:));
        init_ms(2) = init_ms(2)+1000*toc(tick_init);
        tick_init = tic;
        if nargin>=6 && defer
            assert(m==2);
            R = T; pairs = B;
            if i>j, pairs = B(:,[2 1]); end
            return;
        end
        [prob,maps] = project_set(T,c.projection,c.response);
        init_ms(3) = init_ms(3)+1000*toc(tick_init);
        tick_init = tic;
        keep = cellfun(@(s) ~any(s.valid_field_star_count(empty)>0),maps);
        init_ms(4) = init_ms(4)+1000*toc(tick_init);
        nafter = nafter+nnz(keep);
        if ~any(keep), continue; end
        T = T(:,:,keep); B = B(keep,:); maps = maps(keep); prob = prob(keep,:);
        order = [i j];
        for id = fields(:)'
            extra = setdiff(find(f==id)',order,'stable');
            if isempty(extra), continue; end
            order = [order extra(:)'];
            [~,T,B] = match_and_fit(rays(order,:),B,maps,id,c.V,c.gate);
            if isempty(B), break; end
            [prob,maps] = project_set(T,c.projection,c.response);
        end
        if isempty(B), continue; end
        [~,inv_order] = sort(order);
        pairs = [pairs;B(:,inv_order)];
        R = cat(3,R,T);
        P = [P;prob];
        cache = [cache;maps];
    end
end
if ~isempty(pairs)
    [pairs,ix] = unique(pairs,'rows','stable');
    R = R(:,:,ix); P = P(ix,:); cache = cache(ix);
end
end

function a = scan(mode,last,rows,obs,rays,R,pairs,P,cache,c)
% 所有方法使用相同观测。渐进法延迟部分初始投影，未验证候选不计作已排除。
start = tic;
remaining = (last+1:49)';
history = zeros(0,6);
w = ones(size(pairs,1),1);
pending = mode==11;
if pending
    L = pending_set(R,pairs,rays,c.empty,c);
    R = zeros(3,3,0); pairs = zeros(0,2); w = zeros(0,1);
    [L,R,pairs,P,cache,w] = extend_set(L,R,pairs,P,cache,w,remaining,rays,c,false);
    a.first_projected = L.used;
    pending = L.done<numel(L.order);
elseif mode>=4 && numel(w)>1 && numel(rows)<c.stop && ~isempty(remaining)
    w = candidate_weights(pairs,rays,c,mode>=5,mode==10);
end
model = {};
if mode==9, model = cache; end
active = (1:numel(w))';
if mode==2 && numel(w)>1 && numel(rows)<c.stop && ~isempty(remaining)
    model = position_model(cache,remaining,c.position_gate_px);
end
[id,g] = decide(mode,remaining,w,P,numel(rows),c,model,active);
a.first_decision_ms = toc(start)*1000;
while isfinite(id)
    added = find(obs(:,1)==id);
    tick = tic;
    remaining(remaining==id) = [];
    if ~isempty(added)
        rows = [rows;added];
        fresh = pixel_to_camera_vector_h4(obs(added,2),obs(added,3),obs(added,1), ...
            true(numel(added),1),c.ray{:});
        rays = [rays;fresh];
        if pending
            [L,R,pairs,P,cache,w] = extend_set(L,R,pairs,P,cache,w,remaining,rays,c,true);
            pending = false;
        end
        [keep,R,pairs] = match_and_fit(rays,pairs,cache,id,c.V,c.gate);
        if mode==3
            w = w(keep); % 等权基线始终不加权
        else
            w = w(keep).*P(keep,id);
        end
        [P,cache] = project_set(R,c.projection,c.response);
    else
        keep = cellfun(@(s) s.valid_field_star_count(id)==0,cache);
        w = w(keep);
        R = R(:,:,keep); pairs = pairs(keep,:);
        P = P(keep,:); cache = cache(keep);
        if pending
            L.empty = [L.empty(:);id];
            L.active = L.active(keep);
            [L,R,pairs,P,cache,w] = extend_set(L,R,pairs,P,cache,w,remaining,rays,c,false);
            pending = L.done<numel(L.order);
        end
    end
    if mode==9, model = cache; end
    if mode==2
        if isempty(added)
            active = active(keep);
        elseif numel(w)>1 && numel(rows)<c.stop && ~isempty(remaining)
            active = (1:numel(w))';
            model = position_model(cache,remaining,c.position_gate_px);
        end
    end
    [next,gn] = decide(mode,remaining,w,P,numel(rows),c,model,active);
    ms = toc(tick)*1000;
    history(end+1,:) = [id g numel(added) size(pairs,1) next ms];
    if pending, history(end,4) = NaN; end % 未完成筛选时未知准确剩余数
    id = next; g = gn;
end
a.policy_s = toc(start);
if mode==11
    assert(~pending,'仍有未验证的候选姿态。');
    a.projected = L.used;
end
a.history = history;
a.open_order = [1:last history(:,1)'];
a.open_count = numel(a.open_order);
assert(numel(unique(a.open_order))==a.open_count && a.open_count<=49, ...
    '存在重复或越界开启的视场。');
a.rows = rows; a.R = R; a.catalog_ids = pairs;
a.n_stars = numel(rows);
a.additional = size(history,1);
a.third_step = NaN; % 初始已获得三颗时为0，结束时未获得第三颗为NaN
n0 = numel(rows)-sum(history(:,3));
if n0>=3
    a.third_step = 0;
elseif a.n_stars>=3
    a.third_step = find(n0+cumsum(history(:,3))>=3,1);
end
a.n_candidates = size(pairs,1);
a.hit_ms = history(history(:,3)>0 & isfinite(history(:,5)),6);
a.empty_ms = history(history(:,3)==0 & isfinite(history(:,5)),6);
a.terminal_ms = sum(history(~isfinite(history(:,5)),6));
end

function [id,g] = decide(mode,remaining,w,P,n,c,model,active)
id = NaN; g = NaN;
if numel(w)<=1 || n>=c.stop || isempty(remaining), return; end
if mode>=7 && mode<=9
    [id,g] = new_decision(mode,remaining,w,P,model,c);
elseif mode>=3
    [id,g] = choose_detection(remaining,w,P,mode==6,c);
elseif mode==2
    [id,g] = position_gain(remaining,w,P,model,active);
elseif mode==1
    t = rank_fields(w/sum(w),P,remaining);
    id = t.FieldID(1); g = t.Gain_bit(1);
else
    id = remaining(1);
end
end

function [w,loss] = candidate_weights(pairs,rays,c,use_mag,adapt)
% 使用同一个观测星对，避免将共享星点的角距当作独立观测重复计权。
[i,j] = find(triu(true(size(rays,1)),1));
cosines = sum(rays(i,:).*rays(j,:),2);
[cos_obs,k] = min(cosines);
catalog_cos = sum(c.V(pairs(:,i(k)),:).*c.V(pairs(:,j(k)),:),2);
residual = acosd(max(-1,min(1,cos_obs)))-acosd(max(-1,min(1,catalog_cos)));
% c.tol 对应3倍双星角距标准差。
loss = (residual/(c.tol/3)).^2;
if use_mag
    % 消去共同星等偏置。两星时等价于星等差残差除以 sqrt(2)*mag_sigma。
    dm = reshape(c.mag(pairs(:)),size(pairs))-c.initial_mag(:)';
    magloss = sum((dm-mean(dm,2)).^2,2)/c.mag_sigma^2;
    if nargin>=5 && adapt
        % 用两类似然的相对信息量调节权重，总系数固定为2。
        ia = information_weight(loss); im = information_weight(magloss);
        beta = (im+eps)/(ia+im+2*eps);
        loss = 2*((1-beta)*loss+beta*magloss);
    else
        loss = loss+magloss;
    end
end
w = exp(max(-600,-0.5*(loss-min(loss))));
w = w/sum(w);
end

function [id,g] = choose_detection(ids,w,P,plan,c)
% 按候选条件独立的检出模型估计连续未检出的联合概率。
% 选场评分采用检出概率，硬空场筛选仍使用原仿真的像素有效星点。
ids = ids(:);
w = w(:)/sum(w);
hit = P(:,ids)'*w;
ranked = sortrows([ids hit],[-2 1]);
id = ranked(1,1); g = ranked(1,2);
if ~plan || c.horizon==1 || numel(ids)==1, return; end
top = ranked(1:min(c.top_k,numel(ids)),1);
m = numel(top);
h = min(c.horizon,m);
Q = 1-P(:,top);
q1 = Q'*w;
q2 = Q'*(w.*Q);
% 三步期望代价 1+q1+q2+miss_cost*q3。只执行首步，下一轮重新规划。
% 对每个首选视场并行评价第二、第三步，禁止重复开启。
cost = inf(m,1);
for i = 1:m
    rest = [1:i-1 i+1:m];
    if h==2
        cost(i) = 1+q1(i)+c.miss_cost*min(q2(i,rest));
    else
        B = Q(:,rest);
        q3 = B'*((w.*Q(:,i)).*B);
        tail = q2(i,rest)' + c.miss_cost*q3;
        tail(1:size(tail,1)+1:end) = inf;
        cost(i) = 1+q1(i)+min(tail(:));
    end
end
best = find(cost<=min(cost)+1e-12,1);
id = top(best);
% 映射为越大越好的归一化效用，单步时直接采用检出概率。
g = 1-(cost(best)-1)/(h-1+c.miss_cost);
end

function [id,g] = new_decision(mode,ids,w,P,cache,c)
ids = ids(:);
w = w(:)/sum(w);
F = P(:,ids);
hit = F'*w;
switch mode
    case 7
        h = sort(hit,'descend');
        if numel(h)==1 || (h(1)-h(2))/(h(1)+eps)>c.opt.high
            [g,k] = max(hit); id = ids(k); return;
        end
        if (h(1)-h(2))/(h(1)+eps)>c.opt.low
            c.horizon = 2; c.top_k = 5;
        end
        [id,g] = choose_detection(ids,w,P,true,c);
        return;
    case 8
        score = hit;
        if numel(ids)>1
            extra = (1-F)'*(w.*F);
            extra(1:numel(ids)+1:end) = -inf;
            score = hit+c.opt.lambda*max(extra,[],2);
        end
    case 9
        % 多星时以两个姿态间最接近的一对预测星衡量混淆，避免重复计权。
        score = hit;
        for k = find(hit>0)'
            q = find(F(:,k)>0);
            if numel(q)<2, continue; end
            xy = cell(numel(q),1);
            for j = 1:numel(q)
                s = cache{q(j)};
                v = s.pixel_valid & s.field_id==ids(k);
                xy{j} = [s.pixel_x(v) s.pixel_y(v)];
            end
            owner = repelem((1:numel(q))',cellfun(@(x) size(x,1),xy));
            X = vertcat(xy{:});
            [a,b] = ndgrid(owner,owner);
            dist = pdist2(X,X);
            d = accumarray([a(:) b(:)],dist(:),[numel(q) numel(q)],@min);
            S = exp(-0.5*(d/(c.opt.scale*c.sigma)).^2);
            S(1:numel(q)+1:end) = 0;
            v = w(q).*F(q,k);
            confusion = min(1,(S*v)./max(eps,1-w(q)));
            score(k) = hit(k)-(1-c.opt.alpha)*(v'*confusion);
        end
end
[g,k] = max(score);
id = ids(k);
end

function b = information_weight(loss)
% 离散似然相对于等权的KL散度。平坦的残差分布不提供排序信息。
p = exp(-0.5*(loss-min(loss)));
p = p/sum(p);
p = p(p>0);
b = max(0,sum(p.*log(numel(loss)*p)));
end

function L = pending_set(R,pairs,rays,empty,c)
[w,loss] = candidate_weights(pairs,rays,c,true);
[~,order] = sort(w,'descend');
L.R = R; L.B = pairs; L.weights = w; L.order = order;
L.empty = empty; L.done = 0; L.used = 0; L.active = zeros(0,1);
% 极端权重若触及new2的指数截断，完整筛选后按原方法计算权重。
L.force = max(loss)-min(loss)>=1200;
end

function possible = feasible_pairs(B,rays,c)
% match_and_fit要求新星与两颗旧星的弦长残差均不超过2*gate。
% 对星表做球查询，仅排除连此必要条件都不满足的候选。
d = sqrt(sum((rays(1:2,:)-rays(3,:)).^2,2));
tol = 2*c.gate+1e-12;
V = c.V;
pools = rangesearch(c.projection{3},V(B(:,1),:),d(1)+tol);
possible = false(size(B,1),1);
for k = 1:size(B,1)
    ids = pools{k}(:);
    ids = ids(ids~=B(k,1) & ids~=B(k,2));
    if isempty(ids), continue; end
    da = sqrt(sum((V(ids,:)-V(B(k,1),:)).^2,2));
    db = sqrt(sum((V(ids,:)-V(B(k,2),:)).^2,2));
    possible(k) = any(abs(da-d(1))<=tol & abs(db-d(2))<=tol);
end
end

function [L,R,B,P,cache,w] = extend_set(L,R,B,P,cache,w,ids,rays,c,hit)
% 空场后继续使用原始未归一化权重。至少两个已知幸存者才允许提前选场。
N = numel(L.order);
while L.done<N
    tail = L.order(L.done+1:end);
    if hit
        ix = tail(feasible_pairs(L.B(tail,:),rays,c));
        L.done = N;
    else
        if ~L.force && numel(w)>1 && ~isempty(ids)
            scores = sort(P(:,ids)'*w,'descend');
            if numel(ids)==1 || scores(1)-scores(2)>sum(L.weights(tail))+1e-12
                return;
            end
        end
        ix = tail(1:min(c.opt.batch,numel(tail)));
        L.done = L.done+numel(ix);
    end
    if isempty(ix), continue; end
    [prob,maps] = project_set(L.R(:,:,ix),c.projection,c.response);
    L.used = L.used+numel(ix);
    keep = cellfun(@(s) ~any(s.valid_field_star_count(L.empty)>0),maps);
    ix = ix(keep);
    if isempty(ix), continue; end
    L.active = [L.active(:);ix(:)];
    R = cat(3,R,L.R(:,:,ix)); B = [B;L.B(ix,:)];
    P = [P;prob(keep,:)]; cache = [cache;maps(keep)];
    w = [w(:);L.weights(ix)];
end
% 恢复基准法的候选顺序，避免平局时由批次顺序改变结果。
[~,ix] = sort(L.active);
R = R(:,:,ix); B = B(ix,:); P = P(ix,:); cache = cache(ix); w = w(ix);
if L.force && numel(w)>1, w = candidate_weights(B,rays,c,true); end
end

function test_new3()
c.opt = struct('low',.1,'high',.3,'lambda',.5,'alpha',.7,'scale',sqrt(2),'batch',2);
c.sigma = 1; c.top_k = 8; c.horizon = 3; c.miss_cost = 1;
P = [1 1 0;1 1 0;0 0 1];
w = [.4;.3;.3];
assert(new_decision(7,1:3,w,P,{},c)==1);
[id,g] = new_decision(8,1:3,w,P,{},c);
assert(id==1 && abs(g-.85)<1e-10);
assert(new_decision(8,3,w,P,{},c)==3);
assert(new_decision(7,1:2,w,P,{},c)==1);
assert(information_weight([0;0])==0 && information_weight([0;10])>0);
for i = 1:2
    maps{i} = struct('field_id',[1;2],'pixel_valid',true(2,1), ...
        'pixel_x',[1;20*i],'pixel_y',[2;2]);
end
assert(new_decision(9,1:2,[1;1],ones(2),maps,c)==2);
% 未投影的0.1权重不能逆转0.5的领先优势。
L.order = (1:3)'; L.done = 2; L.weights = [.7;.2;.1]; L.force = false;
L = extend_set(L,[],[],eye(2),{},L.weights(1:2),1:2,[],c,false);
assert(L.done==2);
c.V = eye(3); c.gate = 1e-6; c.projection = {[],[],KDTreeSearcher(c.V)};
assert(feasible_pairs([1 2],eye(3),c));
assert(~feasible_pairs([1 2],[1 0 0;0 1 0;1 0 0],c));
% 构造两组小样本，验证顺序扫描列、共同正确掩码和采集时间。
a = struct('correct',true,'additional',1,'third_step',1,'compute_s',.01, ...
    'policy_s',.002,'open_count',3,'history',[3 0 1 1 NaN 0], ...
    'open_order',1:3,'catalog_ids',1:3,'projected',2,'first_projected',1);
r = struct('n_raw',4,'initial_stars',2,'init_ms',[1 2 3 4]);
for key = {'gain','joint','angular','uniform','position','binary','adaptive',...
        'coverage','distinct','progressive','magadapt','serial'}
    r.(key{1}) = a;
end
r.serial.additional = 2; r.serial.open_count = 4;
rows = [r;r]; rows(2).adaptive.correct = false;
D = compare_methods(rows,struct('field_ms',[10 20]));
assert(D.common_n==1 && D.mismatch_n==0 && D.projection_saved_pct==50 && ...
    D.saved_pct(1)==50 && abs(D.total_ms(end,2)-50)<1e-10);
end

function test_new2()
c.tol = 0.003;
c.mag_sigma = 0.5;
c.V = [1 0 0;cosd(1) sind(1) 0;cosd(1.002) sind(1.002) 0];
c.mag = [1;3;3];
c.initial_mag = [2;4];
pairs = [1 2;2 1;1 3];
w = candidate_weights(pairs,c.V(1:2,:),c,false);
assert(abs(w(1)-w(2))<1e-10 && abs(w(3)/w(1)-exp(-2))<1e-6,'角距似然自检失败。');
v = candidate_weights(pairs,c.V(1:2,:),c,true);
assert(v(1)>v(2) && abs(sum(v)-1)<1e-12,'联合权重自检失败。');
c.initial_mag = c.initial_mag+5;
assert(norm(v-candidate_weights(pairs,c.V(1:2,:),c,true))<1e-12,'星等偏置自检失败。');
c.horizon = 3; c.top_k = 4; c.miss_cost = 1;
P = [0 0 0 1;0 1 0 0;1 0 1 0;1 0 1 0;0 0 1 0;1 1 0 1;1 0 1 1;1 1 0 1];
w = ones(8,1);
assert(choose_detection(1:4,w,P,false,c)==1,'最大检出率自检失败。');
[id,g] = choose_detection(1:4,w,P,true,c);
assert(id==3 && abs(g-(1-5/24))<1e-12,'多步预测自检失败。');
assert(choose_detection([4 2],w,P,true,c)==4 && choose_detection(2,w,P,true,c)==2, ...
    '剩余视场不足三步时的自检失败。');
end

function model = position_model(cache,remaining,gate)
% 每次重投影后只建立一次同场相容关系。空场筛选后按保留行取子集。
% 多星视场采用保守规则，只要两候选有一对星的位置相容，就不预先计入排除收益。
% 实际观测仍按 match_and_fit 中的全部星点进行一对一匹配。
n = numel(cache);
model = cell(49,1);
blocks = cell(n,1);
for q = 1:n
    s = cache{q};
    v = s.pixel_valid(:);
    blocks{q} = [reshape(s.field_id(v),[],1) reshape(s.pixel_x(v),[],1) ...
        reshape(s.pixel_y(v),[],1) repmat(q,nnz(v),1)];
end
stars = vertcat(blocks{:});
for j = remaining(:)'
    t = stars(stars(:,1)==j,:);
    if isempty(t), continue; end
    xy = t(:,2:3);
    % 仅在该场预测有星的候选间计算距离。近邻关系不需要传递闭包。
    [a,b] = find(pdist2(xy,xy)<=gate);
    model{j} = spones(sparse(t(a,4),t(b,4),ones(numel(a),1),n,n));
end
end

function [id,g,scores] = position_gain(ids,w,P,model,active)
% e 为真空场候选的权重和；C 为同场预测位置相容矩阵，空场行列为零。
% G = e(1-e) + sum_q w_q P_qj (1 - sum_r C_qr w_r)。
% 第一项为空场收益，第二项为可靠检出后的排除收益，漏检本身不计收益。
% 理想检出且相容关系能划分互斥组时，退化为 1-sum_k mass_k^2。
% P 仅用于评分。沿用原仿真的严格空场筛选，回放不额外随机制造漏检。
ids = ids(:);
w = w(:)/sum(w);
scores = zeros(numel(ids),1);
hit = P(:,ids)'*w;
for k = 1:numel(ids)
    j = ids(k);
    if isempty(model{j}), continue; end
    C = model{j}(active,active);
    visible = full(diag(C))>0;
    if ~any(visible), continue; end
    e = sum(w(~visible));
    compatible_mass = min(1,C*w);
    scores(k) = e*(1-e) + sum(w.*P(:,j).*(1-compatible_mass));
end
% 浮点舍入导致的微小差异按平局处理，优先检出概率高的视场，再按编号。
best = find(scores>=max(scores)-1e-12);
best = best(hit(best)>=max(hit(best))-1e-12);
[id,ix] = min(ids(best));
g = scores(best(ix));
end

function test_position_gain()
% 4 个等权候选。视场1全部同位置，2全部可分，3两个空场，4全部空场。
maps = cell(4,1);
for q = 1:4
    s.field_id = [1;2];
    s.pixel_x = [12;20*q];
    if q<=2
        s.field_id(end+1) = 3;
        s.pixel_x(end+1) = 8;
    end
    s.pixel_y = ones(size(s.field_id));
    s.pixel_valid = true(size(s.field_id));
    maps{q} = s;
end
P = [ones(4,2) [1;1;0;0] zeros(4,1)];
ids = (1:4)';
M = position_model(maps,ids,2.5);
[id,~,v] = position_gain(ids,ones(4,1),P,M,ids);
assert(id==2 && max(abs(v-[0;.75;.5;0]))<1e-12,'位置增益自检失败。');
base = rank_fields(ones(4,1)/4,P,ids);
assert(base.FieldID(1)==3,'二元增益自检失败。');
[~,g] = position_gain(2,[1;3],P([2 4],:),M,[2;4]);
assert(abs(g-.375)<1e-12,'候选重编号或非均匀权重自检失败。');
P(:,2) = .2;
[id,~,v] = position_gain(ids,ones(4,1),P,M,ids);
assert(id==3 && abs(v(2)-.15)<1e-12,'探测率自检失败。');
maps{1}.field_id(end+1) = 2;
maps{1}.pixel_x(end+1) = 41;
maps{1}.pixel_y(end+1) = 1;
maps{1}.pixel_valid(end+1) = true;
M = position_model(maps,ids,2.5);
P(:,2) = 1;
[~,g] = position_gain(2,ones(4,1),P,M,ids);
assert(abs(g-.625)<1e-12,'多星相容性自检失败。');
% 连续空场回放：初始有三个候选，47号排除第二个，48号排除第三个。
c.stop = 4; c.position_gate_px = 2.5;
maps = cell(3,1);
P = zeros(3,49); P(2,47) = 1; P(3,48) = 1;
for q = 1:3
    t.field_id = find(P(q,:)') ;
    t.pixel_x = 30*ones(size(t.field_id));
    t.pixel_y = t.pixel_x;
    t.pixel_valid = true(size(t.field_id));
    t.valid_field_star_count = P(q,:)';
    maps{q} = t;
end
out = scan(2,46,[1;2],[1 0 0;46 0 0],zeros(2,3),repmat(eye(3),1,1,3), ...
    [1 2;3 4;5 6],P,maps,c);
assert(isequal(out.history(:,1),[47;48]) && isequal(out.catalog_ids,[1 2]), ...
    '连续空场回放自检失败。');

end

function D = compare_methods(rows,opt)
D.keys = {'gain','joint','angular','uniform','position','binary','adaptive','coverage','distinct','progressive','magadapt','serial'};
D.methods = {'多步预测','联合加权','角距加权','等权检出','位置增益','二元增益','自适应多步','联合覆盖','加权位置区分','渐进重投影','自适应星等','顺序扫描'};
n = numel(rows); m = numel(D.keys);
D.correct = false(n,m);
D.additional = zeros(n,m);
D.third_step = nan(n,m);
D.compute_s = zeros(n,m);
D.policy_s = zeros(n,m);
D.open_count = zeros(n,m);
D.first_field = nan(n,m);
for j = 1:m
    method = D.keys{j};
    A = [rows.(method)];
    D.correct(:,j) = [A.correct]';
    D.additional(:,j) = [A.additional]';
    D.third_step(:,j) = [A.third_step]';
    D.compute_s(:,j) = [A.compute_s]';
    D.policy_s(:,j) = [A.policy_s]';
    D.open_count(:,j) = [A.open_count]';
    for k = find(D.additional(:,j)>0)'
        D.first_field(k,j) = A(k).history(1,1);
    end
end
D.success_pct = mean(D.correct,1)*100;
D.common = all(D.correct,2);
D.common_n = nnz(D.common);
D.mean_additional = nan(1,m);
D.mean_open = nan(1,m);
D.mean_third = nan(1,m);
D.win_tie_loss_pct = nan(m-1,3);
D.saved_vs_binary = D.additional(:,6)-D.additional(:,1);
D.saved_vs_serial = D.additional(:,end)-D.additional(:,1);
D.mean_compute_ms = 1000*mean(D.compute_s,1);
D.mean_policy_ms = 1000*mean(D.policy_s,1);
D.mean_init_ms = mean(vertcat(rows.init_ms),1);
if D.common_n>0
    X = D.additional(D.common,:);
    D.mean_additional = mean(X,1);
    D.mean_open = mean(D.open_count(D.common,:),1);
    for j = 2:m
        d = X(:,j)-X(:,1);
        D.win_tie_loss_pct(j-1,:) = 100*[mean(d>0) mean(d==0) mean(d<0)];
    end
end
D.third_mask = D.common & ([rows.initial_stars]'==2) & all(isfinite(D.third_step),2);
if any(D.third_mask)
    D.mean_third = mean(D.third_step(D.third_mask,:),1);
end
% 重投影计数只统计初始原始候选，含延后补投，不含新星拟合后的投影。
A = [rows.progressive]; B = [rows.joint];
D.raw = [rows.n_raw]';
D.projected = [A.projected]';
D.first_projected = [A.first_projected]';
assert(all(D.first_projected<=D.projected & D.projected<=D.raw));
D.mismatch = arrayfun(@(a,b) ~isequal(a.open_order,b.open_order) || ...
    ~isequal(a.catalog_ids,b.catalog_ids),A,B)';
D.mismatch_n = nnz(D.mismatch);
D.projection_saved_pct = NaN;
D.first_saved_pct = NaN;
if sum(D.raw)>0
    D.projection_saved_pct = 100*(1-sum(D.projected)/sum(D.raw));
    D.first_saved_pct = 100*(1-sum(D.first_projected)/sum(D.raw));
end
D.time_saved_pct = 100*(1-sum([A.compute_s])/max(eps,sum([B.compute_s])));
D.saved_pct = nan(1,m);
if D.mean_additional(end)>0
    D.saved_pct = 100*(1-D.mean_additional/D.mean_additional(end));
end
delta = D.additional(D.common,2)-D.additional(D.common,:);
D.vs_joint_pct = 100*[mean(delta>0,1)' mean(delta==0,1)' mean(delta<0,1)'];
D.field_ms = opt.field_ms;
% 串行估时从双星观测就绪开始，采集项只计追加视场，不包含共享的前期采集。
D.total_ms = mean(1000*D.compute_s(D.common,:),1)' + D.mean_additional'*D.field_ms;
end

function a = evaluate(a,truth,R0,true_ids,common)
a.compute_s = common+a.policy_s;
a.final_deg = nan(1,3);
a.delta_arcsec = nan(1,3);
a.error_arcsec = NaN;
a.correct = false;
a.candidate_deg = nan(a.n_candidates,3);
a.candidate_error_arcsec = nan(a.n_candidates,1);
for q = 1:a.n_candidates
    a.candidate_deg(q,:) = rotation_deg(a.R(:,:,q));
    a.candidate_error_arcsec(q) = rotation_error_arcsec(a.R(:,:,q),R0);
end
if a.n_candidates==1
    a.final_deg = a.candidate_deg(1,:);
    delta = a.final_deg-truth;
    delta([1 3]) = mod(delta([1 3])+180,360)-180;
    a.delta_arcsec = 3600*delta;
    a.error_arcsec = a.candidate_error_arcsec(1);
    a.correct = isequal(a.catalog_ids,reshape(true_ids(a.rows),1,[]));
    if a.correct
        a.status = '唯一且匹配正确';
    else
        a.status = '唯一但匹配错误';
    end
elseif a.n_candidates==0
    a.status = '无候选或不足两个非空视场';
else
    a.status = '多候选未定姿';
end
end

function S = summarize_group(rows)
A = [rows.gain]; B = [rows.serial];
n = numel(rows);
S.n = n;
S.shared_s = sum([rows.shared_s]);
S.gain_compute_s = sum([A.compute_s]);
S.serial_compute_s = sum([B.compute_s]);
S.gain_policy_s = sum([A.policy_s]);
S.serial_policy_s = sum([B.policy_s]);
S.hit_ms = vertcat(A.hit_ms);
S.empty_ms = vertcat(A.empty_ms);
S.terminal_ms = sum([A.terminal_ms]);
S.gain_correct = nnz([A.correct]);
S.serial_correct = nnz([B.correct]);
S.gain_success_pct = 100*S.gain_correct/n;
S.serial_success_pct = 100*S.serial_correct/n;
S.gain_ambiguous = nnz([A.n_candidates]>1);
S.gain_no_candidate = nnz([A.n_candidates]==0);
S.gain_wrong_unique = n-S.gain_correct-S.gain_ambiguous-S.gain_no_candidate;
err = [A.error_arcsec];
S.correct_rms_arcsec = sqrt(mean(err([A.correct]).^2));
ga = [A.open_count]; se = [B.open_count];
S.mean_gain_open = mean(ga);
S.mean_serial_open = mean(se);
S.saved_full_total = sum(49-ga);
S.saved_full_mean = mean(49-ga);
S.saved_full_pct = 100*S.saved_full_total/(49*n);
S.saved_serial_total = sum(se-ga);
S.saved_serial_mean = mean(se-ga);
S.saved_serial_pct = 100*S.saved_serial_total/sum(se);
both = [A.correct] & [B.correct];
S.both_correct_count = nnz(both);
S.both_saved_mean = NaN; S.both_saved_pct = NaN;

if any(both)
    S.both_saved_mean = mean(se(both)-ga(both));
    S.both_saved_pct = 100*sum(se(both)-ga(both))/sum(se(both));

end

end

function rotation_all = ...
    triad_candidate_attitudes_two_star(catalog_v1,catalog_v2,observed_w1,observed_w2)
% 对一组有序星表双星匹配，向量化执行TRIAD双矢量定姿。
% catalog_v1和catalog_v2均为N×3；observed_w1、observed_w2为同一观测星对。
% 返回R满足w=R*v，即星表/惯性坐标系到相机坐标系的旋转矩阵。

candidate_count = size(catalog_v1,1);

t1 = normalize_rows_one_test_1210(catalog_v1);
v2 = normalize_rows_one_test_1210(catalog_v2);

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
end

function err = rotation_error_arcsec(R,R0)
% atan2 形式兼顾很小的相对转角及接近180度的情况。
D = R*R0';
v = [D(3,2)-D(2,3);D(1,3)-D(3,1);D(2,1)-D(1,2)];
err = 3600*atan2d(norm(v),trace(D)-1);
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

