clc;
clear;
close all;

%% Simulation_for_all_new3
% =========================================================================
% 1. 优先复用同条件new3、new2逐样本结果，核对噪声、姿态和相机参数。
% 2. 从星对索引建立邻域表，按批筛选球冠、前端圆形视场和后端像素。
% 3. 完整观测批量法与渐进法均对照原完整观测，记录开场、匹配及姿态差异。
% 4. 独立串行对照从第三星开始按角距匹配，不使用双星候选重投影。
% 5. 合并保存到new3_%gmag_fast.mat，原MAT不改写。历史与本次计时分开标记。
%% 1. 参数设置
self_test_only = false;

test_new2();
test_new3();
test_fast();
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
% bias_model为算法假定的共同偏差标准差，bias_injected为每幅图实际注入值。
% 默认不注入共同偏差，与旧实验共用质心及独立星等误差。
cfg.opt = struct('bias_model',0.5,'bias_injected',0,'threshold',11.345, ...
    'batch',32,'field_ms',[10 20 50 100]);
validateattributes(cfg.opt.batch,{'numeric'},{'scalar','integer','positive'});
validateattributes([cfg.opt.bias_model cfg.opt.bias_injected cfg.opt.threshold], ...
    {'numeric'},{'real','finite','nonnegative'});
cfg.mag_seed = seed+1;
cfg.top_k = 8; % 多步预测备选视场数
cfg.horizon = 3; % 最大预测步数 1~3
cfg.miss_cost = 1; % 末步仍未检出的附加代价，单位为一次开启
assert(isfinite(cfg.mag_sigma) && cfg.mag_sigma>0 && ismember(cfg.horizon,1:3) && ...
    cfg.top_k>=cfg.horizon && cfg.top_k<=49 && cfg.top_k==fix(cfg.top_k) && ...
    isfinite(cfg.miss_cost) && cfg.miss_cost>=0,'请检查星等和多步预测参数。');
% 每组显示当前编号与处理阶段，只刷新同一行。
stop_count = 4;
response = [4.0 0.35 0.80 0.50]; % H星等50%检出点、宽度、边缘起点、边界系数
result_stem = sprintf('Simulation_for_all_results_new3_%gmag',noise_mag);
reuse_history = true; % false 时重新测量所有方法，便于同机计时
reuse_fast = true; % 若本版本已经计算过，也跳过匹配的加速实验
source_files = {[result_stem '.mat'],sprintf('Simulation_for_all_results_new2_%gmag.mat',noise_mag)};
result_stem = [result_stem '_fast'];
out_file = fullfile(root_dir,[result_stem '.mat']);
if reuse_fast, source_files = [{[result_stem '.mat']} source_files]; end
if ~reuse_history, source_files = {}; end
group_names = {'result_05px','result_10px','result_15px'};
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
t_index = tic;
cfg.fast = fast_index(pair_index,cfg,2*catalog_search_radius_deg+0.1);
batch_summary.neighbor_s = toc(t_index);
setup_s = toc(batch_clock);
total_trials = numel(sigma_list)*sample_count;
groups = cell(1,3);
for group_id = 1:3
    group_clock = tic;
    sigma = sigma_list(group_id);
    cfg.sigma = sigma;
    cfg.tol = 3*sqrt(2)*atand(sigma*cfg.pitch/cfg.focal);
    cfg.gate = 2*sin(atan(5*sigma*cfg.pitch/cfg.focal)/2);
    % 共用标准正态样本以便配对比较，分别缩放，绝不累加前一档噪声。
    cfg.mag_stream = RandStream('mt19937ar','Seed',cfg.mag_seed);
    cfg.bias_stream = RandStream('mt19937ar','Seed',seed+2);
    stream = RandStream('mt19937ar','Seed',seed);
    fprintf('噪声 %.1f px，检查历史结果...\n',sigma);
    show_stage('reset');
    old = {};
    old = read_history(source_files,root_dir,group_names{group_id},cfg,seed,star_data_parameters);
    rows = cell(sample_count,1);
    for k = 1:sample_count
        cfg.progress = sprintf('%.1f px  %d/%d  总进度 %d/%d',sigma,k,sample_count, ...
            (group_id-1)*sample_count+k,total_trials);
        show_stage([cfg.progress '  成像与历史校验']);
        r = run_case(data.noisy_star_data{k},double(data.attitude_all_deg(k,:)),cfg,pair_index,stream,old,k);
        r.index = k;
        rows{k} = r;
    end
    show_stage([cfg.progress '  完成，正在汇总']);
    fprintf('\n');
    G = struct();
    G.opt = cfg.opt;
    G.bias_seed = seed+2;
    G.schema = 'new3_batch_v1';
    G.history_files = cellfun(@(h) h.path,old,'UniformOutput',false);
    G.sigma_px = sigma;
    G.detector_sigma_mm = sigma*pixel_size_mm;
    G.pair_tolerance_deg = cfg.tol;
    G.fit_gate_px = 5*sigma;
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
    G.speed = speed_report(G.cases,G.paired);
    G.reused = vertcat(G.cases.source)>0;
    G.summary.wall_s = toc(group_clock);
    groups{group_id} = G;
    old = {};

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
all_cached = isfile(out_file) && all(cellfun(@(g) all(g.reused(:)),groups));
if ~all_cached && isfile(out_file)
    backup = fullfile(root_dir,[result_stem '_' datestr(now,'yyyymmdd_HHMMSSFFF') '.mat']);
    copyfile(out_file,backup);
end
if ~all_cached
    save(out_file,'result_05px','result_10px','result_15px','batch_summary','-v7.3');
else
    fprintf('全部结果已存在，未重复写入。\n');
end
wall_with_save_s = toc(batch_clock);
fprintf('\n================ 最终分析 ================\n');
for j = 1:numel(groups)
    report_group(groups{j});
end
fprintf('\n%d 次测试，多步法计算合计（含历史值） %.3f s，保存前总耗时 %.3f s，含保存 %.3f s。\n结果文件 %s\n', ...
    batch_summary.n_trials,batch_summary.gain_compute_s,batch_summary.wall_before_save_s,wall_with_save_s,out_file);

function show_stage(msg)
persistent width
if strcmp(msg,'reset'), width = 0; return; end
if isempty(width), width = 0; end
fprintf('%s%s',repmat(char(8),1,width),msg);
width = length(msg);
drawnow limitrate;
end

function report_group(G)
D = G.paired;
S = G.speed;
fprintf('\n%.1f px，复用 %d 项，新算 %d 项。原始计时来自历史文件时仅作参考。\n', ...
    G.sigma_px,nnz(G.reused),nnz(~G.reused));
for k = 1:2
    fprintf('%s vs 完整观测 | 顺序差异 %d | 匹配差异 %d | 精度异常 %d | 平均时间降幅 %+.2f%%\n', ...
        S.names{k},sum(S.order(:,k)),sum(S.match(:,k)),sum(S.precision(:,k)),S.saving(k));
    fprintf('  全程投影 %.3f ms，至首次决策或初始终止 %.3f ms。\n',S.projection_ms(k),S.first_ms(k));
end
fprintf('独立串行识别率 %.2f%%，平均计算 %.3f ms。\n',S.success(end),S.ms(end));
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
for j = 5:numel(D.methods)-1
    fprintf('%s | %.2f | %+.3f | %.1f / %.1f / %.1f\n',D.methods{j},D.saved_pct(j), ...
        D.mean_additional(2)-D.mean_additional(j),D.vs_joint_pct(j,:));
end
fprintf('双星初始候选中缺少真匹配 %d/%d，进入追加扫描 %d 组。\n',D.missing_n,D.two_n,D.search_n);
fprintf('首次/前三次检出第三星比例（%%），未找到计失败\n');
for k = 1:numel(D.keys)
    fprintf('%s %.2f / %.2f\n',D.methods{k},D.first_pct(k),D.three_pct(k));
end
for k = 1:numel(D.rank_names)
    fprintf('%s 真候选平均排名 %.2f，含并列第一 %.2f%%\n',D.rank_names{k},D.mean_rank(k),D.top1(k));
end
fprintf('两级预筛选门内星对比例 %.2f%%，真星对入门比例 %.2f%%（门外保留待验证）。\n',D.kept_pct,D.pass_pct);
fprintf('预筛选及绝对星等渐进法对比完整绝对星等，顺序或匹配不同 %d / %d 组。\n',D.abs_diff);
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


function r = run_case(s,truth,c,db,stream,old,kcase)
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
r.noise.common_mag = c.opt.bias_injected*randn(c.bias_stream,1,1);
r.noise.observed_mag_all = mag0+r.noise.delta_mag_all+r.noise.common_mag;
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
[keys,method_names,modes] = strategies();
out = cell(1,numel(keys)); source = zeros(1,numel(keys)+1);
prior = []; blind = [];
for h = 1:numel(old)
    G = old{h}.group;
    if numel(G.cases)<kcase, continue; end
    z = G.cases(kcase);
    if z.index~=kcase || ~isequaln(z.true_deg,truth) || ~isequal(z.initial_fields,r.initial_fields) || ...
            ~isequal(z.empty_fields,r.empty_fields) || ~isequal(z.initial_stars,r.initial_stars)
        continue;
    end
    if ~isfield(z.noise,'common_mag'), z.noise.common_mag = 0; end
    if ~isequaln(z.noise,r.noise), continue; end
    if isfield(z,'observed_xy') && ~isequaln(z.observed_xy,obs(:,1:3)), continue; end
    modern = isfield(G,'schema') && any(strcmp(G.schema,{'new3_photometry_v2','new3_batch_v1'}));
    if modern && isempty(prior), prior = z; end
    for j = 1:numel(keys)
        if ~isempty(out{j}) || ~isfield(z,keys{j}), continue; end
        if ~modern && ~ismember(modes(j),[0 3 4 5 6]), continue; end
        if modern && modes(j)==13 && G.opt.bias_model~=c.opt.bias_model, continue; end
        if modern && modes(j)==15 && G.opt.threshold~=c.opt.threshold, continue; end
        if modern && ismember(modes(j),[11 16 17]) && G.opt.batch~=c.opt.batch, continue; end
        out{j} = z.(keys{j}); source(j) = h;
    end
    if isempty(blind) && modern && isfield(z,'blind')
        blind = z.blind; source(end) = h;
    end
end
r.source = source;
r.observed_xy = obs(:,1:3);
base = modes<17;
if isempty(prior) || any(cellfun(@isempty,out(base)))
    show_stage([c.progress '  基准候选重投影']);
    t = tic;
    [R,pairs,P,cache,r.n_raw,r.n_after_empty,r.init_ms] = initialize(initial(:,1),rays,r.empty_fields,c,db);
    r.n_initial = size(pairs,1);
    r.shared_s = prefix_s+toc(t);
else
    r.n_raw = prior.n_raw; r.n_after_empty = prior.n_after_empty;
    r.init_ms = prior.init_ms; r.n_initial = prior.n_initial; r.shared_s = prior.shared_s;
end
c.initial_mag = initial(:,4); c.initial_fields = initial(:,1); c.empty = r.empty_fields;
init = repmat(r.shared_s,size(keys));
raw_pairs = zeros(0,2);
for j = 1:numel(keys)
    if ~isempty(out{j}), continue; end
    mode = modes(j);
    show_stage([c.progress '  ' method_names{j}]);
    if mode>=17
        % 两种加速方法独立计时，不能借用旧的完整投影。
        projection_timer(-1);
        fc = c; fc.projection{17} = c.fast;
        if mode==17 && r.initial_stars==2 && last<49
            t = tic;
            [T,B,prob,maps] = initialize(initial(:,1),rays,r.empty_fields,fc,db,17);
            init(j) = prefix_s+toc(t);
            if ~isempty(B)
                out{j} = scan(17,last,start_rows,obs,rays,T,B,prob,maps,fc);
                out{j}.projection_s = projection_timer();
                continue;
            end
        end
        if mode==17 && ~isempty(out{j-1})
            out{j} = out{j-1}; init(j) = init(j-1);
            if source(j-1)>0, init(j) = out{j-1}.compute_s-out{j-1}.policy_s; end
        else
            t = tic;
            [T,B,prob,maps,nraw] = initialize(initial(:,1),rays,r.empty_fields,fc,db);
            init(j) = prefix_s+toc(t);
            out{j} = scan(14,last,start_rows,obs,rays,T,B,prob,maps,fc);
            out{j}.projection_s = projection_timer();
            out{j}.projected = nraw; out{j}.first_projected = nraw;
        end
    elseif any(mode==[11 15 16])
        % 仅双星阶段可延迟投影。多星需先做额外匹配和去重。
        if r.initial_stars==2 && last<49 && r.n_raw>0
            t = tic;
            [T,B,prob,maps] = initialize(initial(:,1),rays,r.empty_fields,c,db,mode);
            init(j) = prefix_s+toc(t);
            raw_pairs = B;
            out{j} = scan(mode,last,start_rows,obs,rays,T,B,prob,maps,c);
        else
            if mode==11, ref = 2; else, ref = 5; end
            out{j} = out{ref};
            out{j}.projected = r.n_raw;
            out{j}.first_projected = r.n_raw;
        end
    else
        out{j} = scan(mode,last,start_rows,obs,rays,R,pairs,P,cache,c);
    end
end
% 真值只在全部决策结束后使用，诊断时间不计入任何策略。
if isempty(blind)
    show_stage(sprintf('%s  独立串行匹配（初始%d星）',c.progress,numel(start_rows)));
    blind = serial_triangles(obs,start_rows,last,rays,c,db);
end
true_ids = double(s.catalog_index(seen));
R0 = attitude_to_rotation_h4(deg2rad(truth));
if source(end)==0
    blind = evaluate(blind,truth,R0,true_ids,prefix_s);
end
if ~isfield(blind,'count_is_lower_bound'), blind.count_is_lower_bound = false; end
r.blind = orderfields(blind);
for j = 1:numel(keys)
    if source(j)>0
        r.(keys{j}) = out{j};
    else
        r.(keys{j}) = evaluate(out{j},truth,R0,true_ids,init(j));
    end
end
if ~isempty(prior)
    r.rank = prior.rank; r.raw_rank = prior.raw_rank; r.true_in_initial = prior.true_in_initial;
    r.true_pass = prior.true_pass; r.pass_n = prior.pass_n;
else
r.rank = nan(1,5); r.raw_rank = nan(1,4);
r.true_in_initial = false;
r.true_pass = NaN; r.pass_n = NaN;
if r.initial_stars==2
    target = reshape(true_ids(start_rows),1,[]);
    q = find(all(pairs==target,2),1);
    r.true_in_initial = ~isempty(q);
    rank_modes = [4 5 12 13 14];
    if ~isempty(q)
        for k = 1:5
            w = weight_model(pairs,rays,c,rank_modes(k),cache);
            r.rank(k) = 1+nnz(w>w(q));
        end
    end
    if ~isempty(raw_pairs)
        q = find(all(raw_pairs==target,2),1);
        for k = 1:4
            [w,loss] = weight_model(raw_pairs,rays,c,rank_modes(k),{});
            if ~isempty(q), r.raw_rank(k) = 1+nnz(w>w(q)); end
            if k==3
                r.pass_n = nnz(loss<=c.opt.threshold);
                if ~isempty(q), r.true_pass = double(loss(q)<=c.opt.threshold); end
            end
        end
    end
end
end
r.saved_full = 49-r.gain.open_count;
r.saved_serial = r.serial.open_count-r.gain.open_count;
r.saved_full_pct = 100*r.saved_full/49;
r.saved_serial_pct = 100*r.saved_serial/r.serial.open_count;
end

function [keys,names,modes] = strategies()
keys = {'gain','joint','angular','uniform','absolute','bias','complete','prescreen','progressive','combined','batch','bounded','serial'};
names = {'多步预测','星等差联合','角距加权','等权检出','绝对星等','共同偏差模型',...
    '完整观测','两级预筛选','星等差渐进','绝对星等渐进','批量完整观测','渐进完整观测','顺序扫描'};
modes = [6 5 4 3 12 13 14 15 11 16 18 17 0];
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
        if nargin>=6 && defer>=15
            % 先返回有序星对，在通过分级筛选后按原始星对顺序执行TRIAD。
            assert(m==2);
            pairs = B;
            if i>j, pairs = B(:,[2 1]); end
            return;
        end
        T = triad_candidate_attitudes_two_star(c.V(B(:,1),:),c.V(B(:,2),:),rays(i,:),rays(j,:));
        init_ms(2) = init_ms(2)+1000*toc(tick_init);
        tick_init = tic;
        if nargin>=6 && defer
            assert(m==2);
            R = T; pairs = B;
            if i>j, pairs = B(:,[2 1]); end
            return;
        end
        [prob,maps] = predict_batch(T,c,B(:,1));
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
            [prob,maps] = predict_batch(T,c,B(:,1));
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
lazy = any(mode==[11 15 16 17]);
pending = lazy;
if pending
    L = pending_set(R,pairs,rays,c.empty,c,mode);
    R = zeros(3,3,0); pairs = zeros(0,2); w = zeros(0,1);
    [L,R,pairs,P,cache,w] = extend_set(L,R,pairs,P,cache,w,remaining,rays,c,false);
    a.first_projected = L.used;
    pending = L.done<numel(L.order);
elseif mode>=4 && numel(w)>1 && numel(rows)<c.stop && ~isempty(remaining)
    w = weight_model(pairs,rays,c,mode,cache);
end
[id,g] = decide(mode,remaining,w,P,numel(rows),c);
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
        [P,cache] = predict_batch(R,c,pairs(:,1));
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
    if (mode==14 || mode==17) && ~isempty(added) && numel(w)>1 && numel(rows)<c.stop && ~isempty(remaining)
        c.initial_mag = obs(rows,4); c.initial_fields = obs(rows,1);
        w = weight_model(pairs,rays,c,14,cache);
    end
    [next,gn] = decide(mode,remaining,w,P,numel(rows),c);
    ms = toc(tick)*1000;
    history(end+1,:) = [id g numel(added) size(pairs,1) next ms];
    if pending, history(end,4) = NaN; end % 未完成筛选时未知准确剩余数
    id = next; g = gn;
end
a.policy_s = toc(start);
if lazy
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

function [id,g] = decide(mode,remaining,w,P,n,c)
id = NaN; g = NaN;
if numel(w)<=1 || n>=c.stop || isempty(remaining), return; end
if mode>=3
    [id,g] = choose_detection(remaining,w,P,mode==6,c);
else
    id = remaining(1);
end
end


function [w,loss] = weight_model(pairs,rays,c,mode,cache)
% 使用同一个观测星对，避免将共享星点的角距当作独立观测重复计权。
[i,j] = find(triu(true(size(rays,1)),1));
cosines = sum(rays(i,:).*rays(j,:),2);
[cos_obs,k] = min(cosines);
catalog_cos = sum(c.V(pairs(:,i(k)),:).*c.V(pairs(:,j(k)),:),2);
residual = acosd(max(-1,min(1,cos_obs)))-acosd(max(-1,min(1,catalog_cos)));
% c.tol 对应3倍双星角距标准差。
loss = (residual/(c.tol/3)).^2;
if mode>=5
    dm = reshape(c.mag(pairs(:)),size(pairs))-c.initial_mag(:)';
    mu = mean(dm,2); n = size(dm,2);
    % 共同偏差的协方差为 sigma^2 I + bias^2 11'，分解为中心化与均值两项。
    loss = loss+sum((dm-mu).^2,2)/c.mag_sigma^2;
    if mode>=12
        bias = 0;
        if mode==13, bias = c.opt.bias_model; end
        loss = loss+n*mu.^2/(c.mag_sigma^2+n*bias^2);
    end
    if mode==14
        % 已开启非空场中未匹配的额外预测星，按各星漏检概率软惩罚。
        for q = 1:size(pairs,1)
            s = cache{q};
            v = s.pixel_valid & ismember(s.field_id,c.initial_fields) & ...
                ~ismember(s.catalog_id,pairs(q,:));
            if any(v)
                p = detection(s,v,c.projection,c.response);
                loss(q) = loss(q)-2*sum(log(max(1-p,eps)));
            end
        end
    end
end
w = exp(max(-600,-0.5*(loss-min(loss))));
w = w/sum(w);
end

function p = detection(s,v,args,response)
j = s.field_id(v);
rho = hypot(s.x_mm(v)-args{5}(j),s.y_mm(v)-args{6}(j))/args{7};
edge = 1-(1-response(4))*max(0,(rho-response(3))/(1-response(3))).^2;
p = edge./(1+exp((s.magnitude(v)-response(1))/response(2)));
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

function L = pending_set(R,pairs,rays,empty,c,mode)
[w,loss] = weight_model(pairs,rays,c,mode,{});
L.mode = mode;
L.base = min(loss);
L.norm = sum(exp(max(-600,-0.5*(loss-L.base))));
[~,L.anchor] = sort(c.initial_fields);
if mode==15
    % 两级法先处理门内全部星对，不能证明最优时一次补齐门外星对。
    pass = loss<=c.opt.threshold;
    order = [find(pass);find(~pass)];
    L.split = nnz(pass);
else
    [~,order] = sort(w,'descend');
end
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
        if L.mode==15
            if L.done==0 && L.split>0, ix = tail(1:L.split); else, ix = tail; end
        else
            ix = tail(1:min(c.opt.batch,numel(tail)));
        end
        L.done = L.done+numel(ix);
    end
    if isempty(ix), continue; end
    if L.mode==11
        T = L.R(:,:,ix);
    else
        i = L.anchor(1); j = L.anchor(2);
        T = triad_candidate_attitudes_two_star(c.V(L.B(ix,i),:),c.V(L.B(ix,j),:),rays(i,:),rays(j,:));
    end
    [prob,maps] = predict_batch(T,c,L.B(ix,1));
    L.used = L.used+numel(ix);
    keep = cellfun(@(s) ~any(s.valid_field_star_count(L.empty)>0),maps);
    ix = ix(keep);
    if isempty(ix), continue; end
    L.active = [L.active(:);ix(:)];
    R = cat(3,R,T(:,:,keep)); B = [B;L.B(ix,:)];
    P = [P;prob(keep,:)]; cache = [cache;maps(keep)];
    if L.mode==17
        % 完整观测的漏检似然不超过1。未投影项保持绝对星等上界，
        % 已投影项按固定尺度乘以漏检似然，不能在每批内重新归一化。
        [~,loss] = weight_model(L.B(ix,:),rays(1:2,:),c,14,maps(keep));
        L.force = L.force || any(loss-L.base>=1200);
        w = [w(:);exp(max(-600,-.5*(loss-L.base)))/L.norm];
    else
        w = [w(:);L.weights(ix)];
    end
end
% 恢复基准法的候选顺序，避免平局时由批次顺序改变结果。
[~,ix] = sort(L.active);
R = R(:,:,ix); B = B(ix,:); P = P(ix,:); cache = cache(ix); w = w(ix);
if L.force && numel(w)>1
    mode = L.mode;
    if mode==17, mode = 14; end
    w = weight_model(B,rays(1:2,:),c,mode,cache);
end
end



function F = fast_index(db,c,max_angle)
% 利用已有无序星对生成双向邻接表，包括锚星本身。无需保存每个星对的旋转模板。
V = c.V; n = size(V,1); B = double(db.pairs);
F.near = accumarray([B(:,1);B(:,2);(1:n)'],[B(:,2);B(:,1);(1:n)'],[n 1],@(v){v(:)});
F.radius = 2*sind(max_angle/2);
a = c.projection;
F.Z = normalize_rows_one_test_1210([-a{5}/a{10} a{6}/a{10} ones(49,1)]);
F.X = normalize_rows_one_test_1210([ones(49,1) zeros(49,2)]-F.Z(:,1).*F.Z);
F.Y = normalize_rows_one_test_1210(cross(F.Z,F.X,2));
end

function [P,maps] = predict_batch(T,c,anchor)
% 对每个候选先在锚星邻域内按原球冠精筛，再做前端圆形视场及后端像素判定。
% 球冠超出锚星邻域则直接查询KD树。无效星不参与权重和匹配，缓存只需有效星。
a = c.projection;
if numel(a)<17 || size(T,3)==0
    [P,maps] = project_set(T,a,c.response);
    return;
end
tick = tic;
F = a{17}; n = size(T,3);
P = zeros(n,49); maps = cell(n,1);
for start = 1:512:n
    ix = start:min(start+511,n);
    [pb,mb] = project_block(T(:,:,ix),c,anchor(ix),F);
    P(ix,:) = pb; maps(ix) = mb;
end
projection_timer(toc(tick));
end

function seconds = projection_timer(value)
% 每种加速算法开始前清零，累计首批、补投和新星重拟合后的全部批量投影。
persistent elapsed
if nargin>0
    if isempty(elapsed) || value<0, elapsed = 0; else, elapsed = elapsed+value; end
end
seconds = elapsed;
end

function [P,maps] = project_block(T,c,anchor,F)
a = c.projection; V = c.V; n = size(T,3);
Z = normalize_rows_one_test_1210(reshape(T(3,:,:),3,n)');
near = F.near(anchor(:));
% 弦长三角不等式保证未查建表范围之外的星不会进入球冠。
direct = sqrt(sum((Z-V(anchor(:),:)).^2,2))+a{4}>=F.radius-1e-10;
if any(direct)
    extra = rangesearch(a{3},Z(direct,:),a{4}+1e-10);
    near(direct) = cellfun(@(v) v(:),extra(:),'UniformOutput',false);
end
q = repelem((1:n)',cellfun(@numel,near(:)));
% n=1时repelem的标量输入可能生成行向量，统一为每颗星一行。
q = q(:);
id = vertcat(near{:});
id = id(:);
assert(numel(q)==numel(id),'候选编号与邻域星表索引数量不一致。');
d2 = sum((V(id,:)-Z(q,:)).^2,2);
edge = false(n,1);
edge(q(abs(d2-a{4}^2)<1e-13)) = true;
sel = find(d2<=a{4}^2);
if isempty(sel)
    % 整批无有效球冠星时由原投影函数统一生成空缓存并处理临界点。
    [P,maps] = project_set(T,a(1:16),c.response);
    return;
end
[~,ord] = sortrows([reshape(q(sel),[],1) reshape(d2(sel),[],1)],[1 2]);
sel = sel(ord); q = q(sel); id = id(sel);
A = reshape(T,9,n)'; v = V(id,:);
u = sum(A(q,[1 4 7]).*v,2); b = sum(A(q,[2 5 8]).*v,2);
z = sum(A(q,[3 6 9]).*v,2);
x = -a{10}*u./z; y = a{10}*b./z;
col = round(x/a{8})+a{9}; row = round(-y/a{8})+a{9};
edge(q(abs(abs(x/a{8}-round(x/a{8}))-.5)<1e-11 | ...
    abs(abs(y/a{8}-round(y/a{8}))-.5)<1e-11)) = true;
sel = find(z>0 & col>=1 & col<=7 & row>=1 & row<=7);
f = (row(sel)-1)*7+col(sel);
d2 = (x(sel)-a{5}(f)).^2+(y(sel)-a{6}(f)).^2;
edge(q(sel(abs(d2-a{7}^2)<1e-10))) = true;
inside = d2<=a{7}^2; f = f(inside); sel = sel(inside);
v = [u(sel) b(sel) z(sel)];
zz = sum(F.Z(f,:).*v,2);
px = a{13}(1)-a{11}*sum(F.X(f,:).*v,2)./zz/a{12};
py = a{13}(2)-a{11}*sum(F.Y(f,:).*v,2)./zz/a{12};
edge(q(sel(abs(px-1)<1e-7 | abs(px-a{14})<1e-7 | abs(py-1)<1e-7 | abs(py-a{15})<1e-7))) = true;
ok = zz>eps & px>=1 & px<=a{14} & py>=1 & py<=a{15};
sel = sel(ok); f = f(ok); q = q(sel); id = id(sel);
f = f(:); q = q(:); id = id(:);
x = reshape(x(sel),[],1); y = reshape(y(sel),[],1); mag = reshape(c.mag(id),[],1);
s = struct('field_id',f,'magnitude',mag,'x_mm',x,'y_mm',y);
p = detection(s,true(size(f)),a,c.response);
counts = accumarray([q f],ones(numel(q),1),[n 49]);
P = 1-accumarray([q f],1-p,[n 49],@prod,1);
offset = [0;cumsum(sum(counts,2))]; maps = cell(n,1);
for k = 1:n
    at = (offset(k)+1:offset(k+1))';
    if isempty(at)
        m.field_id = zeros(0,1); m.catalog_id = zeros(0,1); m.pixel_valid = false(0,1);
        m.valid_field_star_count = zeros(49,1);
        m.x_mm = zeros(0,1); m.y_mm = zeros(0,1); m.magnitude = zeros(0,1);
        maps{k} = m; continue;
    end
    m.field_id = f(at); m.catalog_id = id(at); m.pixel_valid = true(numel(at),1);
    m.valid_field_star_count = counts(k,:)';
    m.x_mm = x(at); m.y_mm = y(at); m.magnitude = mag(at);
    maps{k} = m;
end
% 接近舍入或像素边界的候选沿用原逐姿态投影。
if any(edge)
    [pe,me] = project_set(T(:,:,edge),a(1:16),c.response);
    P(edge,:) = pe; maps(edge) = me;
end
end

function old = read_history(files,root,name,c,seed,params)
old = {};
for k = 1:numel(files)
    path = locate_file_one_test_1210(files{k},root,true);
    if isempty(path), continue; end
    try
        tmp = load(path,name);
        g = tmp.(name);
        assert(g.sigma_px==c.sigma && g.seed==seed && g.mag_seed==c.mag_seed && ...
            g.noise_mag==c.mag_sigma && g.stop_count==c.stop && g.fit_gate_px==5*c.sigma && ...
            g.pair_tolerance_deg==c.tol && isequaln(g.star_data_parameters,params) && ...
            isequal(g.response,c.response) && g.horizon==c.horizon && ...
            g.top_k==c.top_k && g.miss_cost==c.miss_cost && isfield(g.cases,'noise'), ...
            '噪声、相机、随机种子、匹配参数或预测设置不一致');
        old{end+1} = struct('group',g,'path',path);
    catch ex
        fprintf('跳过 %s 的 %s，%s\n',path,name,ex.message);
    end
end
end

function a = serial_triangles(obs,rows,last,rays,c,db)
% 独立串行基线。只在获得三颗及以上星时查询星对索引和解算，不使用空场或投影。
t = tic; id = last; history = zeros(0,2);
B = zeros(0,numel(rows)); R = zeros(3,3,0);
if numel(rows)>=3, [B,R] = triangle_fit(rays,c,db); end
while id<49 && size(B,1)~=1 && numel(rows)<c.stop
    id = id+1;
    add = find(obs(:,1)==id);
    history(end+1,:) = [id numel(add)];
    if isempty(add), continue; end
    rows = [rows;add];
    rays = [rays;pixel_to_camera_vector_h4(obs(add,2),obs(add,3),obs(add,1),true(numel(add),1),c.ray{:})];
    if numel(rows)>=3, [B,R] = triangle_fit(rays,c,db); end
end
a.policy_s = toc(t);
% 至少两个完整解即可判定多解，保留两个见证解，计数为下界。
a.count_is_lower_bound = size(B,1)>=2;
a.rows = rows; a.catalog_ids = B; a.R = R; a.n_candidates = size(B,1);
a.open_order = 1:id; a.open_count = id; a.additional = id-last;
a.n_stars = numel(rows); a.field_hits = history;
end

function [B,R] = triangle_fit(rays,c,db)
% 最大角距星对确定锚星。按角距区间宽度决定扩展顺序，解算仍采用原观测顺序。
m = size(rays,1); V = c.V; tol = 2*c.gate+1e-12;
B = zeros(0,m); R = zeros(3,3,0);
if m<3 || any(~isfinite(rays(:))), return; end
[i,j] = find(triu(true(m),1));
[~,k] = min(sum(rays(i,:).*rays(j,:),2));
order = [i(k) j(k) setdiff(1:m,[i(k) j(k)])];
rays = rays(order,:);
D = zeros(m); first = zeros(1,m); last = zeros(1,m);
for j = 2:m
    for h = 1:j-1
        D(h,j) = norm(rays(h,:)-rays(j,:));
        D(j,h) = D(h,j);
    end
    d = D(1,j);
    first(j) = lower_bound(db.angle,2*asind(max(0,d-tol)/2)-1e-9);
    last(j) = lower_bound(db.angle,2*asind(min(2,d+tol)/2)+1e-9)-1;
    if last(j)<first(j), return; end
end
[~,cols] = sort(last(2:m)-first(2:m)+1);
cols = reshape(cols+1,1,[]);
seed = cols(1);
% 限制的是每批读取的星对数，不截断候选。仅同一个锚星的匹配可继续扩展。
block = 16384;
for lo = first(seed):block:last(seed)
    pair = db.pairs(lo:min(lo+block-1,last(seed)),:);
    [anchors,~,group] = unique([pair(:,1);pair(:,2)]);
    pools = cell(numel(anchors),m);
    pools(:,seed) = accumarray(group,[pair(:,2);pair(:,1)], ...
        [numel(anchors) 1],@(v){v(:)});
    alive = true(numel(anchors),1);
    for col = cols(2:end)
        % 逐块查找同锚星的邻星，避免生成候选数乘星对数的逻辑矩阵。
        active = find(alive);
        pieces = cell(numel(active),1);
        for pos = first(col):block:last(col)
            pair = db.pairs(pos:min(pos+block-1,last(col)),:);
            [found,g] = ismember([pair(:,1);pair(:,2)],anchors(active));
            if ~any(found), continue; end
            other = [pair(:,2);pair(:,1)];
            [targets,~,bins] = unique(g(found));
            hits = accumarray(bins(:),other(found),[numel(targets) 1],@(v){v(:)});
            for u = 1:numel(targets)
                t = targets(u);
                pieces{t} = [pieces{t};hits{u}];
            end
        end
        pools(active,col) = pieces;
        alive(active) = ~cellfun(@isempty,pieces);
        if ~any(alive), break; end
    end
    % 先约束最远星对，避免在同一小角距星群内先枚举所有排列。
    for t = find(alive)'
        path0 = zeros(1,m); path0(1) = anchors(t);
        extend_triangle(path0,pools(t,:),cols);
        if size(B,1)>=2, break; end
    end
    if size(B,1)>=2, break; end
end
[~,inv] = sort(order);
B = B(:,inv);

    function extend_triangle(ids,choices,remaining)
        % 串行基线只判唯一性。两个通过全部残差检查的不同匹配足以证明不唯一。
        % 后续有新星时从全部观测重新查询，不以上一轮的两个例子作为候选集。
        if isempty(remaining)
            v = V(ids,:);
            [U,~,W] = svd(rays'*v);
            T = U*diag([1 1 sign(det(U*W'))])*W';
            if max(sum((rays-v*T').^2,2))<=c.gate^2
                B(end+1,:) = ids;
                R(:,:,size(B,1)) = T;
            end
            return;
        end
        if ids(2)==0
            slot = 2;
        elseif ids(seed)==0
            slot = seed;
        else
            [~,pick] = min(cellfun(@numel,choices(remaining)));
            slot = remaining(pick);
        end
        rest = remaining(remaining~=slot);
        candidates = choices{slot}(:);
        % 完全相同方向的星若本分支无解，交换编号也无解。
        % 种子分块尚未固定时禁止此剪枝，避免跨块遗漏。
        if numel(candidates)>1 && (ids(seed)~=0 || slot==seed)
            [~,~,classes] = unique(V(candidates,:),'rows');
        else
            classes = (1:numel(candidates))';
        end
        impossible = false(numel(candidates),1);
        for ii = 1:numel(candidates)
            if impossible(classes(ii)), continue; end
            candidate = candidates(ii);
            before = size(B,1);
            next = choices;
            possible = true;
            for h2 = rest
                pool = choices{h2}(:);
                dists = sqrt(sum((V(pool,:)-V(candidate,:)).^2,2));
                pool = pool(pool~=candidate & abs(dists-D(h2,slot))<=tol);
                if isempty(pool), possible = false; break; end
                next{h2} = pool;
            end
            if possible
                ids(slot) = candidate;
                extend_triangle(ids,next,rest);
                if size(B,1)>=2, return; end
            end
            if size(B,1)==before, impossible(classes(ii)) = true; end
        end
    end
end

function S = speed_report(rows,D)
S.names = {'批量完整观测','渐进完整观测','原完整观测','多步预测','独立串行'};
keys = {'batch','bounded','complete','gain','blind'};
ref = [rows.complete];
for j = 1:numel(keys)
    A = [rows.(keys{j})];
    S.correct(:,j) = [A.correct]';
    S.compute_ms(:,j) = 1000*[A.compute_s]';
    S.additional(:,j) = [A.additional]';
    S.error(:,j) = [A.error_arcsec]';
    if j<=2
        S.order(:,j) = arrayfun(@(a,b) ~isequal(a.open_order,b.open_order),A,ref)';
        S.match(:,j) = arrayfun(@(a,b) ~isequal(a.catalog_ids,b.catalog_ids),A,ref)';
        S.precision(:,j) = arrayfun(@different_solution,A,ref)';
        S.projected(:,j) = [A.projected]';
        S.projection_ms(j) = mean([A.projection_s])*1000;
        S.first_ms(j) = mean([A.compute_s]-[A.policy_s]+[A.first_decision_ms]/1000)*1000;
    end
end
S.success = mean(S.correct,1)*100;
S.ms = mean(S.compute_ms,1);
S.saving = 100*(1-S.ms(1:2)/max(eps,S.ms(3)));
S.common = all(S.correct,2);
S.rms = sqrt(mean(S.error(S.common,:).^2,1));
S.total = mean(S.compute_ms(S.common,:),1)'+mean(S.additional(S.common,:),1)'*D.field_ms;
S.failed = any(S.order | S.match | S.precision,1);
end

function bad = different_solution(a,b)
bad = a.correct~=b.correct || a.n_candidates~=b.n_candidates;
if bad, return; end
for k = 1:a.n_candidates
    if ~all(isfinite(reshape(a.R(:,:,k),[],1))) || ...
            rotation_error_arcsec(a.R(:,:,k),b.R(:,:,k))>1e-5
        bad = true; return;
    end
end
end

function test_fast()
% 小星表回归测试，覆盖局部邻域、树回退、同场多星、空场和逐像素有效性。
c.V = normalize_rows_one_test_1210([0 0 1;.001 -.002 1;-.01 .01 1; ...
    -.02 -.01 1;.02 .03 1;.1 0 1;0 0 -1]);
c.mag = (1:7)'/2; c.response = [4 .35 .8 .5];
tree = KDTreeSearcher(c.V); db = build_index(c.V,tree,6);
x = mod((0:48)',7)-3; y = 3-floor((0:48)'/7);
c.projection = {c.V,c.mag,tree,2*sind(1.4),x,y,.48,1,4,100,300,.02,[320 256],640,512,7};
T = cat(3,eye(3),eye(3),[1 0 0;0 0 -1;0 1 0]);
[P,maps] = project_set(T,c.projection,c.response);
c.projection{17} = fast_index(db,c,6);
[Q,fast] = predict_batch(T,c,[1;7;1]);
assert(max(abs(P(:)-Q(:)))<1e-11 && P(1,25)>0 && ~any(Q(3,:)),'批量检出概率自检失败。');
for k = 1:3
    assert(isequal(maps{k}.valid_field_star_count,fast{k}.valid_field_star_count));
    assert(isequal(sort(maps{k}.catalog_id(maps{k}.pixel_valid)),sort(fast{k}.catalog_id)));
end
% 单独送入单姿态，覆盖新星匹配后仅剩一个候选、树回退和空球冠。
anchors = [1 7 1];
for k = 1:3
    [one,one_map] = predict_batch(T(:,:,k),c,anchors(k));
    assert(isequal(size(one),[1 49]) && max(abs(one-P(k,:)))<1e-11, ...
        '单候选重投影概率与逐姿态结果不一致。');
    assert(isequal(one_map{1}.valid_field_star_count,maps{k}.valid_field_star_count), ...
        '单候选重投影视场计数不一致。');
end
c.gate = 1e-6;
[B,~] = triangle_fit(c.V([1 2 4],:),c,db);
assert(ismember([1 2 4],B,'rows'),'独立串行三角匹配自检失败。');
target = [4 2 1 5];
[B,R] = triangle_fit(c.V(target,:),c,db);
assert(ismember(target,B,'rows') && size(R,3)==size(B,1),'四星匹配顺序自检失败。');
[B,R] = triangle_fit(eye(3),c,db);
assert(isequal(size(B),[0 3]) && isempty(R),'无可行星对自检失败。');
% 38个同方向星号、五次近重合观测和一个跨场星，不能展开38P5个排列。
c.V = normalize_rows_one_test_1210([repmat([0 0 1],38,1);.02 .01 1]);
db = build_index(c.V,KDTreeSearcher(c.V),6);
obs = c.V([1:5 39],:);
[B,~] = triangle_fit(obs,c,db);
assert(size(unique(B,'rows'),1)==2 && all(B(:,6)==39),'密集星组多解判定失败。');
[err,~,ids] = fit_pool(obs([6 1:5],:),39,(1:38)',c.V,c.gate);
assert(isfinite(err) && isequal(ids,[39 1:5]),'同方向星号的一对一匹配失败。');
end
function test_new3()
c.opt = struct('bias_model',.5,'threshold',11.345,'batch',2);
c.tol = .003; c.mag_sigma = .5;
c.V = [eye(3);eye(3)]; c.mag = [1;2;3;3;4;3];
c.initial_fields = [1;2]; c.initial_mag = [1;2];
B = [1 2;4 5]; rays = c.V(1:2,:);
wd = weight_model(B,rays,c,5,{});
wa = weight_model(B,rays,c,12,{});
wb = weight_model(B,rays,c,13,{});
assert(abs(wd(1)-.5)<1e-12 && wa(1)>wb(1) && wb(1)>wd(1));
L = pending_set([],B,rays,[],c,15);
assert(L.split==1 && numel(L.order)==2);
s = struct('field_id',1,'pixel_valid',true,'catalog_id',3,'magnitude',4,'x_mm',0,'y_mm',0);
c.projection = {[],[],[],[],0,0,1}; c.response = [4 .35 .8 .5];
t = s; t.field_id = 3;
[~,loss] = weight_model(B,rays,c,14,{s;t});
assert(abs(loss(1)-2*log(2))<1e-10 && abs(loss(2)-32)<1e-10);
% 未投影的0.1权重不能逆转0.5的领先优势。
L.mode = 11; L.order = (1:3)'; L.done = 2; L.weights = [.7;.2;.1]; L.force = false;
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
r.rank = [1 1 1 1 1]; r.true_in_initial = true;
r.pass_n = 2; r.true_pass = 1;
keys = strategies();
for key = keys
    r.(key{1}) = a;
end
r.serial.additional = 2; r.serial.open_count = 4;
rows = [r;r]; rows(2).absolute.correct = false;
rows(2).serial.third_step = NaN;
D = compare_methods(rows,struct('field_ms',[10 20]));
assert(D.common_n==1 && D.mismatch_n==0 && D.projection_saved_pct==50 && ...
    D.saved_pct(1)==50 && abs(D.total_ms(end,2)-50)<1e-10 && D.three_pct(end)==50);
end
function test_new2()
c.tol = 0.003;
c.mag_sigma = 0.5;
c.V = [1 0 0;cosd(1) sind(1) 0;cosd(1.002) sind(1.002) 0];
c.mag = [1;3;3];
c.initial_mag = [2;4];
pairs = [1 2;2 1;1 3];
w = weight_model(pairs,c.V(1:2,:),c,4,{});
assert(abs(w(1)-w(2))<1e-10 && abs(w(3)/w(1)-exp(-2))<1e-6,'角距似然自检失败。');
v = weight_model(pairs,c.V(1:2,:),c,5,{});
assert(v(1)>v(2) && abs(sum(v)-1)<1e-12,'联合权重自检失败。');
c.initial_mag = c.initial_mag+5;
assert(norm(v-weight_model(pairs,c.V(1:2,:),c,5,{}))<1e-12,'星等偏置自检失败。');
c.horizon = 3; c.top_k = 4; c.miss_cost = 1;
P = [0 0 0 1;0 1 0 0;1 0 1 0;1 0 1 0;0 0 1 0;1 1 0 1;1 0 1 1;1 1 0 1];
w = ones(8,1);
assert(choose_detection(1:4,w,P,false,c)==1,'最大检出率自检失败。');
[id,g] = choose_detection(1:4,w,P,true,c);
assert(id==3 && abs(g-(1-5/24))<1e-12,'多步预测自检失败。');
assert(choose_detection([4 2],w,P,true,c)==4 && choose_detection(2,w,P,true,c)==2, ...
    '剩余视场不足三步时的自检失败。');
end


function D = compare_methods(rows,opt)
[D.keys,D.methods] = strategies();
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
% 所有方法均从两星开始且实际追加扫描。未获得第三星的NaN按未命中处理。
two = [rows.initial_stars]'==2;
D.two_n = nnz(two);
present = two & [rows.true_in_initial]';
D.missing_n = nnz(two & ~present);
D.rank_names = D.methods([3 2 5 6 7]);
D.rank = vertcat(rows.rank);
D.mean_rank = mean(D.rank(present,:),1);
D.top1 = 100*mean(D.rank(present,:)==1,1);
D.search_mask = two & all(D.additional>0,2);
D.search_n = nnz(D.search_mask);
D.cdf = nan(49,m);
for k = 1:49
    D.cdf(k,:) = 100*mean(D.third_step(D.search_mask,:)<=k,1);
end
D.first_pct = D.cdf(1,:);
D.three_pct = D.cdf(3,:);
D.pass_pct = 100*mean([rows.true_pass],'omitnan');
valid = isfinite([rows.pass_n]);
D.kept_pct = NaN;
if any(valid)
    D.kept_pct = 100*sum([rows(valid).pass_n])/sum([rows(valid).n_raw]);
end
% 同一姿态配对差，正值代表少开。各档独立给出均值的近似95%区间。
D.delta_mean = mean(delta,1);
D.delta_half = nan(1,m);
if D.common_n>1
    D.delta_half = 1.96*std(delta,0,1)/sqrt(D.common_n);
end
A = [rows.absolute];
for j = 1:2
    if j==1, B = [rows.prescreen]; else, B = [rows.combined]; end
    D.abs_diff(j) = nnz(arrayfun(@(a,b) ~isequal(a.open_order,b.open_order) || ...
        ~isequal(a.catalog_ids,b.catalog_ids),A,B));
    D.abs_time_pct(j) = 100*(1-sum([B.compute_s])/max(eps,sum([A.compute_s])));
    D.abs_project_pct(j) = NaN;
    if sum(D.raw)>0
        D.abs_project_pct(j) = 100*(1-sum([B.projected])/sum(D.raw));
    end
end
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
    if numel(pool)<m-size(pairs,2), continue; end
    [best,fit,ids] = fit_pool(rays,pairs(q,:),pool,V,gate);
    if isfinite(best)
        Rout(:,:,q) = fit; out(q,:) = ids; keep(q) = true;
    end
end
Rout = Rout(:,:,keep);
out = out(keep,:);
end

function [best,fit,result] = fit_pool(rays,base,pool,V,gate)
% 避免逐层分配所有排列。按原星号升序搜索，保留残差最小的可行匹配。
m = size(rays,1); first = numel(base)+1;
best = inf; fit = []; result = [];
pool = setdiff(pool(:),base(:));
if numel(pool)<m-first+1, return; end
domains = cell(1,m);
for j = first:m
    options = pool;
    for h = 1:first-1
        d = norm(rays(h,:)-rays(j,:));
        delta = sqrt(sum((V(options,:)-V(base(h),:)).^2,2));
        options = options(abs(delta-d)<=2*gate);
        if isempty(options), return; end
    end
    domains{j} = options;
end
visit(first,[base zeros(1,m-first+1)],domains);
    function visit(slot,path,choices)
        if slot>m
            v = V(path,:);
            [U,~,W] = svd(rays'*v);
            T = U*diag([1 1 sign(det(U*W'))])*W';
            e2 = sum((rays-v*T').^2,2);
            if max(e2)<=gate^2 && sum(e2)<best
                best = sum(e2); fit = T; result = path;
            end
            return;
        end
        ids = choices{slot}(:);
        if numel(ids)>1
            % 相同方向可互换，保留原遍历中第一个编号，其他编号仍可匹配后续星。
            [~,representatives] = unique(V(ids,:),'rows','stable');
            ids = ids(representatives);
        end
        for star = ids(:)'
            valid = true; next = choices;
            for u = slot+1:m
                p = choices{u};
                dist = sqrt(sum((V(p,:)-V(star,:)).^2,2));
                p = p(p~=star & abs(dist-norm(rays(slot,:)-rays(u,:)))<=2*gate);
                if isempty(p), valid = false; break; end
                next{u} = p;
            end
            if valid
                path(slot) = star;
                visit(slot+1,path,next);
            end
        end
    end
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
cache = cell(N,1);
% p_hit(q,j) = 1 - prod_i(1-P_qij)，假设各星独立检出，不计假星。
p_hit = zeros(N,field_count);
for q = 1:N
    [~,stars] = predict_catalog_field_occupancy_1210(R_set(:,:,q),projection_args{:});
    cache{q} = stars;
    valid = stars.pixel_valid;
    j = stars.field_id(valid);
    if isempty(j), continue; end
    p = detection(stars,valid,projection_args,response);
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



