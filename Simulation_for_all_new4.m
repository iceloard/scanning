%% Simulation_for_all_new4
% 同一组噪声、同一快速投影器，七法均现场计时，不读取历史结果。
% 独立串行按原三角识别；唯一解的快速投影核验另计，不反馈选场。
% 其余六法共享初始投影，每法完整计入一次，后续重拟合独立投影。
% self_test_only=true 仅用小星表测试，不读写 MAT 文件。
self_test_only = false;
test_fast();
test_new2();
test_position_gain();
if self_test_only
    fprintf('七法基础自检通过。\n');
    return;
end
cfg = struct();
batch_summary = struct();
batch_clock = tic;
root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir), root_dir = pwd; end
sample_count = 1000;
sigma_list = [0.5 1 1.5];
seed = 1209;
noise_mag = 0.5; % 单星H星等测量误差标准差（mag）
validateattributes(noise_mag,{'numeric'},{'real','scalar','finite','positive'});
cfg.mag_sigma = noise_mag;
cfg.opt = struct('bias_injected',0,'field_ms',[10 20 50 100]);
validateattributes(cfg.opt.bias_injected,{'numeric'},{'scalar','real','finite','nonnegative'});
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
result_stem = sprintf('Simulation_for_all_results_new4_%gmag_fast',noise_mag);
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
t_index = tic;
cfg.projection{17} = fast_index(pair_index,cfg,2*catalog_search_radius_deg+0.1);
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
    cfg.position_gate_px = 5*sigma;
    show_stage('reset');
    rows = cell(sample_count,1);
    for k = 1:sample_count
        cfg.progress = sprintf('%.1f px  %d/%d  总进度 %d/%d',sigma,k,sample_count, ...
            (group_id-1)*sample_count+k,total_trials);
        show_stage([cfg.progress '  七法对比']);
        r = run_case(data.noisy_star_data{k},double(data.attitude_all_deg(k,:)),cfg,pair_index,stream);
        r.index = k;
        rows{k} = r;
    end
    show_stage([cfg.progress '  完成，正在汇总']);
    fprintf('\n');
    G = struct();
    G.opt = cfg.opt;
    G.bias_seed = seed+2;
    G.schema = 'new4_fast_v1';
    G.position_gate_px = cfg.position_gate_px;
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
    G.paired = paired_report(G.cases);
    G.summary.wall_s = toc(group_clock);
    groups{group_id} = G;
    fprintf('%.1f px，七法共同正确 %d/%d，投影时间已包含在计算时间中。\n', ...
        sigma,nnz(G.paired.common),sample_count);
    disp(G.paired.summary);
end
result_05px = groups{1};
result_10px = groups{2};
result_15px = groups{3};
batch_summary.noise_mag = noise_mag;
batch_summary.setup_s = setup_s;
batch_summary.input_file = input_file;
batch_summary.catalog_file = catalog_file;
batch_summary.wall_before_save_s = toc(batch_clock);
batch_summary.n_trials = 3*sample_count;
if isfile(out_file)
    backup = fullfile(root_dir,[result_stem '_' datestr(now,'yyyymmdd_HHMMSSFFF') '.mat']);
    copyfile(out_file,backup);
end
save(out_file,'result_05px','result_10px','result_15px','batch_summary','-v7.3');
fprintf('完成 %d 组，用时 %.2f s。结果文件 %s\n',batch_summary.n_trials,toc(batch_clock),out_file);

function [keys,names,modes] = strategies()
keys = {'blind','position','binary','angular','joint','gain','batch'};
names = {'独立串行','位置增益','二元增益','角距加权','联合加权','多步预测','目前方法'};
modes = [0 2 1 4 5 6 14];
end

function D = paired_report(rows)
[keys,names] = strategies();
D.keys = keys; D.methods = names;
for m = 1:numel(keys)
    a = [rows.(keys{m})];
    D.correct(:,m) = [a.correct]';
    D.additional(:,m) = [a.additional]';
    D.compute_ms(:,m) = 1000*[a.compute_s]';
    D.projection_ms(:,m) = 1000*[a.projection_s]';
end
D.common = all(D.correct,2);
D.summary = table(names',100*mean(D.correct,1)',mean(D.additional(D.common,:),1)', ...
    mean(D.compute_ms,1)',mean(D.projection_ms,1)', ...
    'VariableNames',{'Method','Success_pct','PairedAdditional','Compute_ms','Projection_ms'});
end
function show_stage(msg)
persistent width
if strcmp(msg,'reset'), width = 0; return; end
if isempty(width), width = 0; end
fprintf('%s%s',repmat(char(8),1,width),msg);
width = length(msg);
drawnow limitrate;
end

function db = build_index(V,tree,max_angle)
% 只存一份无序星对，查询时恢复两种有序匹配。
blocks = cell(ceil(size(V,1)/1024),1);
for b = 1:numel(blocks)
    ids = ((b-1)*1024+1:min(b*1024,size(V,1)))';
    nbr = rangesearch(tree,V(ids,:),2*sind(max_angle/2)+1e-12);
    left = repelem(ids,cellfun(@numel,nbr(:)));
    nbr = cellfun(@(v) v(:),nbr(:),'UniformOutput',false);
    left = left(:);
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
[keys,labels,modes] = strategies();
show_stage([c.progress '  独立串行']);
blind = serial_triangles(obs,start_rows,last,rays,c,db);
blind.projection_s = 0;
blind.audit_s = 0;
blind.audit_consistent = NaN;
if blind.n_candidates==1
    % 独立串行只对唯一解核对星号和视场，不改变原始成功判据。
    tAudit = tic;
    [~,audit] = predict_batch(blind.R,c,blind.catalog_ids(1));
    z = audit{1}; valid = z.pixel_valid;
    observed = [blind.catalog_ids(:) obs(blind.rows,1)];
    predicted = [z.catalog_id(valid) z.field_id(valid)];
    blind.audit_consistent = all(ismember(observed,predicted,'rows'));
    blind.audit_s = toc(tAudit);
end
show_stage([c.progress '  初始批量投影']);
projection_timer(-1);
tInit = tic;
c.initial_mag = initial(:,4); c.initial_fields = initial(:,1);
[R,B,P,maps,r.n_raw,r.n_after_empty,r.init_ms] = initialize(initial(:,1),rays,r.empty_fields,c,db);
r.shared_s = prefix_s+toc(tInit);
r.initial_projection_s = projection_timer();
out = cell(size(keys));
for j = 2:numel(keys)
    show_stage([c.progress '  ' labels{j}]);
    projection_timer(-1);
    a = scan(modes(j),last,start_rows,obs,rays,R,B,P,maps,c);
    a.projection_s = r.initial_projection_s + projection_timer();
    out{j} = a;
end
% 仿真真值仅用于离线评价。
true_ids = double(s.catalog_index(seen));
R0 = attitude_to_rotation_h4(deg2rad(truth));
r.blind = evaluate(blind,truth,R0,true_ids,prefix_s);
for j = 2:numel(keys)
    r.(keys{j}) = evaluate(out{j},truth,R0,true_ids,r.shared_s);
end
end

function [R,pairs,P,cache,nraw,nafter,init_ms] = initialize(f,rays,empty,c,db)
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
% 六种选场策略共用相同初始候选和观测，空场按1210严格剔除。
start = tic;
remaining = (last+1:49)';
history = zeros(0,6);
w = ones(size(pairs,1),1);
if mode>=4 && numel(w)>1 && numel(rows)<c.stop && ~isempty(remaining)
    w = weight_model(pairs,rays,c,mode,cache);
end
model = {};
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
    end
    if mode==2
        if isempty(added)
            active = active(keep);
        elseif numel(w)>1 && numel(rows)<c.stop && ~isempty(remaining)
            active = (1:numel(w))';
            model = position_model(cache,remaining,c.position_gate_px);
        end
    end
    if mode==14 && ~isempty(added) && numel(w)>1 && numel(rows)<c.stop && ~isempty(remaining)
        c.initial_mag = obs(rows,4); c.initial_fields = obs(rows,1);
        w = weight_model(pairs,rays,c,14,cache);
    end
    [next,gn] = decide(mode,remaining,w,P,numel(rows),c,model,active);
    ms = toc(tick)*1000;
    history(end+1,:) = [id g numel(added) size(pairs,1) next ms];
    id = next; g = gn;
end
a.policy_s = toc(start);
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
if mode>=3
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
    if mode==14
        loss = loss+n*mu.^2/c.mag_sigma^2;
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
    % 只构造门限内的稀疏邻接，避免生成完整距离矩阵。
    nbr = rangesearch(xy,xy,gate);
    a = repelem((1:size(xy,1))',cellfun(@numel,nbr(:)));
    a = a(:);
    nbr = cellfun(@(v) v(:),nbr(:),'UniformOutput',false);
    b = vertcat(nbr{:});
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
if size(T,3)==0
    P = zeros(0,49); maps = cell(0,1); return;
end
if numel(a)<17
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
% 初始化与各策略分别清零，避免多计其他方法的投影时间。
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
px = px(ok); py = py(ok);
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
    m.pixel_x = reshape(px(at),[],1); m.pixel_y = reshape(py(at),[],1);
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
    a = maps{k}; b = fast{k};
    va = a.pixel_valid; vb = b.pixel_valid;
    x0 = sortrows([a.catalog_id(va) a.field_id(va) a.pixel_x(va) a.pixel_y(va)]);
    x1 = sortrows([b.catalog_id(vb) b.field_id(vb) b.pixel_x(vb) b.pixel_y(vb)]);
    assert(isequal(size(x0),size(x1)) && all(abs(x0(:)-x1(:))<1e-8),'重投影像素或星号不一致。');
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
[Q2,~] = predict_batch(repmat(eye(3),1,1,513),c,ones(513,1));
assert(all(all(abs(Q2-P(1,:))<1e-11)),'跨批次重投影自检失败。');
c.gate = 1e-6;
% 同一小星表回放：25、26号已匹配，34号含第四颗星表星。测试新星触发的重投影。
c.ray = {x,y,100,300,.02,[320 256]};
c.stop = 4; c.tol = .003; c.mag_sigma = .5;
c.position_gate_px = 2.5; c.horizon = 3; c.top_k = 8; c.miss_cost = 1;
sel = [1;3;4];
[found,ix] = ismember(sel,fast{1}.catalog_id);
assert(all(found),'测试用导航星没有投影到有效区域。');
obs = [fast{1}.field_id(ix) fast{1}.pixel_x(ix) fast{1}.pixel_y(ix) c.mag(sel)];
c.initial_fields = obs(1:2,1); c.initial_mag = obs(1:2,4);
[~,~,modes] = strategies();
for mode = modes(2:end)
    a = scan(mode,33,[1;2],obs,c.V([1 3],:),T(:,:,1:2),[1 3;3 1],Q(1:2,:),fast(1:2),c);
    assert(a.additional==1 && a.third_step==1 && ismember([1 3 4],a.catalog_ids,'rows'), ...
        '选场后重投影自检失败，模式 %d。',mode);
end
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



