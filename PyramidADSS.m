function [Iden,info] = PyramidADSS(StarList,GlobalCatalog,catalogSearcher,options)
% PyramidADSS - global-catalog pyramid star identification.
%
% This version works directly with the complete 2MASS catalog. It does not
% require SubPairLib, SubPairLUT, or a preselected small SubCatalog.
%
% Inputs
%   StarList:
%       Nobs-by-6 numeric matrix:
%       [x_mm, y_mm, magnitude, camera_x, camera_y, camera_z]
%       The first four rows are the four pyramid reference observations.
%
%   GlobalCatalog:
%       Ncat-by-4 matrix:
%       [catalog_magnitude, celestial_x, celestial_y, celestial_z]
%       The three direction-vector columns must refer to the same catalog
%       used to generate the observed star data.
%
%   catalogSearcher:
%       KDTreeSearcher built from GlobalCatalog(:,2:4). It is built once
%       outside this function and reused for all images.
%
%   options (optional):
%       lambda_deg                 default 0.02
%       bin_tolerance              default 3
%       magnitude_tolerance        default 0.50
%       max_anchor_candidates      default 100000
%       max_candidates             default 10000
%       anchor_batch_size          default 512
%
% Outputs
%   Iden:
%       Ncandidate-by-4 catalog row indices. Columns correspond to the
%       four input rows of StarList, not to an internal reordered sequence.
%
%   info:
%       Diagnostic information, including candidate counts and tolerances.
%
% Method
%   The first anchor star is selected by the rarity of its magnitude in the
%   global catalog. A KD-tree retrieves catalog stars in spherical caps;
%   exact angular-distance annulus tests then produce candidate sets for
%   the other three observed stars. All six pairwise angular-distance
%   constraints among the four stars are checked before a candidate
%   quadruple is returned.
%
%   The magnitude test is only a coarse candidate-pruning condition. The
%   geometric identification is still determined by the six angular
%   distances.

%% 1. Validate inputs
if nargin < 3 || isempty(catalogSearcher)
    error('PyramidADSS:MissingKDTree', ...
        ['请先使用KDTreeSearcher(GlobalCatalog(:,2:4))建立全球星表空间索引，' ...
         '并将索引传入PyramidADSS。']);
end
if nargin < 4 || isempty(options)
    options = struct();
end

if istable(StarList)
    StarList = table2array(StarList);
end
if istable(GlobalCatalog)
    GlobalCatalog = table2array(GlobalCatalog);
end

StarList = double(StarList);
GlobalCatalog = double(GlobalCatalog);

if size(StarList,2) < 6 || size(StarList,1) < 4
    error('PyramidADSS:InvalidStarList', ...
        'StarList至少需要4行6列：[x_mm,y_mm,mag,wx,wy,wz]。');
end
if size(GlobalCatalog,2) < 4 || isempty(GlobalCatalog)
    error('PyramidADSS:InvalidGlobalCatalog', ...
        'GlobalCatalog必须为[mag,wx,wy,wz]格式的非空全球星表。');
end
if ~isa(catalogSearcher,'KDTreeSearcher')
    error('PyramidADSS:InvalidKDTree', ...
        'catalogSearcher必须是由全球星表方向矢量建立的KDTreeSearcher对象。');
end

%% 2. Read parameters
lambda_deg = get_option_pyramid(options,'lambda_deg',0.02);
bin_tolerance = get_option_pyramid(options,'bin_tolerance',3);
magnitude_tolerance = get_option_pyramid(options,'magnitude_tolerance',0.50);
max_anchor_candidates = get_option_pyramid(options,'max_anchor_candidates',100000);
max_candidates = get_option_pyramid(options,'max_candidates',10000);
anchor_batch_size = get_option_pyramid(options,'anchor_batch_size',512);

angle_tolerance_deg = lambda_deg*(bin_tolerance+1);

if lambda_deg <= 0 || bin_tolerance < 0 || ...
        magnitude_tolerance < 0 || max_anchor_candidates < 1 || ...
        max_candidates < 1 || anchor_batch_size < 1
    error('PyramidADSS:InvalidOptions','PyramidADSS参数设置不合法。');
end

catalog_mag = GlobalCatalog(:,1);
catalog_vectors = normalize_pyramid_rows(GlobalCatalog(:,2:4));
catalog_count = size(catalog_vectors,1);

obs_mag = StarList(1:4,3);
obs_vectors = normalize_pyramid_rows(StarList(1:4,4:6));

if any(~isfinite(obs_mag)) || any(~isfinite(catalog_mag))
    error('PyramidADSS:InvalidMagnitude', ...
        '观测星或全球星表中存在无效星等。');
end

%% 3. Select the rarest-magnitude observation as the anchor
candidate_counts = zeros(4,1);
for k = 1:4
    candidate_counts(k) = nnz( ...
        abs(catalog_mag-obs_mag(k)) <= magnitude_tolerance);
end

mag_tolerance_used = magnitude_tolerance;
while all(candidate_counts == 0) && mag_tolerance_used < 4
    mag_tolerance_used = min(4,max(0.1,2*mag_tolerance_used));
    for k = 1:4
        candidate_counts(k) = nnz( ...
            abs(catalog_mag-obs_mag(k)) <= mag_tolerance_used);
    end
end

if all(candidate_counts == 0)
    % The geometric algorithm can still run without magnitude pruning.
    mag_tolerance_used = inf;
    candidate_counts(:) = catalog_count;
    warning('PyramidADSS:MagnitudeGateDisabled', ...
        '星等预筛选没有候选星，暂时关闭星等门限。');
end

count_for_selection = candidate_counts;
count_for_selection(count_for_selection == 0) = inf;
[~,anchor_observation] = min(count_for_selection);

permutation = [anchor_observation, ...
    setdiff(1:4,anchor_observation,'stable')];
ordered_vectors = obs_vectors(permutation,:);
ordered_magnitudes = obs_mag(permutation);

obs_angle_matrix = acosd(max(-1,min(1, ...
    ordered_vectors*ordered_vectors')));
d12 = obs_angle_matrix(1,2);
d13 = obs_angle_matrix(1,3);
d14 = obs_angle_matrix(1,4);
d23 = obs_angle_matrix(2,3);
d24 = obs_angle_matrix(2,4);
d34 = obs_angle_matrix(3,4);

anchor_ids = find(abs(catalog_mag-ordered_magnitudes(1)) <= ...
    mag_tolerance_used);

if isempty(anchor_ids)
    Iden = zeros(0,4);
    info = make_pyramid_info(0,0,anchor_observation, ...
        mag_tolerance_used,angle_tolerance_deg,candidate_counts);
    return;
end

% Limit memory and execution time for unusually broad magnitude gates.
if numel(anchor_ids) > max_anchor_candidates
    magnitude_difference = abs( ...
        catalog_mag(anchor_ids)-ordered_magnitudes(1));
    [~,order] = sort(magnitude_difference,'ascend');
    anchor_ids = anchor_ids(order(1:max_anchor_candidates));
    warning('PyramidADSS:AnchorCandidateLimit', ...
        ['锚星候选数超过上限，已保留星等差最小的%d颗候选星。' ...
         '如需扩大搜索，可提高max_anchor_candidates。'], ...
        max_anchor_candidates);
end

%% 4. Prepare KD-tree query radii
radius12 = angular_cap_radius_pyramid(d12,angle_tolerance_deg);
radius13 = angular_cap_radius_pyramid(d13,angle_tolerance_deg);
radius14 = angular_cap_radius_pyramid(d14,angle_tolerance_deg);

Iden = zeros(0,4);
candidate_scores = zeros(0,1);
candidate_count_before_limit = 0;

%% 5. Enumerate four-star pyramid candidates in batches
for batch_start = 1:anchor_batch_size:numel(anchor_ids)

    batch_end = min(batch_start+anchor_batch_size-1,numel(anchor_ids));
    anchor_batch = anchor_ids(batch_start:batch_end);
    anchor_vectors = catalog_vectors(anchor_batch,:);

    % Query spherical caps in batches; exact annulus filtering follows.
    neighbors12 = rangesearch(catalogSearcher,anchor_vectors,radius12);
    neighbors13 = rangesearch(catalogSearcher,anchor_vectors,radius13);
    neighbors14 = rangesearch(catalogSearcher,anchor_vectors,radius14);

    for local_index = 1:numel(anchor_batch)

        id1 = anchor_batch(local_index);
        vector1 = catalog_vectors(id1,:);

        set2 = filter_pyramid_ring( ...
            neighbors12{local_index},vector1,d12,angle_tolerance_deg, ...
            catalog_vectors,catalog_mag,ordered_magnitudes(2), ...
            mag_tolerance_used);

        set3 = filter_pyramid_ring( ...
            neighbors13{local_index},vector1,d13,angle_tolerance_deg, ...
            catalog_vectors,catalog_mag,ordered_magnitudes(3), ...
            mag_tolerance_used);

        set4 = filter_pyramid_ring( ...
            neighbors14{local_index},vector1,d14,angle_tolerance_deg, ...
            catalog_vectors,catalog_mag,ordered_magnitudes(4), ...
            mag_tolerance_used);

        if isempty(set2) || isempty(set3) || isempty(set4)
            continue;
        end

        for index2 = 1:numel(set2)
            id2 = set2(index2);
            if id2 == id1
                continue;
            end

            % Enforce the observed 2-3 and 2-4 angular distances.
            angle23 = acosd(max(-1,min(1, ...
                catalog_vectors(set3,:)*catalog_vectors(id2,:)')));
            valid3 = abs(angle23-d23) <= angle_tolerance_deg;
            set3_for_id2 = set3(valid3);

            angle24 = acosd(max(-1,min(1, ...
                catalog_vectors(set4,:)*catalog_vectors(id2,:)')));
            valid4 = abs(angle24-d24) <= angle_tolerance_deg;
            set4_for_id2 = set4(valid4);

            if isempty(set3_for_id2) || isempty(set4_for_id2)
                continue;
            end

            for index3 = 1:numel(set3_for_id2)
                id3 = set3_for_id2(index3);
                if id3 == id1 || id3 == id2
                    continue;
                end

                % The final 3-4 angular-distance constraint closes the pyramid.
                angle34 = acosd(max(-1,min(1, ...
                    catalog_vectors(set4_for_id2,:)* ...
                    catalog_vectors(id3,:)')));
                set4_for_id3 = set4_for_id2( ...
                    abs(angle34-d34) <= angle_tolerance_deg);

                if isempty(set4_for_id3)
                    continue;
                end

                for index4 = 1:numel(set4_for_id3)
                    id4 = set4_for_id3(index4);

                    if numel(unique([id1,id2,id3,id4])) ~= 4
                        continue;
                    end

                    candidate_ordered = [id1,id2,id3,id4];
                    candidate_original = zeros(1,4);
                    candidate_original(permutation) = candidate_ordered;

                    candidate_count_before_limit = ...
                        candidate_count_before_limit+1;

                    % Score all six angular-distance residuals.
                    candidate_vectors = catalog_vectors(candidate_ordered,:);
                    candidate_angles = [ ...
                        angle_between_pyramid(candidate_vectors(1,:),candidate_vectors(2,:)), ...
                        angle_between_pyramid(candidate_vectors(1,:),candidate_vectors(3,:)), ...
                        angle_between_pyramid(candidate_vectors(1,:),candidate_vectors(4,:)), ...
                        angle_between_pyramid(candidate_vectors(2,:),candidate_vectors(3,:)), ...
                        angle_between_pyramid(candidate_vectors(2,:),candidate_vectors(4,:)), ...
                        angle_between_pyramid(candidate_vectors(3,:),candidate_vectors(4,:))];

                    observed_angles = [d12,d13,d14,d23,d24,d34];
                    score_now = sqrt(mean((candidate_angles-observed_angles).^2));

                    Iden(end+1,:) = candidate_original; %#ok<AGROW>
                    candidate_scores(end+1,1) = score_now; %#ok<AGROW>
                end
            end
        end
    end

    % Periodically keep only the best candidates to bound memory use.
    if size(Iden,1) > 2*max_candidates
        [candidate_scores,order] = sort(candidate_scores,'ascend');
        keep = order(1:max_candidates);
        Iden = Iden(keep,:);
        candidate_scores = candidate_scores(1:max_candidates);
    end
end

%% 6. Remove duplicates and sort by angular-distance residual
if ~isempty(Iden)
    [Iden,unique_index] = unique(Iden,'rows','stable');
    candidate_scores = candidate_scores(unique_index);
    [candidate_scores,order] = sort(candidate_scores,'ascend');
    Iden = Iden(order,:);

    if size(Iden,1) > max_candidates
        Iden = Iden(1:max_candidates,:);
        candidate_scores = candidate_scores(1:max_candidates);
    end
end

info = make_pyramid_info( ...
    candidate_count_before_limit,size(Iden,1),anchor_observation, ...
    mag_tolerance_used,angle_tolerance_deg,candidate_counts);
info.anchor_candidate_count = numel(anchor_ids);
info.candidate_scores_deg = candidate_scores;
info.anchor_permutation = permutation;
info.catalog_star_count = catalog_count;
end

%% ========================================================================
% Local helper functions
%% ========================================================================

function value = get_option_pyramid(options,name,default_value)
if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
end

function X = normalize_pyramid_rows(X)
X = double(X);
row_norm = sqrt(sum(X.^2,2));
if any(~isfinite(row_norm)) || any(row_norm < eps)
    error('PyramidADSS:InvalidDirectionVector', ...
        '方向矢量中存在零向量或非有限值。');
end
X = X./row_norm;
end

function radius = angular_cap_radius_pyramid(angle_deg,tolerance_deg)
outer_angle = min(180,angle_deg+tolerance_deg);
radius = 2*sind(outer_angle/2);
end

function ids = filter_pyramid_ring(raw_ids,anchor_vector,target_angle, ...
    tolerance_deg,catalog_vectors,catalog_mag,target_mag,mag_tolerance)
if isempty(raw_ids)
    ids = zeros(0,1);
    return;
end

raw_ids = raw_ids(:);
cosine = catalog_vectors(raw_ids,:)*anchor_vector(:);
angles = acosd(max(-1,min(1,cosine)));

keep = abs(angles-target_angle) <= tolerance_deg;
if isfinite(mag_tolerance)
    keep = keep & abs(catalog_mag(raw_ids)-target_mag) <= mag_tolerance;
end
ids = raw_ids(keep);
end

function angle_deg = angle_between_pyramid(vector1,vector2)
angle_deg = acosd(max(-1,min(1,dot(vector1,vector2))));
end

function info = make_pyramid_info(candidate_count,returned_count, ...
    anchor_observation,mag_tolerance,angle_tolerance,candidate_counts)
info = struct();
info.candidate_count_before_limit = candidate_count;
info.returned_candidate_count = returned_count;
info.anchor_observation_index = anchor_observation;
info.magnitude_tolerance_used = mag_tolerance;
info.angular_distance_tolerance_deg = angle_tolerance;
info.magnitude_candidate_counts = candidate_counts;
info.anchor_candidate_count = 0;
info.candidate_scores_deg = zeros(0,1);
info.anchor_permutation = [];
info.catalog_star_count = 0;
end
