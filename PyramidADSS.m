function Iden = PyramidADSS(StarList,SubCatalog,SubPairLib,SubPairLUT)
% Pyramid star identification using the six angular-distance constraints
% among the first four observed stars.
%
% Input:
%   StarList    numeric matrix or table; columns 4:6 are unit camera vectors.
%   SubCatalog  catalog matrix/table. Its row order must match SubPairLib.
%   SubPairLib  [catalog_index_1,catalog_index_2,weight] pair library.
%   SubPairLUT  numeric/table lookup table; columns 1:2 are start/end rows.
%
% Output:
%   Iden        candidate catalog-index pairs for observed stars 1 and 2.
%               The caller can complete stars 3 and 4 using the same pair
%               constraints (as done in get_atti_test_1209.m).

lambda = 0.02;
e = 3;

% Support both numeric arrays and MATLAB tables.
if istable(StarList)
    if width(StarList) < 6
        error('PyramidADSS:InvalidStarList', ...
            'StarList至少需要6列，且第4～6列为相机方向矢量。');
    end
    star_vectors = double(StarList{:,4:6});
else
    if size(StarList,2) < 6
        error('PyramidADSS:InvalidStarList', ...
            'StarList至少需要6列，且第4～6列为相机方向矢量。');
    end
    star_vectors = double(StarList(:,4:6));
end

if size(star_vectors,1) < 4
    error('PyramidADSS:InsufficientStars', ...
        'PyramidADSS至少需要4颗观测星。');
end

if istable(SubPairLib)
    SubPairLib = table2array(SubPairLib);
end
if istable(SubPairLUT)
    SubPairLUT = table2array(SubPairLUT);
end
SubPairLib = double(SubPairLib);
SubPairLUT = double(SubPairLUT);

N = size(SubCatalog,1);
if size(SubPairLib,2) < 3 || size(SubPairLUT,2) < 2 || ...
        isempty(SubPairLUT) || N < 1
    error('PyramidADSS:InvalidPairLibrary', ...
        'SubCatalog、SubPairLib或SubPairLUT的格式不正确。');
end

% Six pair-distance constraint matrices for the four pyramid stars.
Pair12 = build_pair_matrix_pyramid( ...
    star_vectors(1,:),star_vectors(2,:), ...
    SubCatalog,SubPairLib,SubPairLUT,lambda,e);
Pair13 = build_pair_matrix_pyramid( ...
    star_vectors(1,:),star_vectors(3,:), ...
    SubCatalog,SubPairLib,SubPairLUT,lambda,e);
Pair23 = build_pair_matrix_pyramid( ...
    star_vectors(2,:),star_vectors(3,:), ...
    SubCatalog,SubPairLib,SubPairLUT,lambda,e);
Pair14 = build_pair_matrix_pyramid( ...
    star_vectors(1,:),star_vectors(4,:), ...
    SubCatalog,SubPairLib,SubPairLUT,lambda,e);
Pair24 = build_pair_matrix_pyramid( ...
    star_vectors(2,:),star_vectors(4,:), ...
    SubCatalog,SubPairLib,SubPairLUT,lambda,e);

% Intersect the direct 1-2 pair with the two independent paths through
% observed stars 3 and 4. This is the original PyramidADSS candidate logic.
TwoLeg132 = Pair13*Pair23;
TwoLeg142 = Pair14*Pair24;
Star12 = Pair12.*TwoLeg132.*TwoLeg142;

[id1,id2] = find(Star12);
Iden = [id1,id2];
end

function Pair = build_pair_matrix_pyramid( ...
    vector1,vector2,SubCatalog,SubPairLib,SubPairLUT,lambda,e)
% Build a symmetric sparse pair matrix from the distance-bin lookup table.
N = size(SubCatalog,1);
NLut = size(SubPairLUT,1);
angle_deg = acosd(max(-1,min(1,dot(vector1,vector2))));
distance_bin = ceil(angle_deg/lambda);

bin_low = max(distance_bin-e,1);
bin_high = min(distance_bin+e,NLut);
if bin_low > bin_high
    Pair = sparse(N,N);
    return;
end

lookup_range = SubPairLUT(bin_low:bin_high,1:2);
valid_range = isfinite(lookup_range(:,1)) & ...
    isfinite(lookup_range(:,2)) & ...
    lookup_range(:,1) >= 1 & ...
    lookup_range(:,2) >= lookup_range(:,1);

if ~any(valid_range)
    Pair = sparse(N,N);
    return;
end

first_row = max(1,round(min(lookup_range(valid_range,1))));
last_row = min(size(SubPairLib,1), ...
    round(max(lookup_range(valid_range,2))));

if first_row > last_row
    Pair = sparse(N,N);
    return;
end

pair_rows = SubPairLib(first_row:last_row,1:3);
valid_pair = all(isfinite(pair_rows),2) & ...
    pair_rows(:,1) >= 1 & pair_rows(:,1) <= N & ...
    pair_rows(:,2) >= 1 & pair_rows(:,2) <= N;

pair_rows = pair_rows(valid_pair,:);
if isempty(pair_rows)
    Pair = sparse(N,N);
    return;
end

Pair = sparse(pair_rows(:,1),pair_rows(:,2),pair_rows(:,3),N,N) + ...
       sparse(pair_rows(:,2),pair_rows(:,1),pair_rows(:,3),N,N);
end
