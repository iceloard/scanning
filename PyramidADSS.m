function Iden = PyramidADSS(StarList,SubCatalog,SubPairLib,SubPairLUT)
NLut = height(SubPairLUT);
e = 3;
n = height(StarList);
lambda = 0.02;
N = height(SubCatalog);

%% 三角形1 矩阵/三元组
mark=zeros(N,3);
Pyramid3StarsC = zeros(1,3);
index12 = ceil(acosd(StarList(1,4:6)*StarList(2,4:6)')/lambda);
l = max(SubPairLUT(max(index12-e,1),1),1);
r = max(SubPairLUT(min(index12+e,NLut),2),1);
Pair12List = SubPairLib(l:r,1:3);
Pair12 = sparse(SubPairLib(l:r,1),SubPairLib(l:r,2),SubPairLib(l:r,3),N,N) + sparse(SubPairLib(l:r,2),SubPairLib(l:r,1),SubPairLib(l:r,3),N,N);


index13 = ceil(acosd(StarList(1,4:6)*StarList(3,4:6)')/lambda);
l = max(SubPairLUT(max(index13-e,1),1),1);
r = max(SubPairLUT(min(index13+e,NLut),2),1);
Pair13List = SubPairLib(l:r,1:3);
Pair13 = sparse(SubPairLib(l:r,1),SubPairLib(l:r,2),SubPairLib(l:r,3),N,N) + sparse(SubPairLib(l:r,2),SubPairLib(l:r,1),SubPairLib(l:r,3),N,N);

index23 = ceil(acosd(StarList(2,4:6)*StarList(3,4:6)')/lambda);
l = max(SubPairLUT(max(index23-e,1),1),1);
r = max(SubPairLUT(min(index23+e,NLut),2),1);
Pair23List = SubPairLib(l:r,1:3);
Pair23 = sparse(SubPairLib(l:r,1),SubPairLib(l:r,2),SubPairLib(l:r,3),N,N) + sparse(SubPairLib(l:r,2),SubPairLib(l:r,1),SubPairLib(l:r,3),N,N);

index14 = ceil(acosd(StarList(1,4:6)*StarList(4,4:6)')/lambda);
l = max(SubPairLUT(max(index14-e,1),1),1);
r = max(SubPairLUT(min(index14+e,NLut),2),1);
Pair14List = SubPairLib(l:r,1:3);
Pair14 = sparse(SubPairLib(l:r,1),SubPairLib(l:r,2),SubPairLib(l:r,3),N,N) + sparse(SubPairLib(l:r,2),SubPairLib(l:r,1),SubPairLib(l:r,3),N,N);

index24 = ceil(acosd(StarList(2,4:6)*StarList(4,4:6)')/lambda);
l = max(SubPairLUT(max(index24-e,1),1),1);
r = max(SubPairLUT(min(index24+e,NLut),2),1);
Pair24List = SubPairLib(l:r,1:3);
Pair24 = sparse(SubPairLib(l:r,1),SubPairLib(l:r,2),SubPairLib(l:r,3),N,N) + sparse(SubPairLib(l:r,2),SubPairLib(l:r,1),SubPairLib(l:r,3),N,N);

index34 = ceil(acosd(StarList(3,4:6)*StarList(4,4:6)')/lambda);
l = max(SubPairLUT(max(index34-e,1),1),1);
r = max(SubPairLUT(min(index34+e,NLut),2),1);
Pair34List = SubPairLib(l:r,1:3);
Pair34 = sparse(SubPairLib(l:r,1),SubPairLib(l:r,2),SubPairLib(l:r,3),N,N) + sparse(SubPairLib(l:r,2),SubPairLib(l:r,1),SubPairLib(l:r,3),N,N);

TwoLeg132 = Pair13 * Pair23;
TwoLeg142 = Pair14 * Pair24;

% TwoLeg314 = Pair13 * Pair14;
% TwoLeg324 = Pair23 * Pair24;


Star12 = Pair12.*TwoLeg132.*TwoLeg142;
[Iden(:,1),Iden(:,2)] = find(Star12);

% for i = 1:height(Iden)
%     Star3_12 = Pair13(:,Iden(i,1)).*Pair23(:,Iden(i,2));
%     Star4_12 = Pair14(Iden(i,1),:).*Pair24(Iden(i,2),:);
%     Star34 = (Star3_12 * Star4_12).*Pair34;
%     [Iden(i,3),Iden(i,4)] = find(Star34);
%     CataIden = SubCatalog(Iden(i,:),1);
% end

end