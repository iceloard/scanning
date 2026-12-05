function att=rand_att(num)
att=zeros(num,3);
for i=1:num
    %姿态
    att0=rand(3,1);     %随机姿态
    ra=2*pi*att0(1,1);   %赤经，弧度
    % dec=pi*att(2,1)-0.5*pi; %赤纬
    sindec=1-2*att0(2,1);%使姿态满足均匀分布
    dec=asin(sindec);   %赤纬，弧度
    roll=2*pi*att0(3,1); %滚动角，弧度
    att(i,:)=[ra dec roll]; %曝光中心时刻的姿态
end