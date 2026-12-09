function [cal_att,current_att,qout]=Quest_2Mass(ww_cal,vv_cal)        %根据星点在星敏感器坐标系和天球坐标系下的方向矢量解算姿态
%ww_cal表示多个星点在星敏感器坐标系下的方向矢量,多行3列数组，每行表示方向矢量的[x,y,z]坐标
%vv_cal表示多个星点在天球坐标系下的方向矢量，多行3列数组，每行表示方向矢量的[x,y,z]坐标
%cal_att表示四元数解算出的三轴姿态，弧度制
%current_att表示根据四元数计算得到的旋转矩阵
%qout表示根据参考矢量和观测矢量计算得到的四元数

qout=quest_new(ww_cal,vv_cal);                      %qout表示计算得到的四元数，qout=q(4)+q(1)i+q(2)j+q(3)k
current_att=zeros(3,3);
%旋转矩阵的转置就是旋转矩阵的逆，所以此处表示的是从星敏感器坐标系到天球坐标系的旋转矩阵，与从星敏感器坐标系转到天球坐标系的旋转矩阵互为转置关系
% 按照JPL公式的四元数转旋转矩阵公式，ij=-k，ijk=1，
current_att(1,1)=qout(1)*qout(1)-qout(2)*qout(2)-qout(3)*qout(3)+qout(4)*qout(4);
current_att(1,2)=2*(qout(1)*qout(2)+qout(3)*qout(4));
current_att(1,3)=2*(qout(1)*qout(3)-qout(2)*qout(4));
current_att(2,1)=2*(qout(1)*qout(2)-qout(3)*qout(4));
current_att(2,2)=-qout(1)*qout(1)+qout(2)*qout(2)-qout(3)*qout(3)+qout(4)*qout(4);
current_att(2,3)=2*(qout(2)*qout(3)+qout(1)*qout(4));
current_att(3,1)=2*(qout(1)*qout(3)+qout(2)*qout(4));
current_att(3,2)=2*(qout(2)*qout(3)-qout(1)*qout(4));
current_att(3,3)=-qout(1)*qout(1)-qout(2)*qout(2)+qout(3)*qout(3)+qout(4)*qout(4);

% 按照Hamilton公式的四元数转旋转矩阵公式，ij=k，ijk=-1
% current_att(1,1)=qout(1)*qout(1)-qout(2)*qout(2)-qout(3)*qout(3)+qout(4)*qout(4);
% current_att(1,2)=2*(qout(1)*qout(2)-qout(3)*qout(4));
% current_att(1,3)=2*(qout(1)*qout(3)+qout(2)*qout(4));
% current_att(2,1)=2*(qout(1)*qout(2)+qout(3)*qout(4));
% current_att(2,2)=-qout(1)*qout(1)+qout(2)*qout(2)-qout(3)*qout(3)+qout(4)*qout(4);
% current_att(2,3)=2*(qout(2)*qout(3)-qout(1)*qout(4));
% current_att(3,1)=2*(qout(1)*qout(3)-qout(2)*qout(4));
% current_att(3,2)=2*(qout(2)*qout(3)+qout(1)*qout(4));
% current_att(3,3)=-qout(1)*qout(1)-qout(2)*qout(2)+qout(3)*qout(3)+qout(4)*qout(4);

%此处与书中公式不同的原因应该是旋转的顺序不同，书中的顺序为先绕x轴旋转，再绕y，最后绕z，所以与此处的参数不一样。此处的方向暂时还没有计算出来

%由于使用的函数时atan和asin，所以输出的是弧度制
ra=atan(current_att(3,2)/current_att(3,1));     %赤经，偏航角
dec=asin(current_att(3,3));                     %赤纬，俯仰角
roll=atan(-current_att(1,3)/current_att(2,3));  %横滚角
%再根据一些数值的情况，判断其对应的姿态角在pi~2pi还是0~pi
if current_att(3,1)<0                       
    ra=pi+ra;
end
if current_att(3,1)>0 && current_att(3,2)<0
    ra=2*pi+ra;
end
% cal_att=[ra,dec,roll];
roll2=atan2(current_att(1,3),current_att(2,3));
cal_att=[ra,dec,roll2]*180/pi;

% qra=[cos((ra+pi/2)/2),0,0,sin((ra+pi/2)/2)];
% qdec=[cos((pi/2-dec)/2),sin((pi/2-dec)/2),0,0];
% qroll=[cos(roll/2),0,0,sin(roll/2)];
% 
% qra_t=quatconj(qra);
% qdec_t=quatconj(qdec);
% qroll_t=quatconj(qroll);

end

function qout=quest_new(ww_cal,vv_cal)
%ww_cal表示多个星点在星敏感器坐标系下的方向矢量,多行3列数组，每行表示方向矢量的[x,y,z]坐标
%vv_cal表示多个星点在天球坐标系下的方向矢量，多行3列数组，每行表示方向矢量的[x,y,z]坐标
%qout表示经过校正之后的四元数？？？校正原理没有搞明白
qout=quest_s_eig(ww_cal,vv_cal);                                        %qout表示根据得到的最大特征值id找到的最优四元数
if abs(qout(4))>0.5
	return;
end
if abs(qout(1))>=abs(qout(2)) && abs(qout(1))>=abs(qout(3))
	vv_cal(:,2:3)=-vv_cal(:,2:3);
	qout=quest_s_eig(ww_cal,vv_cal);
	qout=[-qout(4);qout(3);-qout(2);qout(1)];
	return;
end
if abs(qout(2))>=abs(qout(3))
	vv_cal(:,[1,3])=-vv_cal(:,[1,3]);
	qout=quest_s_eig(ww_cal,vv_cal);
	qout=[-qout(3);-qout(4);qout(1);qout(2)];
	return;
end
vv_cal(:,1:2)=-vv_cal(:,1:2);
qout=quest_s_eig(ww_cal,vv_cal);
qout=[qout(2);-qout(1);-qout(4);qout(3)];
end

function qout=quest_s_eig(ww_cal,vv_cal)            %建立最小二次的最优四元数损失函数，其中是该损失函数最小的最优四元数估计即为K矩阵的最大特征值对应的特征向量
%ww_cal表示多个星点在星敏感器坐标系下的方向矢量,多行3列数组，每行表示方向矢量的[x,y,z]坐标
%vv_cal表示多个星点在天球坐标系下的方向矢量，多行3列数组，每行表示方向矢量的[x,y,z]坐标
%qout表示使该损失函数最小的最优四元数估计，即为K矩阵的最大特征值对应的特征向量

z=zeros(3,1);
%计算损失函数的K矩阵
vectornum=size(ww_cal,1);                                               %vectornum表示ww_cal中的行数，即星点数目，将该数据作为损失函数的权重，即ak=1/vectornum;
thigma=sum(ww_cal(:).*vv_cal(:))/vectornum;                             %thigma表示tr(B)=Σak·vk·wk
z(1)=(ww_cal(:,2)'*vv_cal(:,3)-ww_cal(:,3)'*vv_cal(:,2))/vectornum;     %z表示Z=Σak·vk×wk
z(2)=(ww_cal(:,3)'*vv_cal(:,1)-ww_cal(:,1)'*vv_cal(:,3))/vectornum;
z(3)=(ww_cal(:,1)'*vv_cal(:,2)-ww_cal(:,2)'*vv_cal(:,1))/vectornum;
s=(ww_cal'*vv_cal+vv_cal'*ww_cal)/vectornum;                            %s表示s=B+B'=Σak·（wk'·vk + wk·vk'）
K=[s-thigma*eye(3),z;z',thigma];                                        %K=[s-thigma*I,Z;Z',thigma];



[qs,lambda]=eig(K);                                                     %lambda表示K的所有特征值构成的对角阵，qs表示对应的所有特征向量
[~,id]=min(abs(diag(lambda)-1));                                        %id表示计算得到的最大特征值所在的列数，由于该情况下特征值不会大于1，所以所有特征值-1之后最小的即为原始特征值最大的那个
qout=qs(:,id);                                                          %qout表示根据得到的最大特征值id找到的最优四元数
end





