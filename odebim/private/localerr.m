function [z,nerr,nerrup,nlinsys] = localerr(m,f0,f,h,...
          scal,nlinsys,vmax,imas,m0,k,ord_ind,...
          index1,index2,L,U,P,Q)
%LOCALERR  局部截断误差估计 (6-12阶方法使用)
%
%  步骤:
%    1. z1 = truncam(...): 计算原始截断误差 (向后差分)
%    2. z2 = theta\z1: 第一次线性求解
%    3. Richardson 外推:
%       z3 = theta\(2*z1 - z2): 第二次求解
%       z3 = theta\(z1 - z3):   第三次求解
%    4. 加权缩放:
%       z2 *= vmax(1)  — 当前阶误差估计
%       z3 *= vmax(2)  — 高一阶误差估计
%    5. nerr = norm1(scal, [z2, z3]): 加权范数
%
%  ODE 与 DAE 的区别:
%    ODE: 直接对 z 操作
%    DAE: 在线性求解前后左乘质量矩阵 M
%         且不同指标变量使用不同的 vmax 缩放
z(:,1) = truncam(m,f0,f,h,ord_ind);
z(:,2) = z(:,1);
z(:,2) = sollu(L,U,P,Q,z(:,2));
if ((imas+1)==1)
%     ode case
    z(:,3)=2d0*z(:,1)-z(:,2);
    z(:,3) = sollu(L,U,P,Q,z(:,3));
    z(:,3)=z(:,1)-z(:,3);
    z(:,3) = sollu(L,U,P,Q,z(:,3));
    z(:,2)=vmax(1)*z(:,2);
    z(:,3)=vmax(2)*z(:,3);
    z(:,4)=vmax(3)*z(:,3);
    [nerr,nerrup] = norm1(m,2,scal,z(:,2:3));
    nlinsys = nlinsys + 3;
else
%    dae case

    z(:,3) = m0*z(:,2);
    z(:,3)=2d0*z(:,1)-z(:,3);

    z(:,3) = sollu(L,U,P,Q,z(:,3));

    z(:,4) = m0*z(:,3);
    z(:,3)=z(:,1)-z(:,4);

    z(:,3) = sollu(L,U,P,Q,z(:,3));
    
    z(1:index1,2)=vmax(1)*z(1:index1,2);
    z(1:index1,3)=vmax(2)*z(1:index1,3);
    
    z(index1+1:index1+index2,2)=vmax(2)*z(index1+1:index1+index2,2);
    z(index1+1:index1+index2,3)=vmax(2)*z(index1+1:index1+index2,3);
    
    z(index1+index2+1:m,2)=vmax(3)*z(index1+index2+1:m,2);
    z(index1+index2+1:m,3)=vmax(3)*z(index1+index2+1:m,3)/3;

    [nerr,nerrup] = norm1(m,2,scal,z(:,2:3));
end