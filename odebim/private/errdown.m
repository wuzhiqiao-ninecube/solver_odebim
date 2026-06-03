function [z,nerrdown,nlinsys] = errdown(m,f0,f,h,scal,...
    nlinsys,vmax,qinf,k,ord_ind,index1,index2,L,U,P,Q)
%ERRDOWN  降阶判据 — 估计低一阶方法的误差
%
%  使用低一阶的截断误差公式 truncam(..., ord_ind-1) 来估计
%  降阶后的误差大小。
%
%  步骤:
%    1. 计算低阶截断误差 z = truncam(m, f0, f, h, ord_ind-1)
%    2. 线性求解: z = theta\z
%    3. DAE 分层缩放: 不同指标变量使用不同的 vmax
%    4. nerrdown = norm1(scal, z): 低阶误差的加权范数
%
%  若 nerrdown 表明低阶可接受且效率更高，则降阶
z(:,1) = truncam(m,f0,f,h,ord_ind-1);

z(:,1) = sollu(L,U,P,Q,z(:,1));

if (qinf)
    vmaxl=vmax(2);
else
    vmaxl=vmax(1);
end

z(1:index1,1)=vmaxl*z(1:index1,1);
z(index1+1:index1+index2,1)=vmax(2)*z(index1+1:index1+index2,1);
z(index1+index2+1:m,1)=vmax(3)*z(index1+index2+1:m,1);

[nerrdown,vmaxl] = norm1(m,1,scal,z(:,1));
nlinsys = nlinsys + 1;
