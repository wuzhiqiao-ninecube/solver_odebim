function [z,nerrup] = errup(m,k,ord_ind,z,h,...
          h0,h00,vmax,scal,index1,index2,L,U,P,Q)
%ERRUP  升阶判据 — 估计高一阶方法的误差
%
%  利用当前步和历史步的截断误差信息，通过 Richardson 外推
%  估计高一阶方法的截断误差。
%
%  ord_ind == 1 (从4阶升到6阶):
%    使用当前步和上一步的误差: z_up = cp*(z_curr - z_prev*(h/h0)^(k+1))
%    cp = 2/k * h/(h+h0): 与步长比有关的缩放因子
%
%  ord_ind > 1 (更高阶):
%    使用当前步和前两步的误差: 三点 Richardson 外推
%    z_up = cp*(cp0*z_curr - cp1*z_prev1 + cp2*z_prev2)
%    cp = 8*h^2 / (cp0*cp1*cp2*k^2)
%
%  输出 nerrup: 高一阶误差的加权范数
%  用于计算效率指数 fi 以决定是否升阶
if(ord_ind==1)
      cp  = 2d0/(k)*h/(h+h0);
      dbk = (k+1);
      dh  = (h/h0)^dbk;
      z(:,2) = cp *( z(:,1) - z(:,k+1)*dh );
else
      dbk = (k+1);
      dh  = (h/h0)^dbk;
      dh0 = (h/h00)^dbk;
      cp0 = h0+h00;
      cp2 = h+h0;
      cp1 = cp0+cp2;
      cp = cp0*cp1*cp2*(k*k);
      cp = 8d0*h^2d0/cp;
      z(:,2)= cp *(  cp0*z(:,1)- cp1*z(:,k+1)*dh +...
                        cp2*z(:,k+2)*dh0 );
end
z(:,2) = sollu(L,U,P,Q,z(:,2));

z(1:index1+index2,2)=vmax(1)*z(1:index1+index2,2);
z(index1+index2+1:m,2)=vmax(2)*z(index1+index2+1:m,2);


[nerrup,dh] = norm1(m,1,scal,z(:,2));
