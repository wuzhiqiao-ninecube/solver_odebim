function pleiode
%PLEIODE consists of a nonstiff system of 14 special second order
%  differential equations rewritten to first order form, thus providing
%  a nonstiff system of ordinary differential equations of dimension 28.
%  The formulation and data have been taken from
%    E. Hairer, S.P. Norsett, and G. Wanner. Solving Ordinary Differential
%    Equations I: Nonstiff Problems. Springer-Verlag, second revised edition, 1993.
%
%  The Pleiades problem is a celestial mechanics problem of seven stars in
%  the plane of coordinates x_i,y_i and masses m_i = i (i = 1,...,7).
%  We obtain the formulation of the problem by means of some mechanical considerations.
%
%   See also ODEBIM, ODE45, ODESET, FUNCTION_HANDLE.
%
%   Wu Zhiqiao     03-05-07
%   $Revision: 1.0.0.1 $  $Date: 2007/03/13 11:30:13 $

options = odeset('Jacobian',@jac);
y0=[ 3,3,-1,-3,2,-2,2,  3,-3,2,0,0,-4,4,...
    0,0,0,0,0,1.75,-1.5,  0,0,0,-1.25,1,0,0];
vt = cputime;
[t,y] = odebim(@plei,0:0.01:3,y0,options);
vt = cputime-vt

%---------------------------plot the orbits of seven stars----------------- 
scrsz = get(0,'ScreenSize');
figure('Position',scrsz);
grid on;
hold on;
xlim([-3.5,3.5]);
ylim([-4,5.5]);
for k = 1:7
    text(y(1,k),y(1,k+7),[num2str(k),'i'])
end

for g = 1:5:length(y(:,1))-1
    for k = 1:7
        plot(y(g:g+5,k),y(g:g+5,k+7));
    end
    pause(0.5)
end

for k = 1:7
    text(y(end,k),y(end,k+7),[num2str(k),'f'])
end
% -----------------------------------------------------------------------
% Nested function
%
    function f = plei(~,y)
        f = zeros(28,1);
        for i=1:7
            sumx = 0;
            sumy = 0;
            for j=1:7
                mj = j;
                rij = (y(i)-y(j))^2+(y(i+7)-y(j+7))^2;
                rij32 = rij^(3/2);
                if (j~=i)
                    sumx = sumx+mj*(y(j)-y(i))/rij32;
                    sumy = sumy+mj*(y(j+7)-y(i+7))/rij32;
                end
            end
            f(i+14) = sumx;
            f(i+21) = sumy;
        end
        for i=1:14
            f(i) = y(i+14);
        end
    end
% -----------------------------------------------------------------------
% Nested function
%
    function dfdy = jac(~,y)
        dfdy = sparse(28,28);
        for i=1:14
            dfdy(i,14+i)=1;
        end
        for i=2:7
            mi=i;
            for j=1:i-1
                mj=j;
                rij=(y(i)-y(j))^2+(y(i+7)-y(j+7))^2;
                rij32=rij^1.5;
                rij52=rij^2.5;
                fjh=(1-3*(y(j)-y(i))^2/rij)/rij32;
                dfdy(i+14,j)=mj*fjh;
                dfdy(j+14,i)=mi*fjh;
                fjh=(1-3*(y(j+7)-y(i+7))^2/rij)/rij32;
                dfdy(i+21,j+7)=mj*fjh;
                dfdy(j+21,i+7)=mi*fjh;
                fjh=-3*(y(j)-y(i))*(y(j+7)-y(i+7))/rij52;
                dfdy(i+14,j+7)=mj*fjh;
                dfdy(j+14,i+7)=mi*fjh;
                dfdy(i+21,j)=mj*fjh;
                dfdy(j+21,i)=mi*fjh;
            end
        end
        for i=1:7
            sumxx=0;
            sumxy=0;
            sumyy=0;
            for j=1:7
                if (j~=i)
                    sumxx=sumxx+dfdy(i+14,j);
                    sumxy=sumxy+dfdy(i+14,j+7);
                    sumyy=sumyy+dfdy(i+21,j+7);
                end
            end
            dfdy(i+14,i)=-sumxx;
            dfdy(i+14,i+7)=-sumxy;
            dfdy(i+21,i)=-sumxy;
            dfdy(i+21,i+7)=-sumyy;
        end
    end

end