function weissingerdae
%WEISSINGERDAE  Solve the Weissinger implicit differential equation
%   as linearly implicit DAEs
%
%   See also ODEBIM, ODESET, FUNCTION_HANDLE.
%
%   Wu Zhiqiao     03-05-07
%   $Revision: 1.0.0.1 $  $Date: 2014/10/26 20:18:13 $

% calculate the consistent initial condition
yp0 = 0;  % Make a starting guess at the solution
options = optimoptions('fsolve','Display','iter'); % Option to display output
[yp,fval] = fsolve(@myfun,yp0,options);
    function F = myfun(yp)
        t=1;y = sqrt(6)/2;
        F = t*y^2 * yp^3 - y^3 * yp^2 + t*(t^2 + 1)*yp - t^2 * y;
    end


% the consistent initial condition
y0 = [sqrt(6)/2; yp];
tspan = [1 10];
Mass = [1,0;0,0];
options = odeset('Mass',Mass,'Stats','on','DaeIndex',[2,0,0]);
tic
[t,y] = odebim(@F,tspan,y0,options);
toc
    function dy = F(t,y)
        dy = [y(2)
            t*y(1)^2 * y(2)^3 - y(1)^3 * y(2)^2 + t*(t^2 + 1)*y(2) - t^2 * y(1)];
    end
ytrue = sqrt(t.^2 + 0.5);
figure;
plot(t,y(:,1),t,ytrue,'o');
yptrue = t./sqrt(t.^2 + 0.5);
figure;
plot(t,y(:,2),t,yptrue,'o');
% clear
% syms t real
% y = sqrt(t^2+1/2)
% yp = diff(y,t)
% yp2 = diff(yp,t)
% y = simplify(subs(y,t,1))
% yp = simplify(subs(yp,t,1))
% yp2 = simplify(subs(yp2,t,1))
end