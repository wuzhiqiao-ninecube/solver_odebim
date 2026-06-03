function  pharmacokinetics
%pharmacokinetics
%
%   See also ODEBIM, ODE15S, ODE23S, ODE23T, ODE23TB, ODESET, FUNCTION_HANDLE.

%   Mark W. Reichelt and Lawrence F. Shampine, 3-23-94, 4-19-94
%   Copyright 1984-2004 The MathWorks, Inc.
%   $Revision: 1.18.4.2 $  $Date: 2005/06/21 19:27:44 $

% Problem parameter, shared with nested functions.

a = 6;
b = 0.6;
options = odeset('Jacobian',@J);

%------------------------- correct solution -------------------------------
t1 = [0; 1/24];
t2 = [1/24;1];
y_total = [0, 0];
t_total = [0];

for i=0:9
    [t,y]=odebim(@f,t1+i,y_total(end,:),options);
    t_total = [t_total;t];
    y_total = [y_total;y];
    [t,y]=odebim(@f,t2+i,y_total(end,:),options);
    t_total = [t_total;t];
    y_total = [y_total;y];
end

%----------------------------wrong solution--------------------------------
% y0 = [0 0];
% tspan = 0:1/24:10;
% [t_total,y_total]=odebim(@f,tspan,y0,options);

%-----------------------------output---------------------------------------
figure % create new figure
plot(t_total,y_total(:,1))
title('intestine')
xlabel('days')
figure
plot(t_total,y_total(:,2))
title('blood')
xlabel('days')
% -----------------------------------------------------------------------
% Nested functions -- a, b is provided by the outer function.
%

    function dydt = f(t,y)
        % Derivative function.
        if mod(t*24,24)<=1
            uptake = 2;
        else
            uptake = 0;
        end
        
        dydt = [  -a*y(1)+uptake
            a*y(1)-b*y(2) ];
    end
% -----------------------------------------------------------------------

    function dfdy = J(~,y)
        % Jacobian function.
        dfdy = [   -a  0
            a    -b ];
    end

end  % pharmacokinetics
