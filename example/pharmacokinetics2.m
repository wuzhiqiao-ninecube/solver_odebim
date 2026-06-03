function  pharmacokinetics2
%pharmacokinetics
%
%   See also ODEBIM, ODE15S, ODE23S, ODE23T, ODE23TB, ODESET, FUNCTION_HANDLE.

%   Mark W. Reichelt and Lawrence F. Shampine, 3-23-94, 4-19-94
%   Copyright 1984-2004 The MathWorks, Inc.
%   $Revision: 1.18.4.2 $  $Date: 2005/06/21 19:27:44 $

% Problem parameter, shared with nested functions.


b = 0.6;
options = odeset('Jacobian',@J,'Refine',4);

%------------------------- correct solution -------------------------------

y_total = [0];
t_total = [0];

for i=0:9
    [t,y]=odebim(@f,[t_total(end)+eps,i+1],y_total(end)+40,options);
    t_total = [t_total;t];
    y_total = [y_total;y];
end

%----------------------------wrong solution--------------------------------
% y0 = [0 0];
% tspan = 0:1/24:10;
% [t_total,y_total]=odebim(@f,tspan,y0,options);

%-----------------------------output---------------------------------------
figure % create new figure
plot(t_total,y_total)
title('blood')
xlabel('days')
% -----------------------------------------------------------------------
% Nested functions -- a, b is provided by the outer function.
%

    function dydt = f(t,y)
        % Derivative function.
        dydt = -b*y;
    end
% -----------------------------------------------------------------------

    function dfdy = J(~,y)
        % Jacobian function.
        dfdy = -b;
    end

end  % pharmacokinetics2
