function hb1ode
%HB1ODE  Stiff problem 1 of Hindmarsh and Byrne.
%   HB1ODE runs a demo of the solution of the original Robertson chemical
%   reaction problem on a very long interval.  Because the components tend to
%   a constant limit, it tests reuse of Jacobians.  The equations themselves
%   can be unstable for negative solution components, which is admitted by
%   the error control.  Many codes can, therefore, go unstable on a long time
%   interval because a solution component goes to zero and a negative
%   approximation is entirely possible.  The default interval is the
%   longest for which the Hindmarsh and Byrne code EPISODE is stable.  The
%   system satisfies a conservation law which can be monitored:
%
%       y(1) + y(2) + y(3) = 1
%
%   A. C. Hindmarsh and G. D. Byrne, Applications of EPISODE: An
%   Experimental Package for the Integration of Ordinary Differential
%   Equations, in Numerical Methods for Differential Systems, L. Lapidus and
%   W. E. Schiesser eds., Academic Press, Orlando, FL, 1976, pp 147-166.
%
%   See also ODEBIM, ODE15S, ODE23S, ODE23T, ODE23TB, ODESET, FUNCTION_HANDLE.

%
%   Wu Zhiqiao
%   $Revision: 1.0.0.1 $  $Date: 2014/11/1 14:30:13 $

y0 = [1; 0; 0];
tspan = [0 4*logspace(-6,6)];
options = odeset('Jacobian',@jac,'RelTol',1e-6,...
    'AbsTol',[1e-6 1e-12 1e-6],'Stats','on');
tic
[t,y] = odebim(@f,tspan,y0,options);
toc

figure;
y(:,2) = 1e4*y(:,2);
semilogx(t,y);
ylabel('10^4 \cdot y(:,2)');
legend('y_1','10^4 \cdot y_2','y_3')
title('Robertson ODE problem solved by ODEBIM');

% --------------------------------------------------------------------------
    function dydt = f(~,y)
        dydt = [ (-0.04*y(1) + 1e4*y(2)*y(3))
            (0.04*y(1) - 1e4*y(2)*y(3) - 3e7*y(2)^2)
            3e7*y(2)^2 ];
    end

    function dydt = jac(~,y)
        dydt = [ -0.04     1e4*y(3)              1e4*y(2);
            0.04  -1e4*y(3)-2*3e7*y(2)    -1e4*y(2);
            0        2*3e7*y(2)                   0];
    end
end
