function  hb1dae
%HB1DAE  Stiff differential-algebraic equation (DAE) from a
%        conservation law.
%   HB1DAE runs a demo of the solution of a stiff differential-algebraic
%   equation (DAE) system expressed as a problem with a singular
%   mass matrix,
%   M*y' = f(t,y).
%
%   The Robertson problem coded in HB1ODE is a classic test problem for
%   codes that solve stiff ODEs.  The problem is
%
%         y(1)' = -0.04*y(1) + 1e4*y(2)*y(3)
%         y(2)' =  0.04*y(1) - 1e4*y(2)*y(3) - 3e7*y(2)^2
%         y(3)' =  3e7*y(2)^2
%
%   It is to be solved with initial conditions y(1) = 1, y(2) = 0, y(3) = 0
%   to steady state.
%
%   The differential equations satisfy a linear conservation law
%
%         y(1)' + y(2)' + y(3)' = 0
%
%   or, in terms of the solution and specified initial conditions,
%
%        y(1) + y(2) + y(3) = 1
%
%   This algebraic equation can be used to determine y(3) in the
%   problem posed as the DAE:
%
%         y(1)' = -0.04*y(1) + 1e4*y(2)*y(3)
%         y(2)' =  0.04*y(1) - 1e4*y(2)*y(3) - 3e7*y(2)^2
%            0  =  y(1) + y(2) + y(3) - 1
%
%   This problem is used as an example in the prolog to LSODI [1].  Though
%   consistent initial conditions are obvious, the guess y(3) = 1e-3
%   is used to test initialization.  A logarithmic scale is appropriate
%   for plotting the solution on the long time interval.  y(2) is small
%   and its major change takes place in a relatively short time.
%   Accordingly, the prolog to LSODI specifies a much smaller absolute
%   error tolerance on this component. Also, when plotting it with the
%   other components, it is multiplied by 1e4. The natural output of the
%   code does not show clearly the behavior of this component, so
%   additional output is specified for this purpose.
%
%   [1]  A.C. Hindmarsh, LSODE and LSODI, two new initial value ordinary
%        differential equation solvers, SIGNUM Newsletter, 15 (1980),
%        pp. 10-11.
%
%   See also ODE15S, ODE23T, ODESET, HB1ODE, FUNCTION_HANDLE.

%   Mark W. Reichelt and Lawrence F. Shampine, 3-6-98
%   Copyright 1984-2005 The MathWorks, Inc.
%   $Revision: 1.10.4.2 $

%  A constant, singular mass matrix
M = [1 0 0
    0 1 0
    0 0 0];
%  Inconsistent initial conditions, the guess y(3) = 1e-3
%  is used to test initialization.
y0 = [1; 0;1e-3;];

tspan = [0 4*logspace(-6,6)];

%  The 'MassSingular' property is ignored in ODEBIM. No matter whether the
%  mass matrix is singular or not, the solver increases the 'DaeIndex'
%  property which is a 1-by-3 or 3-by-1 vector. The DaeIndex
%  vector [Index1,Index2,Index3] indicate the variables y(1),
%  y(2),...,y(Index1) are the index-1 ones, y(Index1+1),
%  y(Index1+2),...,y(Index1+Index2) are the index-2 ones,
%  and y(Index1+Index2+1), y(Index1+Index2+2),...,
%  y(Index1+Index2+Index3) are the index-3 ones. So the sum of
%  vector DaeIndex is equal to the length of y.

options = odeset('Mass',M,'Jacobian',@jac,'InitialStep',1e-7,...
    'RelTol',1e-6,'AbsTol',[1e-6 1e-12 1e-6],'Vectorized','on',...
    'DaeIndex',[3;0;0]);

[t,y] = odebim(@f,tspan,y0,options);

y(:,2) = 1e4*y(:,2);

figure;
semilogx(t,y);
ylabel('10^4 \cdot y(:,2)');
legend('y_1','10^4 \cdot y_2','y_3')
title('Robertson DAE problem with a Conservation Law, solved by ODEBIM');
xlabel('This is equivalent to the stiff ODEs coded in HB1ODE.');

% --------the 'Vectorized' property is set 'on'----------------------------
    function out = f(~,y)
        out = [ -0.04*y(1,:) + 1e4*y(2,:).*y(3,:)
                 0.04*y(1,:) - 1e4*y(2,:).*y(3,:) - 3e7*y(2,:).^2
                 y(1,:) + y(2,:) + y(3,:) - 1 ];
    end

    function dydt = jac(~,y)
        dydt = [ -0.04       1e4*y(3,:)                1e4*y(2,:);
                  0.04      -1e4*y(3,:)-6e7*y(2,:)    -1e4*y(2,:);
                     1         1                       1];
    end
end