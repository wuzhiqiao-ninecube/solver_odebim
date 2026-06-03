function troposphericAirPollutionOde
%troposphericAirPollutionOde is a stiff system of 4 non-linear Ordinary
%   Differential Equations.
%   It illustrate the mass action law by the following three reactions
%   between oxygen O_2, atomic oxygen O, nitrogen oxide NO, and nitrogen
%   dioxide NO_2
%                   k_1
%      NO_2 + hv  ------->  NO + O
%                   k_2
%         O + O_2 ------->  O_3
%                   k_3
%        NO + O_3 ------->  O_2 + NO_2
%   These reactions are basic to any tropospheric air pollution model. 
%   The first reaction is photochemical and says that NO and O are formed 
%   from N02 by photo-dissociation caused by solar radiation, indicated 
%   by hv. This depends on the time of the day and therefore k_1 = k_1 (t).
%   We consider the concentrations u_1 = [0], u_2 = [NO], u_3 = [N02],
%   u_4 = [O_3].The oxygen concentration [0_2] is treated as constant,
%   and we assume there is a constant source term sigma_2 simulating
%   emission of nitrogen oxide.
%   The corresponding ODE system reads
%      /dot{u}_1(t)=k_1(t)*u_3(t) - k_2*u_l(t),
%      /dot{u}_2(t)=k_1(t)*u_3(t) - k_3*u_2(t)*u_4(t) + sigma_2,
%      /dot{u}_3(t)=k_3*u_2(t)*u_4(t) - k_1(t)*u_3(t),
%      /dot{u}_4(t)=k_2*u_l(t) - k_3*u_2(t)*u_4(t),
%   We see immediately that
%    /dot{u}_1(t)+/dot{u}_3(t)+/dot{u}_4(t)=0
%    /dot{u}_2(t)+/dot{u}_3(t)=sigma_2
%   It is described by Verwer in
%   J.G. Verwer. Gauss-Seidel iteration for stiff ODEs from chemical
%   kinetics. SIAM J. Sci. Comput., 15(5):1243-1259, 1994.
%
%   See also ODEBIM, ODE15S, ODESET, FUNCTION_HANDLE.
%
%   Wu Zhiqiao     03-05-07
%   $Revision: 1.0.0.1 $  $Date: 2007/03/13 11:30:13 $
%
% Problem parameter, shared with the nested function.
k_2  = 1e5;
k_3  = 1e-16;
sigma_2=1e6;

options = odeset('Jacobian',@jac,'AbsTol',0.08*[1e-2,1e3,1e2,1e2],'RelTol',1e-11,'Stats','on');
u0 =  zeros(4,1);
u0(2)  = 1.3e8;
u0(3)  = 5.0e11;
u0(4)  = 8.0e11;
tstart=14400;
tend=504000;
% tspan = [tstart:30:tend]
% k_1 = zeros(size(tspan),'like',tspan);
% for index = 1:length(tspan)
% k_1(index) = computek_1(tspan(index));
% end
% plot(tspan/3600/24,k_1)

[t,y] = odebim(@pollu,[tstart tend],u0,options);

figure(1);
subplot(2,2,1); plot(t/3600/24,y(:,1));title('u_{1}');
subplot(2,2,2); plot(t/3600/24,y(:,2));title('u_{2}');
subplot(2,2,3); plot(t/3600/24,y(:,3));title('u_{3}');
subplot(2,2,4); plot(t/3600/24,y(:,4));title('u_{4}');


yp = zeros(size(y),'like',y);
for index = 1:length(t)
yp(index,:) =  pollu(t(index),y(index,:));
end
figure(2)
subplot(2,1,1);
plot(t/3600/24,yp(:,1)+yp(:,3)+yp(:,4));
title('$\dot{u}_{1}+\dot{u}_{3}+\dot{u}_{4}$','interpreter','latex');
subplot(2,1,2);
plot(t/3600/24,yp(:,2)+yp(:,3)-sigma_2);
title('$\dot{u}_{2}+\dot{u}_{3}-{\sigma}_{2}$','interpreter','latex');

% -----------------------------------------------------------------------
% Nested function, parameter is provided by the outer function.
%
    function f = pollu(t,u)
        k_1= computek_1(t);
        f = zeros(4,1);
        r( 1) = k_1 *u(3);
        r( 2) = k_2 *u(1);
        r( 3) = k_3 *u(2)*u(4);

        f(1)  = r(1)-r(2);
        f(2)  = r(1)-r(3)+sigma_2;
        f(3)  = r(3)-r(1);
        f(4)  = r(2)-r(3);
    end
% -----------------------------------------------------------------------
% Nested function, parameter is provided by the outer function.
%
    function dfdy = jac(t,u)
        k_1= computek_1(t);
        dfdy = zeros(4,4);
        dfdy(1,1)   = -k_2;
        dfdy(1,3)  = k_1;

        dfdy(2,2)   = -k_3*u(4);
        dfdy(2,3)  = k_1;
        dfdy(2,4)   = -k_3*u(2);

        dfdy(3,2)   = k_3*u(4);
        dfdy(3,3)  = -k_1;
        dfdy(3,4)   = k_3*u(2);

        dfdy(4,1)   = k_2;
        dfdy(4,2)   = -k_3*u(4);
        dfdy(4,4)   = -k_3*u(2);
    end
% -----------------------------------------------------------------------
% Nested function, compute k_1(t).
%
    function k_1 = computek_1(t)
        t_h = t/3600;
        t_h_hat=t_h-24*floor(t_h/24);
        
        if t_h_hat>=4 && t_h_hat<=20
            sec_t = (sin(1/16*pi*(t_h_hat-4)))^(0.2);
            k_1=1e-5*exp(7.0*sec_t);       
        else
            k_1=1e-40;
        end
    end


end