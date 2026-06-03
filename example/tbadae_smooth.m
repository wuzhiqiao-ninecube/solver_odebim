function tbadae_smooth
%TBADAE_SMOOTH Two Bit Adding Unit - smoothed version
%  Solves the Two Bit Adding Unit circuit problem with smoothed device models.
%  The non-smooth functions IDS (at VDS=0), IBS and IBD (at V=0) are replaced
%  by C-infinity smooth approximations using sigmoid blending.
%
%  Reference: IVP Test Set (Bari), tba.f
%  Smoothed version: 2026-05-21

clc; close all;

%% Constants (shared across all subfunctions via nested scope)
CTIME = 1e4;
STIFF = 5.0;
RGS = 40 / (CTIME*STIFF);
RGD = 40 / (CTIME*STIFF);
RBS = 100 / (CTIME*STIFF);
RBD = 100 / (CTIME*STIFF);
CGS = 0.6e-4 * CTIME;
CGD = 0.6e-4 * CTIME;
CBD = 2.4e-5 * CTIME;
CBS = 2.4e-5 * CTIME;
DELTA = 0.02;
CURIS = 1e-15 * CTIME * STIFF;
VTH = 25.85;
VDD = 5.0;
VBB = -2.5;
CLOAD = 0.0;
COUT = 2e-4 * CTIME - CLOAD;

% Smoothing parameter
EPS_SMOOTH = 0.05;  % voltage scale for transition width (~1% of VDD)

%% Mass matrix: diagonal, M(1:175)=1, M(176:350)=0
M = sparse(1:175, 1:175, ones(175,1), 350, 350);

%% Initial conditions
U = zeros(175,1);
U(1)=4.999999999996544; U(2)=4.999999999999970; U(3)=-2.499999999999975;
U(4)=-2.499999999999975; U(5)=4.999999999996514; U(6)=0.0;
U(7)=4.999999999996514; U(8)=-2.499999999999991; U(9)=-2.499999999999975;
U(10)=0.0; U(11)=4.999999999996514; U(12)=-2.499999999999991;
U(13)=-2.499999999999975; U(14)=0.215858486765796; U(15)=4.988182208251953;
U(16)=-2.499999999999990; U(17)=-2.499999999999975; U(18)=0.204040695017748;
U(19)=0.011817791748026; U(20)=0.192222903269723; U(21)=-2.499999999999991;
U(22)=-2.499999999999990; U(23)=-0.228160951881239; U(24)=0.204040695017748;
U(25)=-2.499999999999992; U(26)=-2.499999999999990; U(27)=-0.228160951881241;
U(28)=0.0; U(29)=-0.228160951881239; U(30)=-2.499999999999991;
U(31)=-2.499999999999992; U(32)=4.999999999996547; U(33)=4.999999999999970;
U(34)=-2.499999999999975; U(35)=-2.499999999999975; U(36)=4.999999999996517;
U(37)=0.0; U(38)=4.999999999996517; U(39)=-2.499999999999991;
U(40)=-2.499999999999975; U(41)=0.0; U(42)=4.999999999996517;
U(43)=-2.499999999999991; U(44)=-2.499999999999975; U(45)=0.215858484247529;
U(46)=4.988182208251953; U(47)=-2.499999999999990; U(48)=-2.499999999999975;
U(49)=0.204040692499482; U(50)=0.011817791748035; U(51)=0.192222900751447;
U(52)=-2.499999999999991; U(53)=-2.499999999999990; U(54)=-0.026041071738432;
U(55)=0.204040692499482; U(56)=-2.499999999999992; U(57)=-2.499999999999990;
U(58)=-0.026041071738434; U(59)=0.0; U(60)=-0.026041071738432;
U(61)=-2.499999999999991; U(62)=-2.499999999999992; U(63)=0.215858484880918;
U(64)=4.988182208251953; U(65)=-2.499999999999990; U(66)=-2.499999999999975;
U(67)=0.204040693132870; U(68)=0.011817791748026; U(69)=0.192222901384845;
U(70)=-2.499999999999991; U(71)=-2.499999999999990; U(72)=-0.026041071737961;
U(73)=0.204040693132870; U(74)=-2.499999999999992; U(75)=-2.499999999999990;
U(76)=-0.026041071737963; U(77)=0.0; U(78)=-0.026041071737961;
U(79)=-2.499999999999991; U(80)=-2.499999999999992; U(81)=4.999999999996546;
U(82)=4.999999999999970; U(83)=-2.499999999999975; U(84)=-2.499999999999975;
U(85)=4.999999999996516; U(86)=0.0; U(87)=4.999999999996516;
U(88)=-2.499999999999991; U(89)=-2.499999999999975; U(90)=0.0;
U(91)=4.999999999996516; U(92)=-2.499999999999991; U(93)=-2.499999999999975;
U(94)=0.215858481060569; U(95)=4.988182208251953; U(96)=-2.499999999999990;
U(97)=-2.499999999999975; U(98)=0.204040689312522; U(99)=0.011817791748023;
U(100)=0.192222897564498;
U(101)=-2.499999999999991; U(102)=-2.499999999999990;
U(103)=4.734672533390068; U(104)=0.204040689312522; U(105)=-2.499999999999977;
U(106)=-2.499999999999990; U(107)=4.734672533390062; U(108)=0.0;
U(109)=4.734672533390068; U(110)=-2.499999999999991; U(111)=-2.499999999999977;
U(112)=4.999999999996870; U(113)=4.999999999999972; U(114)=-2.499999999999975;
U(115)=-2.499999999999975; U(116)=4.999999999996843; U(117)=-0.025968303070038;
U(118)=4.999999999996843; U(119)=-2.499999999999992; U(120)=-2.499999999999975;
U(121)=-0.025968303070040; U(122)=0.0; U(123)=-0.025968303070038;
U(124)=-2.499999999999991; U(125)=-2.499999999999992; U(126)=4.999999999997699;
U(127)=4.999999999999980; U(128)=-2.499999999999975; U(129)=-2.499999999999975;
U(130)=4.999999999997678; U(131)=4.744923533081106; U(132)=4.999999999997678;
U(133)=-2.499999999999977; U(134)=-2.499999999999975; U(135)=4.744923533081098;
U(136)=0.0; U(137)=4.744923533081106; U(138)=-2.499999999999991;
U(139)=-2.499999999999977; U(140)=0.0; U(141)=4.744923533081106;
U(142)=-2.499999999999991; U(143)=-2.499999999999977; U(144)=0.215858484844162;
U(145)=4.988182208251953; U(146)=-2.499999999999990; U(147)=-2.499999999999975;
U(148)=0.204040693096114; U(149)=0.011817791748023; U(150)=0.192222901348091;
U(151)=-2.499999999999991; U(152)=-2.499999999999990; U(153)=0.204040693096045;
U(154)=0.204040693096107; U(155)=-2.499999999999990; U(156)=-2.499999999999990;
U(157)=0.204040693096037; U(158)=0.0; U(159)=0.204040693096037;
U(160)=-2.499999999999991; U(161)=-2.499999999999990; U(162)=-0.026017361873565;
U(163)=0.204040693096114; U(164)=-2.499999999999992; U(165)=-2.499999999999990;
U(166)=-0.026017361873568; U(167)=-0.026017590106916; U(168)=-0.026017361873565;
U(169)=-2.499999999999992; U(170)=-2.499999999999992; U(171)=-0.026017590106918;
U(172)=0.0; U(173)=-0.026017590106916; U(174)=-2.499999999999991;
U(175)=-2.499999999999992;

%% Compute initial y0
y0 = zeros(350,1);
g0 = GCN_func(U);
y0(1:175) = g0;
y0(176:350) = U;
yp0 = zeros(350,1);

%% Discontinuity times
ndisc = 63;
disc = 5.0 * (0:ndisc+1)';

%% ode15s options
Tol = 1e-5;
opts = odeset('Mass', M, ...
              'MassSingular', 'yes', ...
              'RelTol', Tol, ...
              'AbsTol', Tol, ...
              'InitialSlope',yp0,...            
              'Jacobian', [], ...
              'MaxStep', 5);

%% Segmented integration
y = y0;
t_cur = 0;
total_steps = 0;
tout = [];
yout = [];

fprintf('Solving Two Bit Adding Unit (350-dim DAE, smoothed) with ode15s...\n');
for seg = 1:ndisc+1
    tspan = [disc(seg), disc(seg+1)];
    if tspan(2) <= tspan(1), continue; end

    [tsol, ysol] = odebim(@(t,y) rhs_tba(t, y), tspan, y, opts);

    y = ysol(end,:)';
    t_cur = tsol(end)
    % y(224)
    % y(305)
    % y(323)
    % y(176:180)
    total_steps = total_steps + length(tsol) - 1;
    
    tout = [tout; tsol];
    yout = [yout; ysol];
end

%% Plot output signals
figure(1);
subplot(3,1,1); plot(tout, yout(:,49)); title('y(49)'); ylabel('V');
subplot(3,1,2); plot(tout, yout(:,130)); title('y(130)'); ylabel('V');
subplot(3,1,3); plot(tout, yout(:,148)); title('y(148)'); ylabel('V');
xlabel('time');

%% Results
fprintf('\n=== Two Bit Adding Unit SMOOTHED (ode15s, Tol=%.1e, eps=%.1e) ===\n', Tol, EPS_SMOOTH);
fprintf('Final time: t = %.6e\n', t_cur);
fprintf('Total steps: %d\n', total_steps);
fprintf('y(224) = %.15e\n', y(224));
fprintf('y(305) = %.15e\n', y(305));
fprintf('y(323) = %.15e\n', y(323));

% Reference solution
fprintf('\nReference: y(224)=0.2040419147264534, y(305)=4.997238455712048, y(323)=0.2038985905095614\n');

%% =========================================================================
%  Nested functions (share workspace constants)
%  =========================================================================

%% --- RHS function --------------------------------------------------------
function f = rhs_tba(t, y)
    x = y(176:350);  % voltage variables

    % Compute FCN (static currents)
    res = FCN_func(t, x);

    % Compute GCN (charge constraints)
    g = GCN_func(x);

    f = zeros(350,1);
    f(1:175) = res;
    f(176:350) = y(1:175) - g;
end

%% --- PULSE function ------------------------------------------------------
function [vin, vind] = pulse_func(X, LOW, HIGH, DELAY, T1, T2, T3, PERIOD)
    TIME = mod(X, PERIOD);
    if TIME > (DELAY+T1+T2+T3)
        vin = LOW;
        vind = 0;
    elseif TIME > (DELAY+T1+T2)
        vin = ((HIGH-LOW)/T3)*(DELAY+T1+T2+T3-TIME) + LOW;
        vind = -((HIGH-LOW)/T3);
    elseif TIME > (DELAY+T1)
        vin = HIGH;
        vind = 0;
    elseif TIME > DELAY
        vin = ((HIGH-LOW)/T1)*(TIME-DELAY) + LOW;
        vind = ((HIGH-LOW)/T1);
    else
        vin = LOW;
        vind = 0;
    end
end

%% --- IDS function (drain current) - SMOOTHED -----------------------------
function ids = IDS_func(NED, VDS, VGS, VBS, VGD, VBD)
    % Smooth blending of GDSP and GDSM at VDS=0 using sigmoid
    sig = sigmoid_s(VDS, EPS_SMOOTH);  % ≈1 when VDS>>0, ≈0 when VDS<<0

    % Compute both branches (they naturally give 0 when their VDS argument is 0)
    gp = GDSP_func(NED, abs(VDS) + EPS_SMOOTH*1e-10, VGS, VBS);
    gm = GDSM_func(NED, -(abs(VDS) + EPS_SMOOTH*1e-10), VGD, VBD);

    ids = sig * gp + (1 - sig) * gm;
end

%% --- GDSP (VDS > 0) -----------------------------------------------------
function g = GDSP_func(NED, VDS, VGS, VBS)
    [VT0, CGAMMA, PHI, BETA] = mos_params(NED);

    arg = PHI - VBS;
    if arg < 0, arg = 0; end
    VTE = VT0 + CGAMMA * (sqrt(arg) - sqrt(PHI));

    if VGS - VTE <= 0
        g = 0;
    elseif VGS - VTE <= VDS
        g = -BETA * (VGS - VTE)^2 * (1 + DELTA*VDS);
    else
        g = -BETA * VDS * (2*(VGS - VTE) - VDS) * (1 + DELTA*VDS);
    end
end

%% --- GDSM (VDS < 0) -----------------------------------------------------
function g = GDSM_func(NED, VDS, VGD, VBD)
    [VT0, CGAMMA, PHI, BETA] = mos_params(NED);

    arg = PHI - VBD;
    if arg < 0, arg = 0; end
    VTE = VT0 + CGAMMA * (sqrt(arg) - sqrt(PHI));

    if VGD - VTE <= 0
        g = 0;
    elseif VGD - VTE <= -VDS
        g = BETA * (VGD - VTE)^2 * (1 - DELTA*VDS);
    else
        g = -BETA * VDS * (2*(VGD - VTE) + VDS) * (1 - DELTA*VDS);
    end
end

%% --- MOS parameters by type ---------------------------------------------
function [VT0, CGAMMA, PHI, BETA] = mos_params(NED)
    if NED == 0
        VT0 = -2.43; CGAMMA = 0.2; PHI = 1.28;
        BETA = 53.5e-6 * CTIME * STIFF;
    elseif NED == 1
        VT0 = 0.2; CGAMMA = 0.035; PHI = 1.01;
        BETA = 4*43.7e-6 * CTIME * STIFF;
    elseif NED == 2
        VT0 = 0.2; CGAMMA = 0.035; PHI = 1.01;
        BETA = 8*43.7e-6 * CTIME * STIFF;
    else
        VT0 = 0.2; CGAMMA = 0.035; PHI = 1.01;
        BETA = 12*43.7e-6 * CTIME * STIFF;
    end
end

%% --- IBS function (bulk-source pn junction) - SMOOTHED -------------------
function ibs = IBS_func(VBS)
    % Original: ibs = -CURIS*(exp(VBS/VTH)-1) for VBS<=0, 0 for VBS>0
    % Smoothed: multiply by sigmoid(-VBS/EPS) to smoothly turn off at VBS=0
    sig = sigmoid_s(-VBS, EPS_SMOOTH);  % ≈1 when VBS<<0, ≈0 when VBS>>0
    ibs = -CURIS * (exp(VBS/VTH) - 1) * sig;
end

%% --- IBD function (bulk-drain pn junction) - SMOOTHED --------------------
function ibd = IBD_func(VBD)
    % Original: ibd = -CURIS*(exp(VBD/VTH)-1) for VBD<=0, 0 for VBD>0
    % Smoothed: multiply by sigmoid(-VBD/EPS) to smoothly turn off at VBD=0
    sig = sigmoid_s(-VBD, EPS_SMOOTH);  % ≈1 when VBD<<0, ≈0 when VBD>>0
    ibd = -CURIS * (exp(VBD/VTH) - 1) * sig;
end

%% --- CBDBS function (voltage-dependent capacitance) ----------------------
function c = CBDBS_func(V)
    PHIB = 0.87;
    if V <= 0
        c = CBD / sqrt(1 - V/PHIB);
    else
        c = CBD * (1 + V/(2*PHIB));
    end
end

%% --- Sigmoid helper (numerically stable) ---------------------------------
function s = sigmoid_s(x, eps)
    z = x / eps;
    if z > 30
        s = 1;
    elseif z < -30
        s = 0;
    else
        s = 1 / (1 + exp(-z));
    end
end

%% --- FCN function (static currents) --------------------------------------
function F = FCN_func(t, Y)
    F = zeros(175,1);

    % Input signals
    [V1, V1D]   = pulse_func(t, 0, 5, 0, 5, 5, 5, 20);
    [V2, V2D]   = pulse_func(t, 0, 5, 10, 5, 15, 5, 40);
    [V3, V3D]   = pulse_func(t, 0, 5, 30, 5, 35, 5, 80);
    [V4, V4D]   = pulse_func(t, 0, 5, 70, 5, 75, 5, 160);
    [CIN, CIND] = pulse_func(t, 0, 5, 150, 5, 155, 5, 320);

    % NOR-gate 1: nodes 1--13
    F = NOR_func(F, 1, V1, V2, V1D, V2D, Y);

    % ANDOI-gate 1: nodes 14--31
    F = ANDOI_func(F, 14, Y(5), V2, V1, 0, V2D, V1D, Y);

    % NOR-gate 2: nodes 32--44
    F = NOR_func(F, 32, Y(18), CIN, 0, CIND, Y);

    % ANDOI-gate 2: nodes 45--62
    F = ANDOI_func(F, 45, Y(36), CIN, Y(18), 0, CIND, 0, Y);

    % ANDOI-gate 3: nodes 63--80
    F = ANDOI_func(F, 63, Y(5), CIN, Y(18), 0, CIND, 0, Y);

    % NOR-gate 3: nodes 81--93
    F = NOR_func(F, 81, V3, V4, V3D, V4D, Y);

    % ANDOI-gate 4: nodes 94--111
    F = ANDOI_func(F, 94, Y(85), V4, V3, 0, V4D, V3D, Y);

    % NAND-gate: nodes 112--125
    F = NAND_func(F, 112, Y(67), Y(98), 0, 0, Y);

    % ORANI-gate 1: nodes 126--143
    F = ORANI_func(F, 126, Y(116), Y(67), Y(98), 0, 0, 0, Y);

    % ANDOIP-gate 5: nodes 144--161
    F = ANDOIP_func(F, 144, Y(85), Y(5), Y(98), 0, 0, 0, Y);

    % Three additional enhancement transistors (nodes 162--175)
    I = 162;
    F(I) = -(Y(I)-Y(166))/RGS - IDS_func(3, Y(I+1)-Y(I), Y(98)-Y(I), ...
             Y(I+2)-Y(166), Y(98)-Y(I+1), Y(I+3)-Y(148));
    F(I+1) = -(Y(I+1)-Y(148))/RGD + IDS_func(3, Y(I+1)-Y(I), Y(98)-Y(I), ...
             Y(I+2)-Y(166), Y(98)-Y(I+1), Y(I+3)-Y(148));
    F(I+2) = -(Y(I+2)-VBB)/RBS + IBS_func(Y(I+2)-Y(166));
    F(I+3) = -(Y(I+3)-VBB)/RBD + IBD_func(Y(I+3)-Y(148));
    F(166) = -IBS_func(Y(164)-Y(166)) - (Y(166)-Y(162))/RGS - ...
              IBD_func(Y(170)-Y(166)) - (Y(166)-Y(168))/RGD;
    F(167) = -(Y(167)-Y(171))/RGS - IDS_func(3, Y(168)-Y(167), Y(18)-Y(167), ...
              Y(169)-Y(171), Y(18)-Y(168), Y(170)-Y(166));
    F(168) = -(Y(168)-Y(166))/RGD + IDS_func(3, Y(168)-Y(167), Y(18)-Y(167), ...
              Y(169)-Y(171), Y(18)-Y(168), Y(170)-Y(166));
    F(169) = -(Y(169)-VBB)/RBS + IBS_func(Y(169)-Y(171));
    F(170) = -(Y(170)-VBB)/RBD + IBD_func(Y(170)-Y(166));
    F(171) = -IBS_func(Y(169)-Y(171)) - (Y(171)-Y(167))/RGS - ...
              IBD_func(Y(175)-Y(171)) - (Y(171)-Y(173))/RGD;
    F(172) = CGS*CIND - Y(172)/RGS - IDS_func(3, Y(173)-Y(172), ...
              CIN-Y(172), Y(174), CIN-Y(173), Y(175)-Y(171));
    F(173) = CGD*CIND - (Y(173)-Y(171))/RGD + IDS_func(3, Y(173)-Y(172), ...
              CIN-Y(172), Y(174), CIN-Y(173), Y(175)-Y(171));
    F(174) = -(Y(174)-VBB)/RBS + IBS_func(Y(174));
    F(175) = -(Y(175)-VBB)/RBD + IBD_func(Y(175)-Y(171));
end

%% --- NOR gate ------------------------------------------------------------
function F = NOR_func(F, I, U1, U2, U1D, U2D, Y)
    F(I) = -(Y(I)-Y(I+4))/RGS - IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
             Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+1) = -(Y(I+1)-VDD)/RGD + IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
             Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+2) = -(Y(I+2)-VBB)/RBS + IBS_func(Y(I+2)-Y(I+4));
    F(I+3) = -(Y(I+3)-VBB)/RBD + IBD_func(Y(I+3)-VDD);
    % Result node
    F(I+4) = -(Y(I+4)-Y(I))/RGS - IBS_func(Y(I+2)-Y(I+4)) - ...
             (Y(I+4)-Y(I+6))/RGD - IBD_func(Y(I+8)-Y(I+4)) - ...
             (Y(I+4)-Y(I+10))/RGD - IBD_func(Y(I+12)-Y(I+4));
    F(I+5) = CGS*U1D - Y(I+5)/RGS - IDS_func(1, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+6) = CGD*U1D - (Y(I+6)-Y(I+4))/RGD + IDS_func(1, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+7) = -(Y(I+7)-VBB)/RBS + IBS_func(Y(I+7));
    F(I+8) = -(Y(I+8)-VBB)/RBD + IBD_func(Y(I+8)-Y(I+4));
    F(I+9) = CGS*U2D - Y(I+9)/RGS - IDS_func(1, Y(I+10)-Y(I+9), ...
             U2-Y(I+9), Y(I+11), U2-Y(I+10), Y(I+12)-Y(I+4));
    F(I+10) = CGD*U2D - (Y(I+10)-Y(I+4))/RGD + IDS_func(1, Y(I+10)-Y(I+9), ...
             U2-Y(I+9), Y(I+11), U2-Y(I+10), Y(I+12)-Y(I+4));
    F(I+11) = -(Y(I+11)-VBB)/RBS + IBS_func(Y(I+11));
    F(I+12) = -(Y(I+12)-VBB)/RBD + IBD_func(Y(I+12)-Y(I+4));
end

%% --- ANDOI gate ----------------------------------------------------------
function F = ANDOI_func(F, I, U1, U2, U3, U1D, U2D, U3D, Y)
    F(I) = -(Y(I)-Y(I+4))/RGS - IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
            Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+1) = -(Y(I+1)-VDD)/RGD + IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
            Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+2) = -(Y(I+2)-VBB)/RBS + IBS_func(Y(I+2)-Y(I+4));
    F(I+3) = -(Y(I+3)-VBB)/RBD + IBD_func(Y(I+3)-VDD);
    % Result node
    F(I+4) = -(Y(I+4)-Y(I))/RGS - IBS_func(Y(I+2)-Y(I+4)) - ...
             (Y(I+4)-Y(I+6))/RGD - IBD_func(Y(I+8)-Y(I+4)) - ...
             (Y(I+4)-Y(I+10))/RGD - IBD_func(Y(I+12)-Y(I+4));
    F(I+5) = CGS*U1D - Y(I+5)/RGS - IDS_func(1, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+6) = CGD*U1D - (Y(I+6)-Y(I+4))/RGD + IDS_func(1, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+7) = -(Y(I+7)-VBB)/RBS + IBS_func(Y(I+7));
    F(I+8) = -(Y(I+8)-VBB)/RBD + IBD_func(Y(I+8)-Y(I+4));
    F(I+9) = CGS*U2D - (Y(I+9)-Y(I+13))/RGS - IDS_func(2, Y(I+10)-Y(I+9), ...
             U2-Y(I+9), Y(I+11)-Y(I+13), U2-Y(I+10), Y(I+12)-Y(I+4));
    F(I+10) = CGD*U2D - (Y(I+10)-Y(I+4))/RGD + IDS_func(2, Y(I+10)-Y(I+9), ...
             U2-Y(I+9), Y(I+11)-Y(I+13), U2-Y(I+10), Y(I+12)-Y(I+4));
    F(I+11) = -(Y(I+11)-VBB)/RBS + IBS_func(Y(I+11)-Y(I+13));
    F(I+12) = -(Y(I+12)-VBB)/RBD + IBD_func(Y(I+12)-Y(I+4));
    % Coupling node
    F(I+13) = -(Y(I+13)-Y(I+9))/RGS - IBS_func(Y(I+11)-Y(I+13)) - ...
              (Y(I+13)-Y(I+15))/RGD - IBD_func(Y(I+17)-Y(I+13));
    F(I+14) = CGS*U3D - Y(I+14)/RGS - IDS_func(2, Y(I+15)-Y(I+14), ...
              U3-Y(I+14), Y(I+16), U3-Y(I+15), Y(I+17)-Y(I+13));
    F(I+15) = CGD*U3D - (Y(I+15)-Y(I+13))/RGD + IDS_func(2, Y(I+15)-Y(I+14), ...
              U3-Y(I+14), Y(I+16), U3-Y(I+15), Y(I+17)-Y(I+13));
    F(I+16) = -(Y(I+16)-VBB)/RBS + IBS_func(Y(I+16));
    F(I+17) = -(Y(I+17)-VBB)/RBD + IBD_func(Y(I+17)-Y(I+13));
end

%% --- NAND gate -----------------------------------------------------------
function F = NAND_func(F, I, U1, U2, U1D, U2D, Y)
    F(I) = -(Y(I)-Y(I+4))/RGS - IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
            Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+1) = -(Y(I+1)-VDD)/RGD + IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
            Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+2) = -(Y(I+2)-VBB)/RBS + IBS_func(Y(I+2)-Y(I+4));
    F(I+3) = -(Y(I+3)-VBB)/RBD + IBD_func(Y(I+3)-VDD);
    % Result node
    F(I+4) = -(Y(I+4)-Y(I))/RGS - IBS_func(Y(I+2)-Y(I+4)) - ...
             (Y(I+4)-Y(I+6))/RGD - IBD_func(Y(I+8)-Y(I+4));
    F(I+5) = CGS*U1D - (Y(I+5)-Y(I+9))/RGS - IDS_func(2, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7)-Y(I+9), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+6) = CGD*U1D - (Y(I+6)-Y(I+4))/RGD + IDS_func(2, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7)-Y(I+9), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+7) = -(Y(I+7)-VBB)/RBS + IBS_func(Y(I+7)-Y(I+9));
    F(I+8) = -(Y(I+8)-VBB)/RBD + IBD_func(Y(I+8)-Y(I+4));
    % Coupling node
    F(I+9) = -(Y(I+9)-Y(I+5))/RGS - IBS_func(Y(I+7)-Y(I+9)) - ...
             (Y(I+9)-Y(I+11))/RGD - IBD_func(Y(I+13)-Y(I+9));
    F(I+10) = CGS*U2D - Y(I+10)/RGS - IDS_func(2, Y(I+11)-Y(I+10), ...
              U2-Y(I+10), Y(I+12), U2-Y(I+11), Y(I+13)-Y(I+9));
    F(I+11) = CGD*U2D - (Y(I+11)-Y(I+9))/RGD + IDS_func(2, Y(I+11)-Y(I+10), ...
              U2-Y(I+10), Y(I+12), U2-Y(I+11), Y(I+13)-Y(I+9));
    F(I+12) = -(Y(I+12)-VBB)/RBS + IBS_func(Y(I+12));
    F(I+13) = -(Y(I+13)-VBB)/RBD + IBD_func(Y(I+13)-Y(I+9));
end

%% --- ORANI gate ----------------------------------------------------------
function F = ORANI_func(F, I, U1, U2, U3, U1D, U2D, U3D, Y)
    F(I) = -(Y(I)-Y(I+4))/RGS - IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
            Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+1) = -(Y(I+1)-VDD)/RGD + IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
            Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+2) = -(Y(I+2)-VBB)/RBS + IBS_func(Y(I+2)-Y(I+4));
    F(I+3) = -(Y(I+3)-VBB)/RBD + IBD_func(Y(I+3)-VDD);
    % Result node
    F(I+4) = -(Y(I+4)-Y(I))/RGS - IBS_func(Y(I+2)-Y(I+4)) - ...
             (Y(I+4)-Y(I+6))/RGD - IBD_func(Y(I+8)-Y(I+4));
    F(I+5) = CGS*U1D - (Y(I+5)-Y(I+9))/RGS - IDS_func(2, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7)-Y(I+9), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+6) = CGD*U1D - (Y(I+6)-Y(I+4))/RGD + IDS_func(2, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7)-Y(I+9), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+7) = -(Y(I+7)-VBB)/RBS + IBS_func(Y(I+7)-Y(I+9));
    F(I+8) = -(Y(I+8)-VBB)/RBD + IBD_func(Y(I+8)-Y(I+4));
    % Coupling node
    F(I+9) = -(Y(I+9)-Y(I+5))/RGS - IBS_func(Y(I+7)-Y(I+9)) - ...
             (Y(I+9)-Y(I+11))/RGD - IBD_func(Y(I+13)-Y(I+9)) - ...
             (Y(I+9)-Y(I+15))/RGD - IBD_func(Y(I+17)-Y(I+9));
    F(I+10) = CGS*U2D - Y(I+10)/RGS - IDS_func(2, Y(I+11)-Y(I+10), ...
              U2-Y(I+10), Y(I+12), U2-Y(I+11), Y(I+13)-Y(I+9));
    F(I+11) = CGD*U2D - (Y(I+11)-Y(I+9))/RGD + IDS_func(2, Y(I+11)-Y(I+10), ...
              U2-Y(I+10), Y(I+12), U2-Y(I+11), Y(I+13)-Y(I+9));
    F(I+12) = -(Y(I+12)-VBB)/RBS + IBS_func(Y(I+12));
    F(I+13) = -(Y(I+13)-VBB)/RBD + IBD_func(Y(I+13)-Y(I+9));
    F(I+14) = CGS*U3D - Y(I+14)/RGS - IDS_func(2, Y(I+15)-Y(I+14), ...
              U3-Y(I+14), Y(I+16), U3-Y(I+15), Y(I+17)-Y(I+9));
    F(I+15) = CGD*U3D - (Y(I+15)-Y(I+9))/RGD + IDS_func(2, Y(I+15)-Y(I+14), ...
              U3-Y(I+14), Y(I+16), U3-Y(I+15), Y(I+17)-Y(I+9));
    F(I+16) = -(Y(I+16)-VBB)/RBS + IBS_func(Y(I+16));
    F(I+17) = -(Y(I+17)-VBB)/RBD + IBD_func(Y(I+17)-Y(I+9));
end

%% --- ANDOIP gate (with capacitive coupling at result node) ---------------
function F = ANDOIP_func(F, I, U1, U2, U3, U1D, U2D, U3D, Y)
    F(I) = -(Y(I)-Y(I+4))/RGS - IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
            Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+1) = -(Y(I+1)-VDD)/RGD + IDS_func(0, Y(I+1)-Y(I), Y(I+4)-Y(I), ...
            Y(I+2)-Y(I+4), Y(I+4)-Y(I+1), Y(I+3)-VDD);
    F(I+2) = -(Y(I+2)-VBB)/RBS + IBS_func(Y(I+2)-Y(I+4));
    F(I+3) = -(Y(I+3)-VBB)/RBD + IBD_func(Y(I+3)-VDD);
    % Result node (with extra coupling to nodes 163, 165)
    F(I+4) = -(Y(I+4)-Y(I))/RGS - IBS_func(Y(I+2)-Y(I+4)) - ...
             (Y(I+4)-Y(I+6))/RGD - IBD_func(Y(I+8)-Y(I+4)) - ...
             (Y(I+4)-Y(I+10))/RGD - IBD_func(Y(I+12)-Y(I+4)) - ...
             (Y(I+4)-Y(163))/RGD - IBD_func(Y(165)-Y(I+4));
    F(I+5) = CGS*U1D - Y(I+5)/RGS - IDS_func(1, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+6) = CGD*U1D - (Y(I+6)-Y(I+4))/RGD + IDS_func(1, Y(I+6)-Y(I+5), ...
             U1-Y(I+5), Y(I+7), U1-Y(I+6), Y(I+8)-Y(I+4));
    F(I+7) = -(Y(I+7)-VBB)/RBS + IBS_func(Y(I+7));
    F(I+8) = -(Y(I+8)-VBB)/RBD + IBD_func(Y(I+8)-Y(I+4));
    F(I+9) = CGS*U2D - (Y(I+9)-Y(I+13))/RGS - IDS_func(2, Y(I+10)-Y(I+9), ...
             U2-Y(I+9), Y(I+11)-Y(I+13), U2-Y(I+10), Y(I+12)-Y(I+4));
    F(I+10) = CGD*U2D - (Y(I+10)-Y(I+4))/RGD + IDS_func(2, Y(I+10)-Y(I+9), ...
             U2-Y(I+9), Y(I+11)-Y(I+13), U2-Y(I+10), Y(I+12)-Y(I+4));
    F(I+11) = -(Y(I+11)-VBB)/RBS + IBS_func(Y(I+11)-Y(I+13));
    F(I+12) = -(Y(I+12)-VBB)/RBD + IBD_func(Y(I+12)-Y(I+4));
    % Coupling node
    F(I+13) = -(Y(I+13)-Y(I+9))/RGS - IBS_func(Y(I+11)-Y(I+13)) - ...
              (Y(I+13)-Y(I+15))/RGD - IBD_func(Y(I+17)-Y(I+13));
    F(I+14) = CGS*U3D - Y(I+14)/RGS - IDS_func(2, Y(I+15)-Y(I+14), ...
              U3-Y(I+14), Y(I+16), U3-Y(I+15), Y(I+17)-Y(I+13));
    F(I+15) = CGD*U3D - (Y(I+15)-Y(I+13))/RGD + IDS_func(2, Y(I+15)-Y(I+14), ...
              U3-Y(I+14), Y(I+16), U3-Y(I+15), Y(I+17)-Y(I+13));
    F(I+16) = -(Y(I+16)-VBB)/RBS + IBS_func(Y(I+16));
    F(I+17) = -(Y(I+17)-VBB)/RBD + IBD_func(Y(I+17)-Y(I+13));
end

%% --- GCN function (charge function) --------------------------------------
function G = GCN_func(U)
    G = zeros(175,1);

    % NOR-gate 1: nodes 1--13
    G = DNOR_func(G, 1, U);
    % ANDOI-gate 1: nodes 14--31
    G = DANDOI_func(G, 14, U);
    % NOR-gate 2: nodes 32--44
    G = DNOR_func(G, 32, U);
    % ANDOI-gate 2: nodes 45--62
    G = DANDOI_func(G, 45, U);
    % ANDOI-gate 3: nodes 63--80
    G = DANDOI_func(G, 63, U);
    % NOR-gate 3: nodes 81--93
    G = DNOR_func(G, 81, U);
    % ANDOI-gate 4: nodes 94--111
    G = DANDOI_func(G, 94, U);
    % NAND-gate: nodes 112--125
    G = DNAND_func(G, 112, U);
    % ORANI-gate 1: nodes 126--143
    G = DORANI_func(G, 126, U);
    % ANDOI-gate 5: nodes 144--161
    G = DANDOI_func(G, 144, U);

    % Capacitive coupling result node NOR-gate 1
    G(5) = G(5) + CGS*(U(5)-U(19)) + CGD*(U(5)-U(20)) + ...
                  CGS*(U(5)-U(68)) + CGD*(U(5)-U(69)) + ...
                  CGS*(U(5)-U(153)) + CGD*(U(5)-U(154));
    G(19) = G(19) - CGS*U(5);
    G(20) = G(20) - CGD*U(5);
    G(68) = G(68) - CGS*U(5);
    G(69) = G(69) - CGD*U(5);
    G(153) = G(153) - CGS*U(5);
    G(154) = G(154) - CGD*U(5);

    % Capacitive coupling result node ANDOI-gate 1
    G(18) = G(18) + CGS*(U(18)-U(37)) + CGD*(U(18)-U(38)) + ...
                    CGS*(U(18)-U(59)) + CGD*(U(18)-U(60)) + ...
                    CGS*(U(18)-U(77)) + CGD*(U(18)-U(78)) + ...
                    CGS*(U(18)-U(167)) + CGD*(U(18)-U(168));
    G(37) = G(37) - CGS*U(18);
    G(38) = G(38) - CGD*U(18);
    G(59) = G(59) - CGS*U(18);
    G(60) = G(60) - CGD*U(18);
    G(77) = G(77) - CGS*U(18);
    G(78) = G(78) - CGD*U(18);

    % Capacitive coupling result node NOR-gate 2
    G(36) = G(36) + CGS*(U(36)-U(50)) + CGD*(U(36)-U(51));
    G(50) = G(50) - CGS*U(36);
    G(51) = G(51) - CGD*U(36);

    % Capacitive coupling result node ANDOI-gate 2 === S0
    G(49) = G(49) + COUT*U(49);

    % Capacitive coupling result node ANDOI-gate 3
    G(67) = G(67) + CGS*(U(67)-U(117)) + CGD*(U(67)-U(118)) + ...
                    CGS*(U(67)-U(136)) + CGD*(U(67)-U(137));
    G(117) = G(117) - CGS*U(67);
    G(118) = G(118) - CGD*U(67);
    G(136) = G(136) - CGS*U(67);
    G(137) = G(137) - CGD*U(67);

    % Capacitive coupling result node NOR-gate 3
    G(85) = G(85) + CGS*(U(85)-U(99)) + CGD*(U(85)-U(100)) + ...
                    CGS*(U(85)-U(149)) + CGD*(U(85)-U(150));
    G(99) = G(99) - CGS*U(85);
    G(100) = G(100) - CGD*U(85);
    G(149) = G(149) - CGS*U(85);
    G(150) = G(150) - CGD*U(85);

    % Capacitive coupling result node ANDOI-gate 4
    G(98) = G(98) + CGS*(U(98)-U(122)) + CGD*(U(98)-U(123)) + ...
                    CGS*(U(98)-U(140)) + CGD*(U(98)-U(141)) + ...
                    CGS*(U(98)-U(158)) + CGD*(U(98)-U(159)) + ...
                    CGS*(U(98)-U(162)) + CGD*(U(98)-U(163));
    G(122) = G(122) - CGS*U(98);
    G(123) = G(123) - CGD*U(98);
    G(140) = G(140) - CGS*U(98);
    G(141) = G(141) - CGD*U(98);
    G(158) = G(158) - CGS*U(98);
    G(159) = G(159) - CGD*U(98);

    % Capacitive coupling result NAND-gate
    G(116) = G(116) + CGS*(U(116)-U(131)) + CGD*(U(116)-U(132));
    G(131) = G(131) - CGS*U(116);
    G(132) = G(132) - CGD*U(116);

    % Capacitive coupling result node ORANI-gate === S1
    G(130) = G(130) + COUT*U(130);

    % Capacitive coupling result ANDOI-gate 5 === Cinvers
    G(148) = G(148) + CBDBS_func(U(165)-U(148))*(U(148)-U(165)) + COUT*U(148);

    % Charge-function of three additional transistors
    G(162) = G(162) + CGS*(U(162)-U(98));
    G(163) = G(163) + CGD*(U(163)-U(98));
    G(164) = G(164) + CBDBS_func(U(164)-U(166))*(U(164)-U(166));
    G(165) = G(165) + CBDBS_func(U(165)-U(148))*(U(165)-U(148));
    G(166) = G(166) + CBDBS_func(U(164)-U(166))*(U(166)-U(164)) + ...
                      CBDBS_func(U(170)-U(166))*(U(166)-U(170)) + ...
                      CLOAD*U(166);
    G(167) = G(167) + CGS*(U(167)-U(18));
    G(168) = G(168) + CGD*(U(168)-U(18));
    G(169) = G(169) + CBDBS_func(U(169)-U(171))*(U(169)-U(171));
    G(170) = G(170) + CBDBS_func(U(170)-U(166))*(U(170)-U(166));
    G(171) = G(171) + CBDBS_func(U(169)-U(171))*(U(171)-U(169)) + ...
                      CBDBS_func(U(175)-U(171))*(U(171)-U(175)) + ...
                      CLOAD*U(171);
    G(172) = G(172) + CGS*U(172);
    G(173) = G(173) + CGD*U(173);
    G(174) = G(174) + CBDBS_func(U(174))*U(174);
    G(175) = G(175) + CBDBS_func(U(175)-U(171))*(U(175)-U(171));
end

%% --- DNOR (charge function of NOR gate) ----------------------------------
function G = DNOR_func(G, I, U)
    G(I) = G(I) + CGS*(U(I)-U(I+4));
    G(I+1) = G(I+1) + CGD*(U(I+1)-U(I+4));
    G(I+2) = G(I+2) + CBDBS_func(U(I+2)-U(I+4))*(U(I+2)-U(I+4));
    G(I+3) = G(I+3) + CBDBS_func(U(I+3)-VDD)*U(I+3);
    G(I+4) = G(I+4) + CGS*(U(I+4)-U(I)) + CGD*(U(I+4)-U(I+1)) ...
             + CBDBS_func(U(I+2)-U(I+4))*(U(I+4)-U(I+2)) ...
             + CBDBS_func(U(I+8)-U(I+4))*(U(I+4)-U(I+8)) ...
             + CBDBS_func(U(I+12)-U(I+4))*(U(I+4)-U(I+12)) ...
             + CLOAD*U(I+4);
    G(I+5) = G(I+5) + CGS*U(I+5);
    G(I+6) = G(I+6) + CGD*U(I+6);
    G(I+7) = G(I+7) + CBDBS_func(U(I+7))*U(I+7);
    G(I+8) = G(I+8) + CBDBS_func(U(I+8)-U(I+4))*(U(I+8)-U(I+4));
    G(I+9) = G(I+9) + CGS*U(I+9);
    G(I+10) = G(I+10) + CGD*U(I+10);
    G(I+11) = G(I+11) + CBDBS_func(U(I+11))*U(I+11);
    G(I+12) = G(I+12) + CBDBS_func(U(I+12)-U(I+4))*(U(I+12)-U(I+14));
end

%% --- DANDOI (charge function of ANDOI gate) ------------------------------
function G = DANDOI_func(G, I, U)
    G(I) = G(I) + CGS*(U(I)-U(I+4));
    G(I+1) = G(I+1) + CGD*(U(I+1)-U(I+4));
    G(I+2) = G(I+2) + CBDBS_func(U(I+2)-U(I+4))*(U(I+2)-U(I+4));
    G(I+3) = G(I+3) + CBDBS_func(U(I+3)-VDD)*U(I+3);
    G(I+4) = G(I+4) + CGS*(U(I+4)-U(I)) + CGD*(U(I+4)-U(I+1)) ...
             + CBDBS_func(U(I+2)-U(I+4))*(U(I+4)-U(I+2)) ...
             + CBDBS_func(U(I+8)-U(I+4))*(U(I+4)-U(I+8)) ...
             + CBDBS_func(U(I+12)-U(I+4))*(U(I+4)-U(I+12)) ...
             + CLOAD*U(I+4);
    G(I+5) = G(I+5) + CGS*U(I+5);
    G(I+6) = G(I+6) + CGD*U(I+6);
    G(I+7) = G(I+7) + CBDBS_func(U(I+7))*U(I+7);
    G(I+8) = G(I+8) + CBDBS_func(U(I+8)-U(I+4))*(U(I+8)-U(I+4));
    G(I+9) = G(I+9) + CGS*U(I+9);
    G(I+10) = G(I+10) + CGD*U(I+10);
    G(I+11) = G(I+11) + CBDBS_func(U(I+11)-U(I+13))*(U(I+11)-U(I+13));
    G(I+12) = G(I+12) + CBDBS_func(U(I+12)-U(I+4))*(U(I+12)-U(I+4));
    G(I+13) = G(I+13) + CBDBS_func(U(I+11)-U(I+13))*(U(I+13)-U(I+11)) ...
             + CBDBS_func(U(I+17)-U(I+13))*(U(I+13)-U(I+17)) ...
             + CLOAD*U(I+13);
    G(I+14) = G(I+14) + CGS*U(I+14);
    G(I+15) = G(I+15) + CGD*U(I+15);
    G(I+16) = G(I+16) + CBDBS_func(U(I+16))*U(I+16);
    G(I+17) = G(I+17) + CBDBS_func(U(I+17)-U(I+13))*(U(I+17)-U(I+13));
end

%% --- DNAND (charge function of NAND gate) --------------------------------
function G = DNAND_func(G, I, U)
    G(I) = G(I) + CGS*(U(I)-U(I+4));
    G(I+1) = G(I+1) + CGD*(U(I+1)-U(I+4));
    G(I+2) = G(I+2) + CBDBS_func(U(I+2)-U(I+4))*(U(I+2)-U(I+4));
    G(I+3) = G(I+3) + CBDBS_func(U(I+3)-VDD)*U(I+3);
    G(I+4) = G(I+4) + CGS*(U(I+4)-U(I)) + CGD*(U(I+4)-U(I+1)) ...
             + CBDBS_func(U(I+2)-U(I+4))*(U(I+4)-U(I+2)) ...
             + CBDBS_func(U(I+8)-U(I+4))*(U(I+4)-U(I+8)) ...
             + CLOAD*U(I+4);
    G(I+5) = G(I+5) + CGS*U(I+5);
    G(I+6) = G(I+6) + CGD*U(I+6);
    G(I+7) = G(I+7) + CBDBS_func(U(I+7)-U(I+9))*(U(I+7)-U(I+9));
    G(I+8) = G(I+8) + CBDBS_func(U(I+8)-U(I+4))*(U(I+8)-U(I+4));
    G(I+9) = G(I+9) + CBDBS_func(U(I+7)-U(I+9))*(U(I+9)-U(I+7)) ...
             + CBDBS_func(U(I+13)-U(I+9))*(U(I+9)-U(I+13)) ...
             + CLOAD*U(I+9);
    G(I+10) = G(I+10) + CGS*U(I+10);
    G(I+11) = G(I+11) + CGD*U(I+11);
    G(I+12) = G(I+12) + CBDBS_func(U(I+12))*U(I+12);
    G(I+13) = G(I+13) + CBDBS_func(U(I+13)-U(I+9))*(U(I+13)-U(I+9));
end

%% --- DORANI (charge function of ORANI gate) ------------------------------
function G = DORANI_func(G, I, U)
    G(I) = G(I) + CGS*(U(I)-U(I+4));
    G(I+1) = G(I+1) + CGD*(U(I+1)-U(I+4));
    G(I+2) = G(I+2) + CBDBS_func(U(I+2)-U(I+4))*(U(I+2)-U(I+4));
    G(I+3) = G(I+3) + CBDBS_func(U(I+3)-VDD)*U(I+3);
    G(I+4) = G(I+4) + CGS*(U(I+4)-U(I)) + CGD*(U(I+4)-U(I+1)) ...
             + CBDBS_func(U(I+2)-U(I+4))*(U(I+4)-U(I+2)) ...
             + CBDBS_func(U(I+8)-U(I+4))*(U(I+4)-U(I+8)) ...
             + CLOAD*U(I+4);
    G(I+5) = G(I+5) + CGS*U(I+5);
    G(I+6) = G(I+6) + CGD*U(I+6);
    G(I+7) = G(I+7) + CBDBS_func(U(I+7)-U(I+9))*(U(I+7)-U(I+9));
    G(I+8) = G(I+8) + CBDBS_func(U(I+8)-U(I+4))*(U(I+8)-U(I+4));
    G(I+9) = G(I+9) + CBDBS_func(U(I+7)-U(I+9))*(U(I+9)-U(I+7)) + ...
             CBDBS_func(U(I+13)-U(I+9))*(U(I+9)-U(I+13)) + ...
             CBDBS_func(U(I+17)-U(I+9))*(U(I+9)-U(I+17)) + ...
             CLOAD*U(I+9);
    G(I+10) = G(I+10) + CGS*U(I+10);
    G(I+11) = G(I+11) + CGD*U(I+11);
    G(I+12) = G(I+12) + CBDBS_func(U(I+12))*U(I+12);
    G(I+13) = G(I+13) + CBDBS_func(U(I+13)-U(I+9))*(U(I+13)-U(I+9));
    G(I+14) = G(I+14) + CGS*U(I+14);
    G(I+15) = G(I+15) + CGD*U(I+15);
    G(I+16) = G(I+16) + CBDBS_func(U(I+16))*U(I+16);
    G(I+17) = G(I+17) + CBDBS_func(U(I+17)-U(I+9))*(U(I+17)-U(I+9));
end


end  % end of main function tbadae_smooth
