function ksode
% Kuramoto–Sivashinsky equation – pseudo‑spectral discretization
% Solves:  dU/dt = -U_xx - U_xxxx - 0.5*(U^2)_x
% Periodic BCs, length L = 2*pi/q, q = 0.025, N = 1024 points.
% State vector Y holds Fourier modes for j = 1 .. N/2-1
% (real, imag interleaved). DC mode and Nyquist mode are constants.
% Time integration: ode15s (stiff solver, automatic Jacobian).
% Reference: Collet, Eckmann, Epstein & Stubbe (1993)
% Fortran driver by E. Hairer, adapted to MATLAB.

clear; clc; close all;

% Parameters
q = 0.025;                       % wave number
L = 2*pi / q;                    % domain length
N = 1024;                        % number of grid points (power of 2)
NH = N/2;                        % N/2 = 512
ND = N - 2;                      % number of independent real variables (1022)

% Precompute wavenumbers (for linear part and nonlinear factor)
k = (0:NH-1) * (2*pi/L);         % positive wavenumbers (0, q, 2q, ...)
% but note: we need wavenumber = q*j, j = 0..N/2-1, and q = 2*pi/L
% so k = (2*pi/L)*j = q*j indeed.

% Initial condition (physical space)
x = linspace(0, L, N)';          % grid points
xL = x / L;                      % x/L in [0,1]

% Define eta functions (vectorized)
eta1 = min(xL, 0.1 - xL);
eta2 = 20 * (xL - 0.2) .* (0.3 - xL);
eta3 = min(xL - 0.6, 0.7 - xL);
eta4 = min(xL - 0.9, 1.0 - xL);

U0_phys = 16 * max([zeros(N,1), eta1, eta2, eta3, eta4]');

% Fourier transform (MATLAB's fft is unnormalised)
U0_hat = fft(U0_phys);           % complex coefficients, size N
U0_hat = U0_hat / N;             % normalise (as in Fortran: divide by N)

% Extract DC and Nyquist modes (constants)
UZERO = real(U0_hat(1));         % u0 (real)
% Nyquist mode (index N/2+1) is set to zero (real)
U0_hat(NH+1) = 0;                % enforce zero

% Build initial state vector Y (real length ND)
% Y holds: [Re(u1), Im(u1), Re(u2), Im(u2), ..., Re(u_{NH-1}), Im(u_{NH-1})]
Y0 = zeros(ND, 1);
for j = 1 : NH-1                 % j = 1 .. 511
    idx = 2*j-1;
    Y0(idx)   = real(U0_hat(j+1));
    Y0(idx+1) = imag(U0_hat(j+1));
end

% Time span
tspan = [0, 100];

% ODE options (tolerances as in Fortran test: 1e-6)
options = odeset('RelTol', 1e-10, 'AbsTol', 1e-10, 'Stats', 'on');

% Solve
fprintf('Solving KS equation with ode15s ...\n');
tic;
[T, Y] = odebim(@ks_rhs, tspan, Y0, options);
toc;

% Plot some results
% Reconstruct physical solution at final time for visualisation
Y_end = Y(end, :)';
U_hat = zeros(N,1);
U_hat(1) = UZERO;                         % DC mode
U_hat(NH+1) = 0;                          % Nyquist mode
for j = 1 : NH-1
    idx = 2*j-1;
    uj = Y_end(idx) + 1i*Y_end(idx+1);
    U_hat(j+1) = uj;
    U_hat(N-j+1) = conj(uj);
end
U_phys = real(ifft(U_hat)) * N;           % because ifft divides by N
figure;
plot(x, U_phys, 'b-', 'LineWidth', 1.5);
xlabel('x'); ylabel('U(x,100)');
title('Solution of Kuramoto–Sivashinsky equation at t = 100');
grid on;

% Also plot first few Fourier modes vs time
figure;
subplot(2,1,1);
plot(T, Y(:,1), 'r-'); hold on;
plot(T, Y(:,2), 'b-');
xlabel('t'); ylabel('Mode j=1');
legend('Re(u_1)', 'Im(u_1)');
title('Time evolution of Fourier mode j=1');
subplot(2,1,2);
plot(T, Y(:,3), 'r-'); hold on;
plot(T, Y(:,4), 'b-');
xlabel('t'); ylabel('Mode j=2');
legend('Re(u_2)', 'Im(u_2)');

    function dYdt = ks_rhs(t, Y)
        % ks_rhs  - Computes right-hand side of the Fourier-space ODE for KSE.
        %
        % Input:
        %   t      - current time (unused)
        %   Y      - state vector of length (N-2)
        %            [Re(u1), Im(u1), Re(u2), Im(u2), ..., Re(u_{N/2-1}), Im(u_{N/2-1})]
        %   q      - fundamental wavenumber (2*pi/L)
        %   UZERO  - constant zero mode (u0)
        %   N      - number of grid points (must be even)
        %
        % Output:
        %   dYdt   - time derivative of Y (same length)

        NH = N/2;                     % N/2 = 512
        ND = N - 2;                   % 1022

        % Precompute wavenumbers for j = 0 .. NH-1 (positive part)
        k = (0:NH-1) * (2*pi / (2*pi/q));  % = q * (0:NH-1)
        % actually k = (0:NH-1) * q

        % Build full Fourier coefficient array u_hat (complex, length N)
        u_hat = zeros(N, 1);
        u_hat(1) = UZERO;                     % DC mode (real)
        u_hat(NH+1) = 0;                      % Nyquist mode (real, zero)

        for j = 1 : NH-1
            idx = 2*j-1;
            uj = Y(idx) + 1i * Y(idx+1);
            u_hat(j+1)   = uj;                % positive frequency
            u_hat(N-j+1) = conj(uj);          % negative frequency (conjugate)
        end

        % Inverse FFT to physical space
        % ifft divides by N, so u_phys is the true physical value
        u_phys = real(ifft(u_hat));

        % Nonlinear term: compute (U^2) in physical space, then FFT
        w_phys = u_phys .^ 2;
        w_hat = fft(w_phys);                  % unnormalised FFT

        % Build dYdt
        dYdt = zeros(ND, 1);
        for j = 1 : NH-1
            kj = q * j;                       % wavenumber
            % Linear part: (k^2 - k^4) * u_j
            lin = (kj^2 - kj^4) * (Y(2*j-1) + 1i*Y(2*j));
            % Nonlinear part: -i*k/2 * (U^2)_hat(k)
            % Note: w_hat(j+1) corresponds to Fourier coefficient of U^2 at wavenumber k
            nonlin = -0.5i * kj * w_hat(j+1);
            du = lin + nonlin;
            dYdt(2*j-1) = real(du);
            dYdt(2*j)   = imag(du);
        end

        % Note: DC and Nyquist modes are constant, no contribution.
    end
end  % ksode
