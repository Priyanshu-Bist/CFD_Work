clc
clear
clf
%% The data values I had to input
L = 0.04;              % thickness in m
k = 28;                % thermal conductivity in W/m°C
alpha = 12.5e-6;       % thermal diffusivity in m^2/s
h = 45;                % convection coefficient in W/m²°C
T_inf = 30;            % ambient temperature in °C
T0 = 200;              % initial temperature in °C
T_left = 0;            % left surface in °C
q_gen = 5e6;           % heat generation in W/m³
t_total = 2.5 * 60;    % total time (s) converting it into seconds

N = 3;                           % number of nodes
dx = L / (N - 1);                % change in x step
dt = 15;                         % time step (s)
d = alpha * dt / dx^2;           % diffusion number

T = ones(N, 1) * T0;             % initializng temperatures

%% Making Matrix coefficients using Implicit method

% matrix P
P = [ (1 + 2*d)    -d;
      -2*d          (1 + 2*d + 2*d*(h*dx/k)) ];

% Precompute constants
alpha_dt_q = (alpha * dt * q_gen) / k;
const_right = 2 * d * (h * dx / k);

%% Time marching
time = 0:dt:t_total;
for t = time
    % vector Q
    Q = zeros(2,1);
    Q(1) = T(2) + alpha_dt_q;  % middle node
    Q(2) = T(3) + alpha_dt_q + const_right * T_inf; % surface node
    
    X = P \ Q;
    
    T(2) = X(1);
    T(3) = X(2);
end

%% Results displayed
fprintf('Temperature at middle node (T2): %.2f °C\n', T(2));
fprintf('Temperature at exposed surface (T3): %.2f °C\n', T(3));

%% plot of temperature vs position
x = linspace(0, L, N);
plot(x, T, '-o','LineWidth',2);
xlabel('Position (m)');
ylabel('Temperature (°C)');
title('Temperature Distribution in Uranium Plate (Implicit Method)');
grid on;
