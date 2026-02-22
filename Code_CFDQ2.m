clear
clc
clf
%% NOTE: I TOOK TILL 2 TIME STEPS TO CHECK WHETHER THE RESULTS 
%% I GOT VIA SOLVING ANALYTICALLY MATCHES WITH THE RESULT CODE 
%% INPUTS I HAD TAKEN
alpha = 0.05;   % Thermal diffusivity (m^2/s)
kt = 10;        % Thermal conductivity (W/m·°C)

% Convection boundary data
hr = 9;  Tr = 90;    % Right side
hb = 7;  Tb = 70;    % Bottom side
hl = 10; Tl = 100;   % Left side
ht = 8;  Tt = 80;    % Top side

t_total = 0.002;     % total time (2 steps × 0.001 s)
nt = 2;              % total number of time steps
delta_t = t_total / nt;  % Δt = 0.001 s per step

% Geometry of rectangular plate
wlength = 0.5;   % width in m
hlength = 0.25;  % height in m
nx = 4;          % number of divisions along x → 5 nodes
ny = 2;          % number of divisions along y → 3 nodes

delta_x = wlength / nx;
delta_y = hlength / ny;
Tin = 0;         % initial temperature (°C)

%% BIOT NUMBERS
Bir = (hr * delta_x) / kt;
Bib = (hb * delta_y) / kt;
Bil = (hl * delta_x) / kt;
Bit = (ht * delta_y) / kt;

%% FOURIER NUMBERS
Fox = alpha * delta_t / (delta_x^2);
Foy = alpha * delta_t / (delta_y^2);

%% GRID AND INITIALIZATION
m = nx + 1;  % total x nodes = 5
n = ny + 1;  % total y nodes = 3
r = nt + 1;  % total time levels = 3 (t0, t1, t2)

T = zeros(m, n, r);   % 3D matrix for time marching
T(:, :, 1) = Tin;     % initial condition

%% TIME MARCHING (EXPLICIT FDM)
for k = 1:r-1

    %  LEFT boundary (i = 1)
    for j = 2:n-1
        T(1,j,k+1) = Fox*(2*Bil*Tl + 2*T(2,j,k) + T(1,j+1,k) + T(1,j-1,k) + ...
                     ((1/Fox) - 2*Bil - 4)*T(1,j,k));
    end

    % RIGHT boundary (i = m)
    for j = 2:n-1
        T(m,j,k+1) = Fox*(2*Bir*Tr + 2*T(m-1,j,k) + T(m,j+1,k) + T(m,j-1,k) + ...
                     ((1/Fox) - 2*Bir - 4)*T(m,j,k));
    end

    % BOTTOM boundary (j = 1)
    for i = 2:m-1
        T(i,1,k+1) = Foy*(2*Bib*Tb + 2*T(i,2,k) + T(i+1,1,k) + T(i-1,1,k) + ...
                     ((1/Foy) - 2*Bib - 4)*T(i,1,k));
    end

    %  TOP boundary (j = n)
    for i = 2:m-1
        T(i,n,k+1) = Foy*(2*Bit*Tt + 2*T(i,n-1,k) + T(i+1,n,k) + T(i-1,n,k) + ...
                     ((1/Foy) - 2*Bit - 4)*T(i,n,k));
    end

    %  Corner Nodes
    T(1,1,k+1) = 2*Fox*(T(2,1,k) + T(1,2,k) + Bit*Tt + Bir*Tr + ...
                  (-Bit - Bir + (1/(2*Fox)) - 2)*T(1,1,k));

    T(m,1,k+1) = 2*Fox*(T(m-1,1,k) + T(m,2,k) + Bib*Tb + Bir*Tr + ...
                  (-Bib - Bir + (1/(2*Fox)) - 2)*T(m,1,k));

    T(m,n,k+1) = 2*Fox*(T(m-1,n,k) + T(m,n-1,k) + Bib*Tb + Bil*Tl + ...
                  (-Bib - Bil + (1/(2*Fox)) - 2)*T(m,n,k));

    T(1,n,k+1) = 2*Fox*(T(2,n,k) + T(1,n-1,k) + Bit*Tt + Bil*Tl + ...
                  (-Bit - Bil + (1/(2*Fox)) - 2)*T(1,n,k));

    % Interior nodes
    for i = 2:m-1
        for j = 2:n-1
            T(i,j,k+1) = T(i,j,k) + Fox*(T(i+1,j,k) - 2*T(i,j,k) + T(i-1,j,k)) + ...
                                       Foy*(T(i,j+1,k) - 2*T(i,j,k) + T(i,j-1,k));
        end
    end

end

%% RESULTS AFTER EACH STEP
T_step1 = flipud(T(:,:,2)');  
T_step2 = flipud(T(:,:,3)');  

fprintf('\nTemperature matrix after FIRST time step (t = %.4f s):\n', delta_t);
disp(T_step1);

fprintf('\nTemperature matrix after SECOND time step (t = %.4f s):\n', 2*delta_t);
disp(T_step2);

%% VISUALIZATION
figure;
subplot(1,2,1);
imagesc(T_step1);
colorbar;
title('After 1st Step (t = 0.001 s)');
xlabel('X nodes');
ylabel('Y nodes');
axis equal tight;

subplot(1,2,2);
imagesc(T_step2);
colorbar;
title('After 2nd Step (t = 0.002 s)');
xlabel('X nodes');
ylabel('Y nodes');
axis equal tight;


