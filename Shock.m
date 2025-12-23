clc; clearvars; close all;
% Physical olver params
gamma = 1.4;                % Specific heat ratio
Rgas  = 287.0;             % Specific gas constant (J/kg-K)
cv    = Rgas / (gamma - 1);% Specific heat at constant volume
cp    = gamma * Rgas / (gamma - 1);
P0    = 6894.76;           % Total (stagnation) pressure (Pa)
T0    = 55.56;             % Total (stagnation) temperature (K)
rho0  = P0 / (Rgas * T0);  % Stagnation density (kg/m^3)
L     = 0.254;             % Length (m)
N     = 1000;                % Number of grid points
CFL = 1;
x     = linspace(0, L, N);
dx    = x(2) - x(1);

% Artificial viscosity coefficient
C_art = 0.005; 

P_out = 5171.07;   
P_exit = P_out;


%initial guess, may be changed based on the requirements
V_in = 10; V_out = 100;T_out = T0; rho_N = rho0;
rho = rho0 + (rho_N - rho0) * (x / L);
T = T0 + (T_out - T0) * (x / L);
V = V_in + (V_out - V_in) * (x / L);

% Geometry
[A, dAdx] = define_geometry(x, dx);
% Initialize flow field (returns Q as 3xN matrix)
Q = convert_to_conservative(N, A, cv, T, V, rho);
% Initial F and source J
[F, J] = calculate_F_J_vectors(Q, A, dAdx, gamma);
residual = 10;
tolerance = 1e-6; 
iter = 0;
while residual > tolerance  
    iter = iter+1;
    Q_old = Q;
    Q1 = Q(1,:); Q2 = Q(2,:); Q3 = Q(3,:);
    rho = Q1 ./ (A );
    U_local = Q2 ./ (Q1);
    rhoE_total = Q3 ./ (A ); 
    E_total = rhoE_total ./ (rho);
    e_internal = E_total - 0.5 * U_local.^2;
    T_local = e_internal / cv;
    T_local = max(T_local, 1e-6); 
    a_local = sqrt(max(0, gamma * Rgas .* T_local));
    dt_local = CFL * dx ./ (abs(U_local) + a_local );
    dt = min(dt_local);
    
    if(C_art == 0)
        [S_t] = 0*Q;
    else
        [S_t] = calculate_damping(Q_old, A, C_art, N, Rgas, cv);
    end

    % Predictor step
    Q_pred = Q; 
    [F, J] = calculate_F_J_vectors(Q, A, dAdx, gamma);
    
    for row = 1:3
        for col = 2:N-1
            dQdt_pred = ( J(row,col) - (F(row,col+1) - F(row,col))/dx );
            Q_pred(row,col) = Q(row,col) + dQdt_pred*dt + S_t(row, col);
        end
    end
    
    % SUBSONIC INLET BC (i=1)
    V_2 = Q_pred(2,2) / (Q_pred(1,2) );
    V_3 = Q_pred(2,3) / (Q_pred(1,3) );
    V_1 = 2*V_2 - V_3;
    T_1 = T0 - V_1^2 / (2*cp);
    e_1 = cv * T_1;
    rho_1 = rho0 * (T_1 / T0)^(1 / (gamma-1)); %visit to report section 1.4 to understand this.
    Q_pred(1,1) = rho_1 * A(1);
    Q_pred(2,1) = rho_1 * A(1) * V_1;
    Q_pred(3,1) = rho_1 * A(1) * (e_1 + 0.5 * V_1^2);
    
    % 1. Extrapolate all Q values to the exit node N
    Q_pred(1,N) = 2*Q_pred(1,N-1) - Q_pred(1,N-2);
    Q_pred(2,N) = 2*Q_pred(2,N-1) - Q_pred(2,N-2);
    Q_pred(3,N) = 2*Q_pred(3,N-1) - Q_pred(3,N-2);

    % 2. Find V_N
    V_N = Q_pred(2,N) / (Q_pred(1,N)  );

    % 3. Decode T from the interior points (N-1) and (N-2)
    V_N1 = Q_pred(2,N-1) / (Q_pred(1,N-1) );
    V_N2 = Q_pred(2,N-2) / (Q_pred(1,N-2) );
    E_N1 = Q_pred(3,N-1) / (Q_pred(1,N-1) );
    E_N2 = Q_pred(3,N-2) / (Q_pred(1,N-2) );
    e_N1 = E_N1 - 0.5*V_N1^2;
    e_N2 = E_N2 - 0.5*V_N2^2;
    T_N1 = e_N1 / cv;
    T_N2 = e_N2 / cv;

    % 4. Extrapolate T_N
    T_N = 2*T_N1 - T_N2;

    % 5. Calculate corrected rho_N 
    rho_N_corrected = P_exit / (Rgas * T_N );

    % 6. Recalculate Q(N) with this corrected density
    Q_pred(1,N) = rho_N_corrected * A(N);
    Q_pred(2,N) = rho_N_corrected * A(N) * V_N;
    Q_pred(3,N) = rho_N_corrected * A(N) * (cv*T_N + 0.5*V_N^2);

    
    if(C_art == 0)
        [S_pred] = 0*Q_pred;
    else
        [S_pred] = calculate_damping(Q_pred, A, C_art, N, Rgas, cv);
    end
    % Corrector step
    [F_pred, J_pred] = calculate_F_J_vectors(Q_pred, A, dAdx, gamma);
    Q_corrector_temp = Q_pred; 
    
    for row = 1:3
        for col = 2:N-1
            dQdt_corr = ( J_pred(row,col) - (F_pred(row,col) - F_pred(row,col-1))/dx );
            Q_corrector_temp(row,col) = Q_pred(row,col) + dQdt_corr*dt + S_pred(row, col);
        end
    end
    
    % SUBSONIC INLET BC (i=1)
    V_2_corr = Q_corrector_temp(2,2) / (Q_corrector_temp(1,2));
    V_3_corr = Q_corrector_temp(2,3) / (Q_corrector_temp(1,3) );
    V_1_corr = 2*V_2_corr - V_3_corr;
    T_1_corr = T0 - V_1_corr^2 / (2*cp);
    rho_1_corr = rho0 * (T_1_corr / T0)^(1 / (gamma-1));
    e_1_corr = cv * T_1_corr;
    Q_corrector_temp(1,1) = rho_1_corr * A(1);
    Q_corrector_temp(2,1) = rho_1_corr * A(1) * V_1_corr;
    Q_corrector_temp(3,1) = rho_1_corr * A(1) * (e_1_corr + 0.5 * V_1_corr^2);
    
    % 1. Extrapolate all Q values
    Q_corrector_temp(1,N) = 2*Q_corrector_temp(1,N-1) - Q_corrector_temp(1,N-2);
    Q_corrector_temp(2,N) = 2*Q_corrector_temp(2,N-1) - Q_corrector_temp(2,N-2);
    Q_corrector_temp(3,N) = 2*Q_corrector_temp(3,N-1) - Q_corrector_temp(3,N-2);
    
    % 2. Decode extrapolated V_N
    V_N_corr = Q_corrector_temp(2,N) / (Q_corrector_temp(1,N) );
    
    % 3. Decode T from the interior points (N-1) and (N-2)
    V_N1_corr = Q_corrector_temp(2,N-1) / (Q_corrector_temp(1,N-1) );
    V_N2_corr = Q_corrector_temp(2,N-2) / (Q_corrector_temp(1,N-2) );
    E_N1_corr = Q_corrector_temp(3,N-1) / (Q_corrector_temp(1,N-1) );
    E_N2_corr = Q_corrector_temp(3,N-2) / (Q_corrector_temp(1,N-2));
    
    e_N1_corr = E_N1_corr - 0.5*V_N1_corr^2;
    e_N2_corr = E_N2_corr - 0.5*V_N2_corr^2;
    
    T_N1_corr = e_N1_corr / cv;
    T_N2_corr = e_N2_corr / cv;
    
    % 4. Extrapolate T_N
    T_N_corr = 2*T_N1_corr - T_N2_corr;
    
    % 5. Calculate corrected rho_N
    rho_N_corr_corrected = P_exit / (Rgas * T_N_corr  );

    % 6. Recalculate Q_corrector_temp(N)
    Q_corrector_temp(1,N) = rho_N_corr_corrected * A(N);
    Q_corrector_temp(2,N) = rho_N_corr_corrected * A(N) * V_N_corr;
    Q_corrector_temp(3,N) = rho_N_corr_corrected * A(N) * (cv*T_N_corr + 0.5*V_N_corr^2);
    
    % Final time step average to get second order accuracy 
    Q = 0.5 * (Q_old + Q_corrector_temp);
    
    % Residual 
    residual = norm(Q - Q_old);
        
    if mod(iter,200)==0 || iter == 1
        fprintf('Iter %d, residual = %.3e, dt = %.3e\n', iter, residual, dt);
    end
end

%% 
% Post-process: extract primitive variables and plot
rho = Q(1,:) ./ A;
U = Q(2,:) ./ Q(1,:);
E_total = Q(3,:) ./ (A.*rho);
e_internal = E_total - 0.5 * U.^2;
T = e_internal / cv;
P = rho .* Rgas .* T;

%Figures 
a  = sqrt(gamma * Rgas .* T);
M = U ./ a;
P_norm = P / P0;
rho_norm = rho / rho0;
T_norm = T / T0;
x = linspace(0, max(x), length(P));

figure;
subplot(4,1,1);
plot(x, P_norm, '-', 'LineWidth', 1.5);
ylabel('P/P_0'); grid on; title('Pressure Ratio');
subplot(4,1,2);
plot(x, rho_norm, '-', 'LineWidth', 1.5);
ylabel('\rho/\rho_0'); grid on; title('Density Ratio');
subplot(4,1,3);
plot(x, T_norm, '-', 'LineWidth', 1.5);
ylabel('T/T_0'); grid on; title('Temperature Ratio');
subplot(4,1,4);
plot(x, M, '-', 'LineWidth', 1.5);
xlabel('x (m)'); ylabel('Mach Number, M'); grid on; title('Mach Number');
sgtitle(sprintf('Shock-Capturing Solution (P_{exit}/P_0 = %.3f)', P_exit/P0));

% NASA Data: CD Nozzle with Shock in Diffuser (Pexit = 0.75) 
x_in_analytic = [0.0000000 0.2000000 0.4000000 0.6000000 0.8000000 1.000000 1.200000 1.400000 ...
        1.600000 1.800000 2.000000 2.200000 2.400000 2.600000 2.800000 3.000000 ...
        3.200000 3.400000 3.600000 3.800000 4.000000 4.200000 4.400000 4.600000 ...
        4.800000 5.000000 5.200000 5.400000 5.600000 5.800000 6.000000 6.200000 ...
        6.400000 6.600000 6.800000 7.000000 7.200000 7.562273 7.562293 7.800000 ...
        8.000000 8.200000 8.400000 8.600000 8.800000 9.000000 9.200000 9.400000 ...
        9.600000 9.800000 10.00000];
p_psi_analytic = [0.9608492 0.9606546 0.9600656 0.9590641 0.9576204 0.9556900 0.9532128 0.9501103 ...
          0.9462820 0.9416005 0.9359082 0.9290103 0.9206690 0.9105966 0.8984537 0.8838449 ...
          0.8663263 0.8454205 0.8206479 0.7915765 0.7578949 0.7194996 0.6765875 0.6297244 ...
          0.5798625 0.5286784 0.4983041 0.4686213 0.4395776 0.4114939 0.3846422 0.3592384 ...
          0.3354386 0.3133433 0.2930009 0.2744158 0.2575561 0.2312145 0.6621843 0.6818602 ...
          0.6956280 0.7072937 0.7171536 0.7254336 0.7323093 0.7379196 0.7423733 0.7457553 ...
          0.7481276 0.7495343 0.7500000];
x_m_analytic = x_in_analytic * 0.0254;        % inch -> meter
p_Pa_analytic = p_psi_analytic * 6894.76;     % psi -> Pa

figure;
plot(x_m_analytic, p_Pa_analytic, '-', 'LineWidth', 3, 'DisplayName', 'Analytic Data (P_{exit}/P_0=0.75)'); hold on;
plot(x, P, '-', 'LineWidth', 1.5, 'DisplayName', 'Computed (Shock)');
xlabel('x (m)'); ylabel('Pressure (Pa)');
title('Pressure Comparison — CD Nozzle with Shock in Diffuser');
legend('Location','best'); grid on;

% NASA Mach Number Data (Shock in Diffuser) 
M_data_analytic = [0.2395428 0.2401525 0.2419912 0.2450882 0.2494931 0.2552769 0.2625332 0.2713805 ...
           0.2819642 0.2944594 0.3090735 0.3260485 0.3456640 0.3682380 0.3941266 0.4237209 ...
           0.4574398 0.4957166 0.5389793 0.5876219 0.6419663 0.7022193 0.7684249 0.8404238 ...
           0.9178236 0.9996896 1.049277 1.099539 1.150449 1.201643 1.252753 1.303418 ...
           1.353289 1.402030 1.449334 1.494914 1.538515 1.611728 0.6649400 0.6299257 ...
           0.6050369 0.5836372 0.5652872 0.5496644 0.5365254 0.5256820 0.5169889 0.5103350 ...
           0.5056387 0.5028427 0.5019145];
figure;
plot(x_m_analytic, M_data_analytic, '-', 'LineWidth', 3, 'DisplayName', 'Analytic Data (P_{exit}/P_0=0.75)'); hold on;
plot(x, M, '-', 'LineWidth', 1.5, 'DisplayName', 'Computed (Shock)');
xlabel('x (m)'); ylabel('Mach Number, M');
title('Mach Number Comparison — CD Nozzle with Shock in Diffuser');
legend('Location','best'); grid on;

%% Mach Number countour plot across the nozzle( I have taken help from AI to plot this, because I was not familier how to countour plot across the nozzle geometry. )
figure;
Nx = length(x); Ny = 100;
[X, Y] = meshgrid(x, linspace(0, 1, Ny));
Y_scaled = Y .* sqrt(A./pi);
M_field = repmat(M, Ny, 1); % Use Mach number
X_full = [X; X];
Y_full = [Y_scaled; -Y_scaled];
M_full = [M_field; flipud(M_field)];
contourf(X_full, Y_full, M_full, 1000, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('Nozzle Height');
title('Mach Number Contour along CD Nozzle');
colormap(jet);
grid on;

%% Local functions 
function Q_init = convert_to_conservative(N, A, cv, T, V, rho)
    e = cv * T; 
    Q_init = zeros(3, N);
    Q_init(1,:) = rho .* A;                 
    Q_init(2,:) = rho .* A .* V;            
    Q_init(3,:) = rho .* A .* (e + V.^2/2); 
end

function [F, J] = calculate_F_J_vectors(Q, A, dAdx, gamma)
    N = size(Q,2);
    F = zeros(3,N);
    J = zeros(3,N);
    
    Q1 = Q(1,:); Q2 = Q(2,:); Q3 = Q(3,:);
    
    rho = Q1 ./ (A  );
    U = Q2 ./ (Q1  );
    rhoE = Q3 ./ (A  ); 
    rho_e = rhoE - 0.5 * rho .* U.^2;
    P = (gamma-1) * rho_e;
    
    F(1,:) = Q2;
    F(2,:) = (Q2.^2 ./ (Q1  )) + P .* A;
    F(3,:) = (Q3 + P .* A) .* U;
    
    J(2,:) = P .* dAdx;
end

function [S] = calculate_damping(Q, A, C_art, N, Rgas, cv)
    S = zeros(3, N);
    
    rho = Q(1,:) ./ (A );
    U = Q(2,:) ./ (Q(1,:) );
    rhoE = Q(3,:) ./ (A );
    rho_e = rhoE - 0.5 * rho .* U.^2; 
    e = rho_e ./ (rho ); 
    T = e ./ cv;                     
    P = rho .* Rgas .* T;
        
    for i = 2:N-1
        multiplier = C_art * abs(P(i+1) - 2*P(i) + P(i-1)) / ...
                          (P(i+1) + 2*P(i) + P(i-1) );
        
        for row = 1:3
            S(row, i) = multiplier * (Q(row, i+1) - 2*Q(row, i) + Q(row, i-1));
        end
    end
end

function [A, dAdx] = define_geometry(x, dx)
    N = numel(x);
    A = zeros(1,N);
    dAdx = zeros(1,N); 
    k = (0.2 / 0.0254) * pi; 

    for i = 1:N % go to the report section 1.5 to know how to implement this.
        xi = x(i);
        arg = (0.2 * xi/0.0254 - 1.0) * pi;

        if xi < 0.127
            A(i) = 0.0444 - 0.019 * cos(arg);
            dAdx(i) = 0.019 * k * sin(arg);
        else
            A(i) = 0.0318 - 0.0063 * cos(arg);
            dAdx(i) = 0.0063 * k * sin(arg);
        end
    end
end
