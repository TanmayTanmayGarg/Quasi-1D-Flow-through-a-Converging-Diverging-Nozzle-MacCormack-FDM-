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
N     = 100;                % Number of grid points (from user)
CFL = 0.5;
x     = linspace(0, L, N);
dx    = x(2) - x(1);
P_out = 6136.34;    

%initial guess, may be changed based on the requirements
P_exit = P_out;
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
tolerance = 1e-5;
iter = 0;
while residual > tolerance 
    iter = iter+1;
    Q_old = Q;
    
    Q1 = Q(1,:); Q2 = Q(2,:); Q3 = Q(3,:);
    rho = Q1 ./ (A);
    U_local = Q2 ./ (Q1);
    rhoE_total = Q3 ./ (A ); 
    E_total = rhoE_total ./ (rho );
    e_internal = E_total - 0.5 * U_local.^2;
    T_local = e_internal / cv;
    T_local = max(T_local, 1e-6); 
    
    a_local = sqrt(max(0, gamma * Rgas .* T_local));
    dt_local = CFL * dx ./ (abs(U_local) + a_local );
    dt = min(dt_local);
    
    % Predictor step
    Q_pred = Q; % Initialize
    [F, J] = calculate_F_J_vectors(Q, A, dAdx, gamma);
    
    for row = 1:3
        for col = 2:N-1
            Q_pred(row,col) = ( J(row,col) - (F(row,col+1) - F(row,col))/dx )*dt + Q(row,col);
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
    V_N = Q_pred(2,N) / (Q_pred(1,N) );
    
    % 3. Decode T from the interior points (N-1) and (N-2)
    V_N1 = Q_pred(2,N-1) / (Q_pred(1,N-1));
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
    
    % Corrector step
    [F_pred, J_pred] = calculate_F_J_vectors(Q_pred, A, dAdx, gamma);
    Q_corrector_temp = Q_pred;
    
    for row = 1:3
        for col = 2:N-1
            Q_corrector_temp(row,col) = Q_pred(row,col) + ( J_pred(row,col) - (F_pred(row,col) - F_pred(row,col-1))/dx )*dt;
        end
    end
        
    % SUBSONIC INLET BC (i=1)
    V_2_corr = Q_corrector_temp(2,2) / (Q_corrector_temp(1,2) );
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
    V_N1_corr = Q_corrector_temp(2,N-1) / (Q_corrector_temp(1,N-1));
    V_N2_corr = Q_corrector_temp(2,N-2) / (Q_corrector_temp(1,N-2));
    E_N1_corr = Q_corrector_temp(3,N-1) / (Q_corrector_temp(1,N-1));
    E_N2_corr = Q_corrector_temp(3,N-2) / (Q_corrector_temp(1,N-2));
    
    e_N1_corr = E_N1_corr - 0.5*V_N1_corr^2;
    e_N2_corr = E_N2_corr - 0.5*V_N2_corr^2;
    
    T_N1_corr = e_N1_corr / cv;
    T_N2_corr = e_N2_corr / cv;
    
    % 4. Extrapolate T_N
    T_N_corr = 2*T_N1_corr - T_N2_corr;
    
    % 5. Calculate corrected rho_N
    rho_N_corr_corrected = P_exit / (Rgas * T_N_corr );

    % 6. Recalculate Q_corrector_temp(N)
    Q_corrector_temp(1,N) = rho_N_corr_corrected * A(N);
    Q_corrector_temp(2,N) = rho_N_corr_corrected * A(N) * V_N_corr;
    Q_corrector_temp(3,N) = rho_N_corr_corrected * A(N) * (cv*T_N_corr + 0.5*V_N_corr^2);
    
    % Final time step average to get second order accuracy 
    Q = 0.5 * (Q_old + Q_corrector_temp);
    
    % Residual
    residual = norm(Q-Q_old);
    
    if mod(iter,200)==0 || iter == 1
        fprintf('Iter %d, residual = %.3e, dt = %.3e\n', iter, residual, dt);
    end
end
%%
% Post-process: extract primitive variables and plot
rho = Q(1,:) ./ A;
U = Q(2,:) ./ Q(1,:);
E_total = Q(3,:) ./ (A.*rho); % Added
e_internal = E_total - 0.5 * U.^2;
T = e_internal / cv;
P = rho .* Rgas .* T;

% Figures 
a  = sqrt(gamma * Rgas .* T);
M = U ./ a;
P_norm = P / P0;
rho_norm = rho / rho0;
T_norm = T / T0;
x = linspace(0, max(x), length(P)); 
[M_an, P_an, T_an, rho_an] = calculate_analytical_solution(x, A, gamma, P0, T0, rho0, P_exit);


figure(1);
subplot(4,1,1);
plot(x, P_norm, 'LineWidth', 2.3, 'DisplayName', 'Computed'); hold on;
plot(x, P_an/P0, 'LineWidth', 1, 'DisplayName', 'Analytical');
ylabel('P/P_0'); grid on; title('Pressure Ratio'); legend('Location','best'); hold off;

subplot(4,1,2);
plot(x, rho_norm, 'LineWidth', 2.3, 'DisplayName', 'Computed'); hold on;
plot(x, rho_an/rho0, 'LineWidth', 1, 'DisplayName', 'Analytical');
ylabel('\rho/\rho_0'); grid on; title('Density Ratio'); legend('Location','best'); hold off;

subplot(4,1,3);
plot(x, T_norm,  'LineWidth', 2.3, 'DisplayName', 'Computed'); hold on;
plot(x, T_an/T0,  'LineWidth', 1, 'DisplayName', 'Analytical');
ylabel('T/T_0'); grid on; title('Temperature Ratio'); legend('Location','best'); hold off;

subplot(4,1,4);
plot(x, M, 'LineWidth', 2.3, 'DisplayName', 'Computed'); hold on;
plot(x, M_an, 'LineWidth', 1, 'DisplayName', 'Analytical');
xlabel('x (m)'); ylabel('Mach Number, M'); grid on; title('Mach Number'); 
legend('Location','best'); hold off;

sgtitle(sprintf('Subsonic Flow: Computed vs. Analytical Solution (P_{exit}/P_0 = %.3f)', P_exit/P0));

figure;
% NASA pressure data
p_psi = [0.9636506 0.9634708 0.9629258 0.9619994 0.9606641 0.9588791 0.9565899 ...
    0.9537245 0.9501908 0.9458735 0.9406303 0.934255 0.9266265 0.9173993 ...
    0.9063088 0.8930188 0.8771661 0.8583872 0.8363656 0.8109176 0.7821286 ...
    0.7505741 0.7176939 0.6864491 0.6622707 0.6527760 0.6560383 0.6652070 ...
    0.6787986 0.6951735 0.7129585 0.7311446 0.7490404 0.7661875 0.7823024 ...
    0.7972215 0.8108676 0.8232222 0.8343071 0.8441703 0.8528739 0.8604878 ...
    0.8670827 0.8727270 0.8774845 0.8814117 0.8845576 0.8869622 0.8886572 ...
    0.8896652 0.8900000];
x_in = linspace(0,10,length(p_psi));
x_m_NASA = x_in * 0.0254;      % inch → meter
p_Pa_NASA = p_psi * 6894.76;   % psi → Pa
plot(x_m_NASA, p_Pa_NASA, 'LineWidth',2, 'DisplayName', 'NASA Data'); hold on;
plot(x, P,'o' ,'LineWidth', 2, 'DisplayName', 'Computed');
xlabel('x (m)'); ylabel('Pressure (Pa)');
title('Pressure Comparison (Computed vs NASA)');
legend('Location','best'); grid on;

figure;
% NASA Mach number data
M_NASA = [0.2305986 0.2311824 0.2329429 0.2359077 0.2401235 0.2456567 0.2525952 ...
    0.2610493 0.2711545 0.2830723 0.2969925 0.3131352 0.3317496 0.3531143 ...
    0.3775311 0.4053157 0.4367796 0.4721986 0.5117609 0.5554809 0.6030496 ...
    0.6535671 0.7050224 0.7532675 0.7904066 0.8049845 0.7999743 0.785896 ...
    0.7650277 0.7398368 0.7123653 0.6840839 0.6559903 0.6287439 0.6027672 ...
    0.5783231 0.5555651 0.5345717 0.5153693 0.4979494 0.4822819 0.4683219 ...
    0.4560181 0.4453161 0.4361631 0.4285094 0.422310 0.4175303 0.4141374 ...
    0.4121103 0.4114360];
x_in = linspace(0,10,length(M_NASA));
x_m_NASA = x_in * 0.0254;
plot(x_m_NASA, M_NASA, 'LineWidth', 2, 'DisplayName', 'NASA Data'); hold on;
plot(x, M, 'o','LineWidth', 1, 'DisplayName', 'Computed');
xlabel('x (m)'); ylabel('Mach Number, M');
title('Mach Number Comparison (Computed vs NASA)');
legend('Location','best'); grid on;

%% Mach Number countour plot across the nozzle( I have taken help from AI to plot this, because I was not familier how to countour plot across the nozzle geometry. )
figure;
Nx = length(x); Ny = 100;
[X, Y] = meshgrid(x, linspace(0, 1, Ny));
A_rel = A / max(A);
Y_scaled = Y .* sqrt(A./pi);
T_field = repmat(M, Ny, 1); % Plotting Mach, not Temp
X_full = [X; X];
Y_full = [Y_scaled; -Y_scaled];
T_full = [T_field; flipud(T_field)];
contourf(X_full, Y_full, T_full, 1000, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('Nozzle Radius');
title('Mach Contour along CD Nozzle');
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
    
    rho = Q1 ./ (A );
    U = Q2 ./ (Q1);
    rhoE = Q3 ./ (A ); 
    rho_e = rhoE - 0.5 * rho .* U.^2;
    P = (gamma-1) * rho_e;
    
    F(1,:) = Q2;
    F(2,:) = (Q2.^2 ./ (Q1 )) + P .* A;
    F(3,:) = (Q3 + P .* A) .* U;
    
    J(2,:) = P .* dAdx;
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

%% To find the referance solution using analytical formula to(which has to be used to compare with numerical/computed data) I have taken help from AI, And the below code is written by AI 

function [M_an, P_an, T_an, rho_an] = calculate_analytical_solution(x, A, gamma, P0, T0, rho0, P_exit)
    N = length(x);
    
    % Initialize analytical vectors
    M_an = zeros(1, N);
    P_an = zeros(1, N);
    T_an = zeros(1, N);
    rho_an = zeros(1, N);
    
    g = gamma;
    
    % 1. Find the Analytical Exit Mach Number, M_e
    %    from P_exit/P0 = (1 + 0.5*(g-1)*M_e^2)^(-g/(g-1))
    P_ratio_exit = P_exit / P0;
    M_e_sq = (2/(g-1)) * ( P_ratio_exit^(-(g-1)/g) - 1 );
    M_e = sqrt(M_e_sq);
    
    % 2. Find the reference sonic area A* for this *specific* flow
    %    using the Area-Mach relation at the exit (x=L)
    A_L = A(end); % Area at the exit
    area_func = @(M) (1/M) * ((2/(g+1)) * (1 + 0.5*(g-1)*M^2))^((g+1)/(2*(g-1)));
    A_star = A_L / area_func(M_e);
    
    % 3. Now loop through all grid points and find the local M
    for i = 1:N
        A_ratio = A(i) / A_star;
        
        % Define the function to find the root for: f(M) = 0
        f = @(M) A_ratio - area_func(M);
        
        % For SUBSONIC flow, we ALWAYS find the root between 0 and 1
        % We must avoid M=0, so we start at a small number
        M_an(i) = bisection_solver(f, 0.0001, 0.9999); 
    end
    
    % 4. Calculate other properties using the analytical Mach number
    
    % T/T0 (Eq. 10)
    T_ratio = (1 + 0.5*(g-1)*M_an.^2).^(-1);
    T_an = T_ratio * T0;
    
    % P/P0 (Eq. 8)
    P_ratio = (1 + 0.5*(g-1)*M_an.^2).^(-g/(g-1));
    P_an = P_ratio * P0;
    
    % rho/rho0 (Eq. 9)
    rho_ratio = (1 + 0.5*(g-1)*M_an.^2).^(-1/(g-1));
    rho_an = rho_ratio * rho0;
end

% --- Custom Bisection Solver (not in-built) ---
function root = bisection_solver(f, a, b)
    tol = 1e-6;
    max_iter = 100;
    
    fa = f(a);
    fb = f(b);
    
    if fa * fb > 0
        % This case is sensitive, especially at the throat
        % where the root might be very close to 1.
        % We just return the closest boundary
        if abs(fa) < abs(fb)
            root = a;
        else
            root = b;
        end
        return;
    end
    
    for iter = 1:max_iter
        c = (a + b) / 2;
        fc = f(c);
        
        if abs(fc) < tol || (b-a)/2 < tol
            root = c;
            return;
        end
        
        if fa * fc < 0
            b = c;
        else
            a = c;
            fa = fc;
        end
    end
    root = (a+b)/2;
end