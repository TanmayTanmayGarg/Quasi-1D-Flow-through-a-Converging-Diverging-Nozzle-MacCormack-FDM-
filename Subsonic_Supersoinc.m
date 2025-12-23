clc; clearvars; close all;

% solver params

gamma = 1.4;                % Specific heat ratio
Rgas  = 287.0;             % Specific gas constant (J/kg-K)
cv    = Rgas / (gamma - 1);% Specific heat at constant volume
cp    = gamma * Rgas / (gamma - 1);
P0    = 6894.76;           % Total (stagnation) pressure (Pa)
T0    = 55.56;             % Total (stagnation) temperature (K)
rho0  = P0 / (Rgas * T0);  % Stagnation density (kg/m^3)
L     = 0.254;             % Length (m)
N     = 100;                % Number of grid points
CFL = 0.5;
x     = linspace(0, L, N);
dx    = x(2) - x(1);
P_out =1103.16;  % New P_out for supersonic case (P/P0 = 0.3)

P_exit = P_out; 
fprintf('Target P_exit/P0 ratio for initial guess: %.3f\n', P_exit/P0);

%initial guess, may be changed based on the requirements
T_out = T0; 
V_in = 5; 
V_out = 250;

rho_N = rho0;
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
tolerance = 1e-3;
iter = 0;

while residual > tolerance     
    Q_old = Q;
    
    Q1 = Q(1,:);      % rho * A
    Q2 = Q(2,:);      % rho * A * U
    Q3 = Q(3,:);      % rho * A * (e + U^2/2)
    
    rho = Q1 ./ (A );
    U_local = Q2 ./ (Q1);
    
    rhoE_total = Q3 ./ (A);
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
    V_2 = Q_pred(2,2) / Q_pred(1,2);
    V_3 = Q_pred(2,3) / Q_pred(1,3);
    V_1 = 2*V_2 - V_3; %extrapolate
    T_1 = T0 - V_1^2 / (2*cp);
    e_1 = cv * T_1;
    rho_1 = rho0 * (T_1 / T0)^(1 / (gamma-1)); %visit to report section 1.4 to understand this.
    Q_pred(1,1) = rho_1 * A(1);
    Q_pred(2,1) = rho_1 * A(1) * V_1;
    Q_pred(3,1) = rho_1 * A(1) * (e_1 + 0.5 * V_1^2);
    
    %% Extrapolate SUPERSONIC OUTLET BC (i=N) for Q_pred
    Q_pred(1,N) = 2*Q_pred(1,N-1) - Q_pred(1,N-2);
    Q_pred(2,N) = 2*Q_pred(2,N-1) - Q_pred(2,N-2);
    Q_pred(3,N) = 2*Q_pred(3,N-1) - Q_pred(3,N-2);
    [F_pred, J_pred] = calculate_F_J_vectors(Q_pred, A, dAdx, gamma);
    
    %% Correcter step
    Q_corrector_temp = Q_pred;
    
    for row = 1:3
        for col = 2:N-1
            Q_corrector_temp(row,col) = Q_pred(row,col) + ( J_pred(row,col) - (F_pred(row,col) - F_pred(row,col-1))/dx )*dt;
        end
    end
    
    % SUBSONIC INLET BC (i=1) for Q_corrector_temp 
    V_2_corr = Q_corrector_temp(2,2) / Q_corrector_temp(1,2);
    V_3_corr = Q_corrector_temp(2,3) / Q_corrector_temp(1,3);
    V_1_corr = 2*V_2_corr - V_3_corr;
    T_1_corr = T0 - V_1_corr^2 / (2*cp);
    rho_1_corr = rho0 * (T_1_corr / T0)^(1 / (gamma-1));
    e_1_corr = cv * T_1_corr;
    Q_corrector_temp(1,1) = rho_1_corr * A(1);
    Q_corrector_temp(2,1) = rho_1_corr * A(1) * V_1_corr;
    Q_corrector_temp(3,1) = rho_1_corr * A(1) * (e_1_corr + 0.5 * V_1_corr^2);
    
    %% All variables are extrapolated from the interior.
    Q_corrector_temp(1,N) = 2*Q_corrector_temp(1,N-1) - Q_corrector_temp(1,N-2);
    Q_corrector_temp(2,N) = 2*Q_corrector_temp(2,N-1) - Q_corrector_temp(2,N-2);
    Q_corrector_temp(3,N) = 2*Q_corrector_temp(3,N-1) - Q_corrector_temp(3,N-2);
    
    
    % Final time step average to get second order accuracy 
    Q = 0.5 * (Q_old + Q_corrector_temp);
    
    % Residual
    residual = norm(Q-Q_old);
    
    if mod(iter,200)==0 || iter == 1
        fprintf('Iter %d, residual = %.3e, dt = %.3e\n', iter, residual, dt);
    end
end

%% Post-process: extract primitive variables and plot
rho = Q(1,:) ./ A;
U = Q(2,:) ./ Q(1,:);
E_total = Q(3,:) ./ (A.*rho);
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
[M_an, P_an, T_an, rho_an] = calculate_analytical_solution(x, A, gamma, P0, T0, rho0);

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

sgtitle('Supersonic Flow: Computed vs. Analytical Solution');

figure;
plot(x, P, 'LineWidth', 7, 'DisplayName', 'Computed (Supersonic)'); hold on;

% NASA Supersonic Pressure Data
p_psi = [0.9608492 0.9606546 0.9600656 0.9590641 0.9576204 0.9556900 0.9532128 ...
    0.9501103 0.9462820 0.9416005 0.9359082 0.9290103 0.9206690 0.9105966 ...
    0.8984537 0.8838449 0.8663263 0.8454205 0.8206479 0.7915765 0.7578946 ...
    0.7194992 0.6765875 0.6297246 0.5798628 0.5286468 0.4983042 0.4686222 ...
    0.4395775 0.4114938 0.3846425 0.3592383 0.3354384 0.3133435 0.2930009 ...
    0.2744158 0.2575561 0.2423654 0.2287681 0.2166777 0.2060031 0.1966533 ...
    0.1885405 0.1815824 0.1757052 0.1708438 0.1669425 0.1639555 0.1618473 ...
    0.1605926 0.1601759];
x_in = linspace(0,10,length(p_psi));
x_m_NASA = x_in * 0.0254;          % inch → meter
p_Pa_NASA = p_psi * 6894.76;       % psi → Pa

plot(x_m_NASA, p_Pa_NASA, 'LineWidth', 2, 'DisplayName', 'NASA Analytic (Supersonic)');
xlabel('x (m)');
ylabel('Pressure (Pa)');
title('Pressure Comparison (Supersonic Flow, P_{exit} = 1103.07 Pa)');
legend('Location','best');
grid on;
hold off;

figure;
plot(x, M, 'LineWidth', 7, 'DisplayName', 'Computed (Supersonic)'); hold on;

% NASA Supersonic Mach Number Data
M_NASA = [0.2395428 0.2401525 0.2419912 0.2450882 0.2494931 0.2552769 0.2625332 ...
    0.2713805 0.2819642 0.2944594 0.3090735 0.3260485 0.3456640 0.3682380 ...
    0.3941266 0.4237210 0.4574398 0.4957166 0.5389794 0.5876219 0.6419665 ...
    0.7022194 0.7684249 0.8404243 0.9178230 0.9997698 1.049278 1.099540 ...
    1.150450 1.201643 1.252754 1.303419 1.353288 1.402030 1.449334 1.494914 ...
    1.538515 1.579906 1.618885 1.655275 1.688924 1.719701 1.747494 1.772210 ...
    1.793771 1.812114 1.827187 1.838950 1.847373 1.852435 1.854124];
x_in = linspace(0,10,length(M_NASA));
x_m_NASA = x_in * 0.0254;          % inch → meter

plot(x_m_NASA, M_NASA, 'LineWidth', 2, 'DisplayName', 'NASA Analytic (Supersonic)');
xlabel('x (m)');
ylabel('Mach Number, M');
title('Mach Number Comparison (Supersonic Flow, P_{exit} = 1103.07 Pa)');
legend('Location','best');
grid on;
hold off;


%% Mach Number countour plot across the nozzle( I have taken help from AI to plot this, because I was not familier how to countour plot across the nozzle geometry. )
figure;
Nx = length(x);
Ny = 100; 
[X, Y] = meshgrid(x, linspace(0, 1, Ny));
Y_scaled = Y .* sqrt(A./pi); % 

% Mach field repeated along vertical direction
M_field = repmat(M, Ny, 1);
% Mirror about centerline
X_full = [X; X];
Y_full = [Y_scaled; -Y_scaled];
M_full = [M_field; flipud(M_field)];
% Plot contour
contourf(X_full, Y_full, M_full, 500, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('Distance from Nozzle centerline');
title('Mach Number Contour along CD Nozzle');
colormap(jet);
grid on;

%% Local functions
function Q_init = convert_to_conservative(N, A, cv, T, V, rho)
    e = cv * T; 
    Q_init = zeros(3, N);
    Q_init(1,:) = rho .* A;                 % rho * A
    Q_init(2,:) = rho .* A .* V;            % rho * A * U
    Q_init(3,:) = rho .* A .* (e + V.^2/2); % rho * A * (e + 0.5 U^2)
end

function [F, J] = calculate_F_J_vectors(Q, A, dAdx, gamma)
    N = size(Q,2);
    F = zeros(3,N);
    J = zeros(3,N);
     
    Q1 = Q(1,:);
    Q2 = Q(2,:);
    Q3 = Q(3,:);
    rho = Q1 ./ (A );
    U = Q2 ./ (Q1 );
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
function [M_an, P_an, T_an, rho_an] = calculate_analytical_solution(x, A, gamma, P0, T0, rho0)
    % Find throat area and index
    [A_star, i_throat] = min(A);
    N = length(x);
    
    % Initialize analytical vectors
    M_an = zeros(1, N);
    P_an = zeros(1, N);
    T_an = zeros(1, N);
    rho_an = zeros(1, N);
    
    % Define the Area-Mach function (Eq. 11)
    g = gamma;
    area_func = @(M) (1/M) * ((2/(g+1)) * (1 + 0.5*(g-1)*M^2))^((g+1)/(2*(g-1)));
    
    % Loop through each grid point
    for i = 1:N
        A_ratio = A(i) / A_star;
        
        % Define the function we want to find the root of: f(M) = 0
        % f(M) = A/A* - (Analytical Area Function)
        f = @(M) A_ratio - area_func(M);
        
        if i < i_throat
            % Subsonic section: Find root between 0 and 1
            M_an(i) = bisection_solver(f, 0.0001, 1.0);
        elseif i == i_throat
            % Throat
            M_an(i) = 1.0;
        else
            % Supersonic section: Find root between 1 and a large number
            M_an(i) = bisection_solver(f, 1.0, 10.0); % 10.0 is a safe upper guess
        end
    end
    
    % Now calculate other properties using the analytical Mach number
    
    % T/T0 (Eq. 10)
    T_ratio = (1 + 0.5*(gamma-1)*M_an.^2).^(-1);
    T_an = T_ratio * T0;
    
    % P/P0 (Eq. 8)
    P_ratio = (1 + 0.5*(gamma-1)*M_an.^2).^(-gamma/(gamma-1));
    P_an = P_ratio * P0;
    
    % rho/rho0 (Eq. 9)
    rho_ratio = (1 + 0.5*(gamma-1)*M_an.^2).^(-1/(gamma-1));
    rho_an = rho_ratio * rho0;
end

% --- NEW FUNCTION: Custom Bisection Solver (not in-built) ---
function root = bisection_solver(f, a, b)
    % Solves f(x) = 0 in the bracket [a, b]
    tol = 1e-6;
    max_iter = 100;
    
    fa = f(a);
    fb = f(b);
    
    if fa * fb > 0
        warning('Root is not bracketed or multiple roots exist.');
        root = (a+b)/2; % Return midpoint as best guess
        return;
    end
    
    for iter = 1:max_iter
        c = (a + b) / 2;
        fc = f(c);
        
        % Check for convergence
        if abs(fc) < tol || (b-a)/2 < tol
            root = c;
            return;
        end
        
        % Update the bracket
        if fa * fc < 0
            b = c;
        else
            a = c;
            fa = fc;
        end
    end
    
    root = (a+b)/2; % Return best guess after max iterations
end