% Modeling and Simulation of Aerospace Systems (2022/2023)
% Assignment #2 - Physical modeling of multi-domain systems
% Author: Giordano Grillo
%
% Run the whole script, or one "%% Ex" section at a time. Each section
% clears the workspace and draws its own figures. Dynamics and objective
% functions are defined as local functions at the end of the file.
% Ex. 1 and Ex. 4 read course-provided measurement files from data/
% (see data/README.md).
% Requires: MATLAB R2017b or later, Optimization Toolbox (fmincon).

set(groot, 'defaultAxesTickLabelInterpreter', 'Latex');
set(groot, 'defaultTextInterpreter', 'Latex');
set(groot, 'defaultLegendInterpreter', 'Latex');
set(groot, 'defaultLegendInterpreter', 'Latex');
set(groot, 'defaultLineLineWidth', 1);
set(groot, 'defaultAxesFontSize', 18)
set(groot, 'defaultLegendFontSize', 16)
set(groot, 'defaultColorbarTickLabelInterpreter', 'Latex');

%% Ex. 1
clearvars; close all; clc; format long;

% Data
J = [0.2, 0.1] ;    % Inertia moment [kg*m]
T = 0.1 ;           % External torque [N*m]
t_0 = 0 ;           % Initial time [s]
t_f = 10 ;          % Final time [s]

% 1.1 The mathematical model derived from the first principles is stated in
% the report.

% 1.2 System response with guessed values for the stiffness k and the
% viscous friction coefficient b.

th_0 = zeros(4, 1) ;    % Initial state vector         
k_guess = 2.5 ;         % Guessed stiffness
b_guess = 2 ;           % Guessed viscous friction coefficient
h = 0.01 ;              % Step-size
t_vec = t_0 : h : t_f ; % Vector of the time instants
options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13) ;
[~, state] = ode45(@(t, s) disk_dynamics(t, s, J, k_guess, b_guess, T), t_vec, th_0, options);

ddth = [ k_guess * (state(:, 2) - state(:, 1)) / J(1), (-k_guess * (state(:, 2) - state(:, 1)) ...
                                                        - sign(state(:, 4)) .* b_guess .* (state(:, 4)) .^2 ...
                                                        + T) / J(2) ] ;

figure()
plot(t_vec, state(:, 1), t_vec, state(:, 2))
grid minor
xlabel('t [s]')
ylabel('Angular Position [rad]')
legend('$\theta_1$', '$\theta_2$', 'Location', 'Best')

figure()
plot(t_vec, state(:, 3), t_vec, state(:, 4))
grid minor
xlabel('t [s]')
ylabel('Angular Velocities [rad/s]')
legend('$\dot{\theta}_1$', '$\dot{\theta}_2$', 'Location', 'Best')

figure()
plot(t_vec, ddth(:, 1), t_vec, ddth(:, 2))
grid minor
xlabel('t [s]')
ylabel('Angular Acceleration [rad/s$^2$]')
legend('$\ddot{\theta}_1$', '$\ddot{\theta}_2$', 'Location', 'Best')

% 1.3
samples = readtable(data_file('samples.txt')) ;       % Table of the samples
samples = [samples{:, 2}, samples{:, 3}] ; % Vector of the sampled values

% Optimum values for k and b
val_opt = fmincon(@(x) disk_dynamics_opt(x, J, T, t_vec, th_0, samples), ...
                   [k_guess, b_guess], [], [], [], [], [0 0], [Inf Inf]) ;
k = val_opt(1) ;
b = val_opt(2) ;

% Plots
[~, state_opt] = ode45(@(t, s) disk_dynamics(t, s, J, k, b, T), t_vec, th_0, options);
ddth_opt =[ k * (state_opt(2 : end, 2) - state_opt(2 : end, 1)) / J(1), (-k * (state_opt(2 : end, 2) - ...
                                                                         state_opt(2 : end, 1)) - ...
                                                                         sign(state_opt(2 : end, 4)) .* b .* ...
                                                                         (state_opt(2 : end, 4)) .^2  + T) / J(2)] ;

err_vec = [abs(samples(2 : end, 1) - ddth_opt(:, 1)), abs(samples(2 : end, 2) - ddth_opt(:, 2))] ;

figure()
plot(t_vec(2 : end), state_opt(2 : end, 1), t_vec(2 : end), state_opt(2 : end, 2))
grid minor
xlabel('t [s]')
ylabel('Optimized Angular Position [rad]')
legend('$\theta_1$', '$\theta_2$', 'Location', 'Best')

figure()
plot(t_vec(2 : end), state_opt(2 : end, 3), t_vec(2 : end), state_opt(2 : end, 4))
grid minor
xlabel('t [s]')
ylabel('Optimized Angular Velocities [rad/s]')
legend('$\dot{\theta}_1$', '$\dot{\theta}_2$', 'Location', 'Best')

figure()
plot(t_vec(2 : end), ddth_opt(:, 1), t_vec(2 : end), ddth_opt(:, 2))
grid minor
xlabel('t [s]')
ylabel('Optimized Angular Acceleration [rad/s$^2$]')
legend('$\ddot{\theta}_1$', '$\ddot{\theta}_2$', 'Location', 'Best')

figure()
plot(t_vec(2 : end), err_vec(:, 1), t_vec(2 : end), err_vec(:, 2))
grid minor
xlabel('t [s]')
ylabel('Error')
legend('Error in the first accelerometer', 'Error in the second accelerometer')

%% Ex. 2
clearvars; close all; clc; format long;

% Data
R1 = 100 ;          % Resistance [Ohm]
R2k = 10 ;          % Current-varying Resistance [Ohm/Ampére]
L = 10 ;            % Inductance [Henry]
C = 1e-3 ;          % Capacitance [Farad]
f = 5 ;             % Frequency [Hertz]
V0 = [1; 0] ;       % Initial state of the capacitor

% 2.1 Unpowered case
tspan = [0 5] ;    % Time vector [s]
options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13) ;
[time, state] = ode113(@(t, s) circuit_dynamics(t, s, R1, R2k, C, L), ...
                              tspan, V0, options) ;

figure()
plot(time, state(:, 1))
grid minor
xlabel('t [s]')
ylabel('$V_C$ [V]')

% 2.2 Powered case
V0 = [1; 0] ;                                                   % Initial state of the Capacitor
om = 2*pi*f ;                                                   % Angular frequency [rad/s]
v = @(t) sin(om*t) .* atan(t) ;                                 % Voltage generator waveform [V]
dv = @(t) sin(om*t) ./ (1 + t.^2) + om*cos(om*t).*atan(t) ;     % Derivative of the waveform [V/s]

[time_pow, state_pow] = ode113(@(t, s) powered_circuit_dynamics(t, s, ...
                                      R1, R2k, C, L, v(t), dv(t)), ...
                                      tspan, V0, options) ;

figure()
plot(time_pow, state_pow(:, 1))
grid minor
xlabel('t [s]')
ylabel('$V_C$ [V]')

%% Ex. 3
clearvars; close all; clc; format long;

% 3.1 
% Data
% Legend:
% l = length [m]
% k = Thermal conductivity [W/(m*K)]
% c = Specific heat [J/(kg*K)]
% rho = Density [kg/m^3]
% R = Thermal resistance per unit area [K*m^2/W]
% C = Thermal capacitance per unit area [J*m^2/K]

% Materials:
% Inner Lining (1): Inconel 718
l1 = 3*1e-3 ;
k1 = 11.4 ;
R1 = l1/k1 ;

% Conductor (2): Graphite
l2 = 15*1e-3 ;
k2 = 300 ;
c2 = 710 ;
rho2 = 2260 ;
R2 = l2/k2 ;
C2 = c2*rho2*l2; 

% Interface (3): No material has been selected. The value of its thermal
               % resistance has been assumed considering the typical values 
               % of contact resistances
R3 = 1e-3 ;

% Insulator (4): Cork
l4 = 5*1e-3 ;
k4 = 0.07 ;
c4 = 2100 ;
rho4 = 150 ;
R4 = l4/k4 ;
C4 = c4*rho4*l4; 

% Outer Coating (5): 347 Stainless Steel
l5 = 3*1e-3 ;
k5 = 16.3 ;
R5 = l5/k5 ;

% Temperature function definition
t0 = 0;                                         % Initial Time [s] 
t1 = 1;                                         % End of the Ramp-up Time [s] 
tf = 60;                                        % Final Time [s]
Ti_0 = 293.15 ;                                 % Nozzle initial inner temperature [K]
Ti_max = 1273.15 ;                              % Nozzle maximum inner temperature [K]
To_0 = 293.15 ;                                 % Initial outer temperature [K]
rmp = @(t) t < 1 ;                              % Logical value to identify the ramp temperature time period
const = @(t) t >= 1 ;                           % Logical value to identify the constant temperature time period
ramp = @(t) (Ti_max - Ti_0)*t + Ti_0 ;          % Ramp function
T_i = @(t) ramp(t).*rmp(t) + Ti_max*const(t) ;  % Temperature function

% 3.2
% The physical and mathematical models of the system are shown in the report.

% 3.3
% Single node approach
% System Integration
options = odeset('RelTol',1e-13,'AbsTol', 1e-13) ;
[time, T] = ode45(@(t, T) nozzle_dynamics_one_node(t, T, T_i, To_0, R1, R2, ...
                                                   R3, R4, R5, C2, C4), ...
                                                   [t0 tf], [To_0, To_0], ...
                                                   options) ;

T2 = T(:, 1) ;                                   % Temperature at Node 2
T4 = T(:, 2) ;                                   % Temperature at Node 4
Ti = T_i(time) ;                                 % Inner Wall temperature
To = ones(size(T2)) .* To_0 ;                    % Outer Wall temperature

% Temperature at the nodes with null capacitance
T1 = 1/(2*R1 + R2) .* ((R1 + R2) .* Ti + R1 .* T2) ;
T3 = 1/(R2 + 2*R3 + R4) .* ((R3 + R4) .* T2 + (R2 + R3) .* T4) ;
T5 = 1/(R4 + 2*R5) .* (R5 .* T4 + (R4 + R5) .* To) ;

% Temperature evolution at each Node
figure()
plot(time, Ti) 
hold on
plot(time, T1)
plot(time, T2)
plot(time, T3)
plot(time, T4)
plot(time, T5)
plot(time, To)
legend('$T_i$', '$T_1$', '$T_2$', '$T_3$', '$T_4$', '$T_5$', '$T_o$', 'Location', 'East')
xlabel('t [s]')
ylabel('Temperature [K]')
grid minor

lpos_1 = 1e3.*[0, l1/2, l1 + l2/2, l1 + l2, l1 + l2 + l4/2, ...
                  l1 + l2 + l4 + l5/2, l1 + l2 + l4 + l5] ;     % Node Position vector

% Matrix having in each row the temperature time evolution of a node
T_profile = [Ti, T1, T2, T3, T4, T5, To]' ;

% Grids of time and space
[time_mesh, position_mesh] = meshgrid(time, lpos_1) ;

% Grids to plot the nodes position in 3D
node1 = meshgrid(lpos_1(1), Ti) ;
node2 = meshgrid(lpos_1(2), T1) ;
node3 = meshgrid(lpos_1(3), T2) ;
node4 = meshgrid(lpos_1(4), T3) ;
node5 = meshgrid(lpos_1(5), T4) ;
node6 = meshgrid(lpos_1(6), T5) ;
node7 = meshgrid(lpos_1(7), To) ;

% Temperature evolution in space and time
figure()
colormap('Jet')
surf(position_mesh, time_mesh, T_profile, 'EdgeColor', 'none')
hold on
colorbar
plot3(node1, time, Ti, 'k', ...
      node2, time, T1, 'k', ...
      node3, time, T2, 'k', ...
      node4, time, T3, 'k', ...
      node5, time, T4, 'k', ...
      node6, time, T5, 'k', ...
      node7, time, To, 'k')
xlabel('Thickness [mm]')
ylabel('t [s]')
zlabel('Temperature [K]')
view(90, -90)

% Indexes of the vector 'time' at which the times 05 s, 5 s, 15 s, 25 s
% and 60 s are found in the vector.

% t = 1 s
time_05 = find(time <= 0.5) ;
time_05 = time_05(end) ;

% t = 5 s
time_5 = find(time <= 5) ;
time_5 = time_5(end) ;

% t = 15 s
time_15 = find(time <= 15) ;
time_15 = time_15(end) ;

% t = 25 s
time_25 = find(time <= 25) ;
time_25 = time_25(end) ;

% t = 60 s
time_60 = find(time <= 60) ;
time_60 = time_60(end) ;

% Temperature evolution in space at different times
figure()
plot(lpos_1, T_profile(:, time_05), '.-', ...
     lpos_1, T_profile(:, time_5), '.-', ...
     lpos_1, T_profile(:, time_15), '.-', ...
     lpos_1, T_profile(:, time_25), '.-', ...
     lpos_1, T_profile(:, time_60), '.-', 'MarkerSize', 20)
xlabel('Thickness [mm]')
ylabel('Temperature [K]')
grid minor
legend('T @ 0.5 s', 'T @ 5 s', 'T @ 15 s', 'T @ 25 s', 'T @ 60 s', 'Location', 'Best')

% 3.4
% Two-nodes approach
% System Integration
[time, T] = ode45(@(t, T) nozzle_dynamics_two_nodes(t, T, T_i, To_0, R1, R2, ...
                                                    R3, R4, R5, C2, C4), ...
                                                    [t0 tf], ...
                                                    [To_0, To_0, To_0, To_0], ...
                                                    options) ;

T21 = T(:, 1) ;                   % Temperature at Node 21
T22 = T(:, 2) ;                   % Temperature at Node 22
T41 = T(:, 3) ;                   % Temperature at Node 41
T42 = T(:, 4) ;                   % Temperature at Node 42
Ti = T_i(time) ;                  % Inner Wall temperature
To = ones(size(T21)) .* To_0 ;    % Outer Wall temperature

% Temperature at the nodes with null capacitance
T1 = 1/(2*R1 + R2/2) .* ((R1 + R2/2) .* Ti + R1 .* T21) ;
T3 = 1/(R2/2 + 2*R3 + R4/2) .* ((R3 + R4/2) .* T22 + (R2/2 + R3) .* T41) ;
T5 = 1/(R4/2 + 2*R5) .* (R5 .* T42 + (R4/2 + R5) .* To) ;

figure() % Temperature evolution at each Node
plot(time, Ti)
hold on
plot(time, T1)
plot(time, T21)
plot(time, T22)
plot(time, T3)
plot(time, T41)
plot(time, T42)
plot(time, T5, 'k')
plot(time, To', '--r')
legend('$T_i$', '$T_1$', '$T_{21}$', '$T_{22}$', '$T_3$', '$T_{41}$', '$T_{42}$', '$T_5$', '$T_o$', 'Location', 'East')
ylabel('Temperature [K]')
xlabel('t [s]')
grid minor

% Node Position vector [mm]
lpos_2 = 1e3.*[0, l1/2, l1 + l2/4, l1 + l2*(3/4), l1 + l2, ...
                  l1 + l2 + l4/4, l1 + l2 + l4*(3/4), ...
                  l1 + l2 + l4 + l5/2, l1 + l2 + l4 + l5];

% Matrix having in each row the temperature time evolution of a node
T_profile = [Ti, T1, T21, T22, T3, T41, T42, T5, To]' ;

% Grids of time and space
[time_mesh, position_mesh] = meshgrid(time, lpos_2) ;

% Grids to plot the nodes position in 3D
node1 = meshgrid(lpos_2(1), Ti) ;
node2 = meshgrid(lpos_2(2), T1) ;
node3 = meshgrid(lpos_2(3), T21) ;
node4 = meshgrid(lpos_2(4), T22) ;
node5 = meshgrid(lpos_2(5), T3) ;
node6 = meshgrid(lpos_2(6), T41) ;
node7 = meshgrid(lpos_2(7), T42) ;
node8 = meshgrid(lpos_2(8), T5) ;
node9 = meshgrid(lpos_2(9), To) ;

% Temperature evolution in space and time
figure()
colormap('Jet')
surf(position_mesh, time_mesh, T_profile, 'EdgeColor', 'none')
hold on
colorbar
plot3(node1, time, Ti, 'k', ...
      node2, time, T1, 'k', ...
      node3, time, T21, 'k', ...
      node4, time, T22, 'k', ...
      node5, time, T3, 'k', ...
      node6, time, T41, 'k', ...
      node7, time, T42, 'k', ...
      node8, time, T5, 'k', ...
      node9, time, To, 'k')
xlabel('Thickness [mm]')
ylabel('t [s]')
zlabel('Temperature [K]')
view(90, -90)

% Indexes of the vector 'time' at which the times 0.5 s, 5 s, 15 s, 25 s
% and 60 s are found in the vector.

% t = 0.5 s
time_05 = find(time <= 0.5) ;
time_05 = time_05(end) ;

% t = 5 s
time_5 = find(time <= 5) ;
time_5 = time_5(end) ;

% t = 15 s
time_15 = find(time <= 15) ;
time_15 = time_15(end) ;

% t = 25 s
time_25 = find(time <= 25) ;
time_25 = time_25(end) ;

% t = 60 s
time_60 = find(time <= 60) ;
time_60 = time_60(end) ;

% Temperature evolution in space at different times
figure()
plot(lpos_2, T_profile(:, time_05), '.-', ...
     lpos_2, T_profile(:, time_5), '.-', ...
     lpos_2, T_profile(:, time_15), '.-', ...
     lpos_2, T_profile(:, time_25), '.-', ...
     lpos_2, T_profile(:, time_60), '.-', 'MarkerSize', 20)
xlabel('Thickness [mm]')
ylabel('Temperature [K]')
grid minor
legend('T @ 0.5 s', 'T @ 5 s', 'T @ 15 s', 'T @ 25 s', 'T @ 60 s', 'Location', 'Best')

%% Exercise 4 
clearvars; close all; clc; format long;

% Import data to compare angular velocities
Profile = importdata(data_file('Profile.txt')) ;

Km = 20 ;    % Motor Constant [-]
R = 200 ;    % Resistance [Ohm]
V0 = 2 ;     % Initial Voltage [V]
om = 5 ;     % Angular Frequency [Hz] 
beta = 0.2 ; % Propagation Constant [Hz]
L = 0.002 ;  % Inductance [H]
J1 = 0.5 ;   % Inertia moment of the first disk [kg m^2]
J2 = 0.3 ;   % Inertia moment of the second disk [kg m^2]
b = 0.1 ;    % Damper coefficient [kg m^2]
k = 0.5 ;    % Spring constant [Nm]

% Matrix of the coefficients, to find the eigenvalues of the problem 
A = [ (-R/L)         0          0          (-Km/L)          0
         0           0          0             1             0
         0           0          0             0             1
      (Km/J1)     (-k/J1)     (k/J1)       (-b/J1)        (b/J1)
         0         (k/J2)    (-k/J2)        (b/J2)       (-b/J2) ];

eigEx4 = eig(A) ;

% From the eigenvalues of the matrix A it is possible to see how the system
% is characterized by eigenvalues very different in magnitude, therefore
% this problem is stiff.

% System response
t0 = 0 ;
tf = 30 ;
t_vec = (t0 : 0.01 : tf)' ;

s0 = [0, 0, 0, 0, 0] ;

options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13) ;
[~, state] = ode15s(@(t,s) electro_mech_dynamics(t, s, b, beta, J1, J2, ...
                                                 k, Km, om, R, L, V0), ...
                                                 t_vec , s0, options) ;
figure()
plot(t_vec, state(:, 1))
grid minor
xlabel('t [s]')
ylabel('Current [A]')

figure()
plot(t_vec, state(:, 2), t_vec, state(:, 3))
grid minor
xlabel('t [s]')
ylabel('Angular Position [rad]')
legend('$\theta_1$', '$\theta_2$')

figure()
plot(t_vec, state(:, 4), t_vec, state(:, 5))
grid minor
xlabel('t [s]')
ylabel('Angular Velocity [rad/s]')
legend('$\Omega_1$', '$\Omega_2$')

% Optimum values for Km and R 
t_profile = Profile(:, 1) ;
tic
RKm_opt = fmincon(@(RKm) electro_mech_dynamics_opt(RKm, b, beta, J1, J2, k, ...
                                                    om, L, V0, t_profile, ...
                                                    s0,Profile), [R,Km], ...
                                                    [], [], [], [], ...
                                                    [0 0], [inf inf]) ;
toc
R_opt  = RKm_opt(1) ;
Km_opt = RKm_opt(2) ;

options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
[~, state_opt] = ode15s(@(t,s) electro_mech_dynamics(t, s, b, beta, J1, J2, ...
                                                     k, Km_opt, om, R_opt, ...
                                                     L, V0), t_profile, s0, options);
error = abs(state_opt(:, 5) - Profile(:, 2)) ;
error_sum = sum(error) ;

figure()
plot(t_profile, state_opt(:, 5), t_profile, Profile(:, 2), '--', 'LineWidth', 2)
grid minor
xlabel('t [s]')
ylabel('Angular Velocity [rad/s]')
legend('Computed $\Omega_2$', 'Sampled $\Omega_2$')


figure()
plot(t_profile, error)
grid minor
xlabel('t [s]')
ylabel('Error')

%% Ex. 5
clearvars; close all; clc; format long;

% Data
% Fluid properties
data.rho = 1000 ;            % Density [kg/m^3]
data.c_w = 4186 ;            % Specific heat [J/(Kg*K)] 

% Lines 
data.k_cv = 2 ;              % Pressure drop coefficient across check valve [-]
data.D_l  = 0.02 ;           % Line diameter [m]
data.l_T1 = 0.5  ;           % Line T-1 length [m] 
data.l_34 = 1.5  ;           % Line 3-4 length [m] 
data.l_56 = 2.7  ;           % Line 5-6 length [m] 
data.l_78 = 2.5  ;           % Line 7-8 length [m] 
data.l_9T = 1    ;           % Line 9-T length [m] 

data.f_T1 = 0.032 ;          % Line T-1 friction coefficient [-]
data.f_34 = 0.032 ;          % Line 3-4 friction coefficient [-]
data.f_56 = 0.04  ;          % Line 5-6 friction coefficient [-]
data.f_78 = 0.028 ;          % Line 7-8 friction coefficient [-]
data.f_9T = 0.032 ;          % Line 9-T friction coefficient [-]

% Tank 
data.Pt = 0.1e6 ;            % Tank pressure [Pa]

% Pump pistons 
data.N_p = 9 ;               % Number of pistons[-]
data.D_p = 0.007 ;           % Piston diameter [m]
data.d_p = 0.015 ;           % Distance between pistons [m]
data.Pn  = 5*101325 ;        % Nominal pressure [Pa]

% Pump efficiency
data.eta = 0.95 ;            % Pump volumetric efficency [-]

% Pump pilot piston
data.D_k = 0.01 ;            % Diameter [m]
data.d_k = 0.001 ;           % Diameter of the pipe towards the pilot piston [m]
data.l_c = 0.1 ;             % Control over length [m]
data.th_max = deg2rad(20) ;  % Max angle of control plate [rad]
data.A_pp = pi*data.D_k^2/4 ;% Cross sectional area of the pilot piston [m^2]
data.a_pp = pi*data.d_k^2/4 ;% Cross sectional area of the pipe towards pilot piston [m^2]
data.b = data.l_c*...
         cos(data.th_max);   % [m]
data.c = data.l_c*...
         sin(data.th_max);   % [m]
data.n = 4000/60 ;           % Rotation speed [rps]
data.m_k = 2 ;               % Equivalent mass[kg]
data.F0  = 5 ;               % Pre-loaded force [N]
data.r_k = 1 ;               % Friction coefficient [(N*s)/m]
data.d_k = 0.001 ;           % Pipe diameter [m]
data.k_p = 2.5 ;             % Pilot pipe loss[-] 
data.ps = @(x_k) data.d_p/ ...
                 data.b * ...
                (data.c - ...
                 x_k) ;      % Pilot piston stroke [m]
data.k_k = (data.Pn*...
            data.A_pp - ...
            data.F0)/ ...
            data.c ;         % Stiffness of the pilot piston spring [N/m]

% Distributor
data.k_d = 15 ;              % Pressure drop coefficient [-] 
data.d_o = 0.01 ;            % Diameter [m]
data.t_o = 2 ;               % Time after which valve is fully open [s]

% Filter 
data.k_f = 35 ;              % Pressure drop coefficient [-]
data.k_l = 0.025 ;           % Leaking coefficient [-]

% Heat exchanger 
data.D_e = 0.02 ;            % Pipe diameter [m]
data.L_e = 0.5 ;             % Length of the pipe inside the exchanger [m]
data.A_e = 0.1 ;             % Planar area of exchange [m]
data.chi = 1000;             % [W]

% Heat exchanger layers
data.k_1 = 395 ;             % First layer thermal conductivity [W/(m*K)]
data.l_1 = 0.01 ;            % First layer length [m]

data.k_2 = 310 ;             % Second layer thermal conductivity [W/(m*K)]
data.l_2 = 0.025 ;           % Second layer length [m]
data.rho_2 = 8620 ;          % Second layer density [kg/m^3]
data.cp_2 = 100 ;            % Second layer specific heat capacity [J/(kg*K(]

data.k_3 = 125 ;             % Third layer thermal conductivity [W/(m*K)]
data.l_3 = 0.01 ;            % Third layer length [m]

data.h = 20 ;                % Convective heat transfer coefficient [W/(K*m^2)]

% Initial data
T0 = 350 ;                   % Initial temperature [K]
kT = 20 ;                    % [-]
om = 5 ;                     % [rad/s]
k = 1000 ;                   % [W]
T = @(t) T0 + ...
         kT * cos(om*t) ;    % Temperature profile[K]
 
Tf_0  = 320 ;                % Fluid temperature initial value [K]
Ti_ex = 320 ;                % Heat exchanger layers' initial temperature [K]
Vt_0 = 0.05 ;                % Initial volume inside the tank [m^3]

t0 = 0 ;                     % Initial time [s]
tf = 25 ;                    % Final time [s]

% Thermal resistances at the heat exchanger
data.R1 = data.l_1/(data.k_1*data.A_e) ;
data.R2 = data.l_2/(data.k_2*data.A_e) ;
data.R3 = data.l_3/(data.k_3*data.A_e) ;
data.Rconv = 1/(data.h*data.A_e) ;

% 5.1
% The lumped-approach physical model for the heat exchanger is shown in the
% report.

% 5.2
% The mathematical model of the system is shown in the report.

% 5.3
% To choose the most appropriate integration scheme to integrate the
% dynamics of the system it is necessary to compute its eigenvalues.
m_k = data.m_k ;
k_k = data.k_k ;
r_k = data.r_k ;
L_e = data.L_e ;
D_e = data.D_e ;
rho = data.rho ;
c_w = data.c_w ;
R3 = data.R3 ;
Rconv = data.Rconv ;
A_e = data.A_e ;
l_2 = data.l_2 ;
rho_2 = data.rho_2 ;
cp_2 = data.cp_2 ;
R1 = data.R1 ;
R2 = data.R2 ;

coeffTfTf = -1/(L_e*pi*D_e^2/4*rho*c_w*(R2/2 + R3 + Rconv)) ;
coeffTfT2 = -coeffTfTf ;
coeffT2T2 = -1/(A_e*l_2*rho_2*cp_2)*(1/(R1 + R2/2) + 1/(R2/2 + R3 + Rconv)) ;
coeffT2Tf =  1/(A_e*l_2*rho_2*cp_2*(R2/2 + R3 + Rconv)) ;

A = [    0            1            0            0 
     -k_k/m_k     -r_k/m_k         0            0 
         0            0        coeffTfTf    coeffTfT2
         0            0        coeffT2Tf    coeffT2T2 ] ;

eigEx5 = eig(A) ;

% It can be seen that the eigenvalues characterizing the system differ by
% orders of magnitude, therefore the considered problem is a stiff one. A
% good integration scheme to choose could be 'ode15s'.

% 5.4
% Dynamics of the system
% State0 = [Pilot Piston maximum stroke; Initial velocity; 
%           Fluid Initial Temperature; Temperature of the capacitance layer; 
%           Initial volume in the tank]
state0 = [data.c; 0; Tf_0; Ti_ex; Vt_0] ;
options = odeset('Reltol', 1e-13, 'AbsTol', 1e-13) ;
[time, state] = ode15s(@(t, state) fluid_mech_dynamics(t, state, data, T), ...
                                                      [t0 tf], state0, ...
                                                      options) ;

x_k = state(:, 1) ;                 % Position of the pump pilot piston
v_k = state(:, 2) ;                 % Velocity of the pump pilot piston
Tf = state(:, 3) ;                  % Fluid temperature
T2 = state(:, 4) ;                  % Capacitance layer temperature
V_tank = state(:, 5) ;              % Volume of fluid inside the tank

T1 = zeros(1, length(time)) ;
T3 = zeros(1, length(time)) ;
P1 = zeros(1, length(time)) ;
P2 = zeros(1, length(time)) ;
P3 = zeros(1, length(time)) ;
P4 = zeros(1, length(time)) ;
P5 = zeros(1, length(time)) ;
P6 = zeros(1, length(time)) ;
P7 = zeros(1, length(time)) ;
P8 = zeros(1, length(time)) ;
P9 = zeros(1, length(time)) ;
Q1 = zeros(1, length(time)) ;
Q2 = zeros(1, length(time)) ;
Q3 = zeros(1, length(time)) ;
Q4 = zeros(1, length(time)) ;
Q5 = zeros(1, length(time)) ;
Q6 = zeros(1, length(time)) ;
Q7 = zeros(1, length(time)) ;
Q8 = zeros(1, length(time)) ;
Q9 = zeros(1, length(time)) ;

for i = 1 : length(time)
    [dstate, output] = fluid_mech_dynamics(time(i), state(i, :), data, T) ;
    T1(i) = output.T1 ;
    T3(i) = output.T3 ;
    P1(i) = output.P1 ;
    P2(i) = output.P2 ;
    P3(i) = output.P3 ;
    P4(i) = output.P4 ;
    P5(i) = output.P5 ;
    P6(i) = output.P6 ;
    P7(i) = output.P7 ;
    P8(i) = output.P8 ;
    P9(i) = output.P9 ;
    Q1(i) = output.Q1 ;
    Q2(i) = output.Q2 ;
    Q3(i) = output.Q3 ;
    Q4(i) = output.Q4 ;
    Q5(i) = output.Q5 ;
    Q6(i) = output.Q6 ;
    Q7(i) = output.Q7 ;
    Q8(i) = output.Q8 ;
    Q9(i) = output.Q9 ;
end

% Plots
% Temperature
figure()
plot(time, T(time))
hold on
plot(time, T1)
plot(time, T2)
plot(time, T3)
plot(time, Tf)
xlabel('t [s]')
ylabel('Temperature [K]')
legend('$T_{ext}$','$T_1$','$T_2$','$T_3$','$T_{fluid}$')
grid minor

% Fluid temperature
figure()
plot(time, Tf)
xlabel('t [s]')
ylabel('Fluid Temperature [K]')
grid minor

% Pressure
figure()
plot(time, P1, time, P2, time, P3, time, P4, time, P5, time, P6, time, P7)
hold on
plot(time,P8, '--')
plot(time,P9, '--')
xlabel('t [s]')
ylabel('Pressure [Pa]')
legend('$P_1$','$P_2$','$P_3$','$P_4$','$P_5$','$P_6$','$P_7$','$P_8$','$P_9$')
grid minor

% Volume flow rate
figure()
plot(time, Q1, time, Q2, time, Q3, time, Q4, time, Q5, time, Q6, time, Q7)
hold on
plot(time,Q8, '--')
plot(time,Q9, '--')
xlabel('t [s]')
ylabel('Volume flow rate $[\frac{m^3}{s}]$')
legend('$Q_1$','$Q_2$','$Q_3$','$Q_4$','$Q_5$','$Q_6$','$Q_7$','$Q_8$','$Q_9$')
grid minor

% Pilot piston position
figure()
plot(time,x_k)
xlabel('t [s]')
ylabel('Pilot Piston Position [m]')
grid minor

% Pilot piston velocity
figure()
plot(time, v_k)
xlabel('t [s]')
ylabel('Pilot Piston Velocity [m/s]')
grid minor

% Tank Volume
figure()
plot(time,V_tank)
xlabel('t [s]')
ylabel('$V_{tank} \ [m^3]$')
grid minor

% 5.5
% A way to modify the system in order to attain a fluid temperature as
% close as possible to 293.15 K would be to add a Cooler between the
% distributor and the filter. 

data.K_cool = 100 ;             % Proportion between the heat subtracted by
                                % the cooler and the difference between the
                                % temperature of the fluid and the
                                % reference temperature (293.15 K)
state0_cool = [Tf_0; Ti_ex] ;

[time_cool, state_cool] = ode15s(@(t, state) cooled_fluid_mech_dynamics(t, ...
                                                           state, data, T), ...
                                                           [t0 tf], state0_cool, ...
                                                           options) ;

Tf_cool = state_cool(:, 1) ;

% Cooled Fluid Temperature
figure()
plot(time_cool, Tf_cool)
xlabel('t [s]')
ylabel('Fluid Temperature with Cooler [K]')
grid minor

%% Functions

% Ex. 1.1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function of the dynamic problem. Fed to the 'ode' solver.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% t = time (~ in the function, needed for 'ode' solver)
% s = Vector of the angular positions and velocities (State vector)
% J = Vector of the moments of inertia
% k = Shaft stiffness
% b = Viscous friction coefficient
% T = External torque
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% ds = Vector containing the angular velocities and accelerations of 
%      the two disks (Derivative of the state vector)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function ds = disk_dynamics(~, s, J, k, b, T)

ds = [s(3); s(4); k*(s(2) - s(1))/J(1); (-k*(s(2) - s(1)) - sign(s(4))*b*(s(4))^2 + T)/J(2)] ;

end

% Ex. 1.2
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function to fed to the 'fmincon' optimizer. This objective function
% evaluates the error between the sampled values and the numerical ones of
% the angular accelerations of the two disks. The optimizer then minimizes
% the error with different values of k and b, finding their optimal ones.
% It has to be noted that in 'samples' the first values are excluded from
% the computation, being that the first value of 'Accelerom_2' is an
% outlier.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% x = Vector containing the variables to optimize, k and b
% J = Vector of the moments of inertia
% T = External torque
% t_vec = Vector of the time
% s_0 = Initial state vector
% samples = Vector of the angular accelerations samples retrieved at 100 Hz
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% error = Difference between the numerical values of the angular
%         accelerations and the respective sample
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function error = disk_dynamics_opt(x, J, T, t_vec, s_0, samples)

k = x(1) ;
b = x(2) ;

options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13) ;
[~, state] = ode45(@(t, s) disk_dynamics(t, s, J, k, b, T), t_vec, s_0, options);

ddth_1 =   k * (state(2 : end, 2) - state(2 : end, 1)) / J(1) ;
ddth_2 = (-k * (state(2 : end, 2) - state(2 : end, 1)) - sign(state(2 : end, 4)) .* b .* ...
         (state(2 : end, 4)) .^2  + T) / J(2) ;

error = sum([sum(abs(ddth_1 - samples(2 : end, 1))), ...
             sum(abs(ddth_2 - samples(2 : end, 2))) ]) ;

end

% Ex. 2.1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function of the circuit dynamic problem. Fed to the 'ode' solver.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% t = Time (~ in the function, needed for 'ode' solver)
% s = State vector containing the capacitor voltage and its derivative 
%     with respect to time
% R1 = Resistance
% R2 = Current-varying resistance
% C = Capacitance
% L = Inductance
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% ds = Vector containing the derivative of the state vector
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function ds = circuit_dynamics(~, s, R1, R2, C, L)

ds = [   s(2);
      ( (R2*R1/L).*(C.*s(2)).^2 + s(2) + R1/L .* s(1) ) / (-R1*C - 2*R2*C^2.*s(2))] ;

end

% Ex. 2.2
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function of the powered circuit dynamic problem. Fed to the 'ode' solver.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% t = Time (~ in the function, needed for 'ode' solver)
% s = State vector containing the capacitor voltage and its derivative 
%     with respect to time
% R1 = Resistance
% R2 = Current-varying resistance
% C = Capacitance
% L = Inductance
% v = Waveform of the voltage generator
% dv = Derivative of the voltage generator waveform
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% ds = Vector containing the derivative of the state vector
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function ds = powered_circuit_dynamics(~, s, R1, R2, C, L, v, dv)

ds = [ s(2);
      (dv - s(2) + R1/L .* (v - s(1) - C^2*R2 .* s(2).^2) ) ./ (R1*C + 2*C^2*R2*s(2))] ;

end

% Ex. 3.3
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function of the nozzle dynamic problem with one-node lumped approach. 
% Fed to the 'ode' solver.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% t = Time (~ in the function, needed for 'ode' solver)
% T = State vector containing the temperature of layer 2 and the
%     temperature of layer 4, both capacitive layers
% Ti = Inner Temperature function
% To = Outer Temperature
% Ri = Thermal resistance of layer i
% Ci = Thermal capacitance of layer i
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% ds = Vector containing the derivative of the state vector
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function ds = nozzle_dynamics_one_node(t, T, Ti, To, R1, R2, R3, R4, R5, C2, C4)

ds = [((Ti(t) - T(1))/(R1 + R2/2) - (T(1) - T(2))/(R2/2 + R3 + R4/2))/C2 ;
      ((T(1) - T(2))/(R2/2 + R3 + R4/2)- (T(2) - To)/(R4/2 + R5))/C4] ;

end

% Ex. 3.4
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function of the nozzle dynamic problem with two-nodes lumped approach. 
% Fed to the 'ode' solver.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% t = Time (~ in the function, needed for 'ode' solver)
% T = State vector containing the temperatures of layer 2 and the
%     temperature of layer 4, both capacitive layers
% Ti = Inner Temperature function
% To = Outer Temperature function
% Ri = Thermal resistance of layer i
% Ci = Thermal capacitance of layer i
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% ds = Vector containing the derivative of the state vector
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function ds = nozzle_dynamics_two_nodes(t, T, Ti, To, R1, R2, R3, R4, R5, C2, C4)

ds = [((Ti(t) - T(1)) / (R1 + R2/4) - (T(1) - T(2)) / (R2/2)) / (C2/2);
      ((T(1) - T(2)) / (R2/2) - (T(2) - T(3)) / (R2/4 + R3 + R4/4)) / (C2/2) ;
      ((T(2) - T(3)) / (R2/4 + R3 + R4/4) - (T(3) - T(4)) / (R4/2)) / (C4/2) ;
      ((T(3) - T(4)) / (R4/2) - (T(4) - To) / (R4/4 + R5)) / (C4/2)] ;

end

% Ex. 4.4
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function of the generator voltage.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% t = Time
% V0 = Initial value of the voltage
% beta = Propagation constant
% om = Voltage frequency
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% Vg = Generator voltage at time t
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function Vg = generator_voltage(t, V0, beta, om)   

Vg = V0*cos(om.*t) .* exp(-beta.*t) ;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function of the electro-mechanical dynamic problem. To fed to the 'ode'
% solver.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% t = Time
% s = State vector. It contains: current passing through the circuit,
%                                angular position of the first disk, 
%                                angular position of the second disk,
%                                angular velocity of the first disk,
%                                angular velocity of the second disk
% beta = Propagation constant
% J1 = Inertia moment of first disk
% J2 = Inertia moment of second disk
% k = Spring stiffness constant
% Km = Motor constant
% R = Resistance
% L = Inductance
% V0 = Initial value of the voltage
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% ds = Vector containing the derivative of the state vector
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function ds = electro_mech_dynamics(t, s, b, beta, J1, J2, k, Km, om, R, L, V0)

ds=[ generator_voltage(t, V0, beta, om)/L - (R/L)*s(1) - (Km/L)*s(4)
     s(4)
     s(5)
     (Km/J1)*s(1) - (k/J1)*s(2) + (k/J1)*s(3) - (b/J1)*s(4) + (b/J1)*s(5)
     (k/J2)*s(2) - (k/J2)*s(3) + (b/J2)*s(4) - (b/J2)*s(5) ];

end

% Ex. 4.5
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function to fed to the 'fmincon' optimizer. This objective function
% evaluates the error between the profile values and the numerical ones of
% the angular acceleration of the second disk. The optimizer then minimizes
% the error with different values of R and Km, finding their optimal ones.
% It has to be noted that the tolerance has been chosen in order to
% optimize the computational time without increasing the error too much. In
% fact, the latter remains in the order of 1e-8, whilst the former passes 
% from more than 20 seconds to about 2-3 seconds.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% x = Vector containing the variables to optimize, R and Km
% b = Damping coefficient
% beta = Propagation constant
% J1 = Inertia moment of first disk
% J2 = Inertia moment of second disk
% k = Spring stiffness constant
% om = Voltage frequency
% L = Inductance
% V0 = Initial value of the voltage
% t_vec = Vector of the time
% s_0 = Initial state vector
% Profile = Vector of the angular accelerations samples retrieved at 10 Hz
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% error = Difference between the numerical values of the angular
%         accelerations and the respective sample
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function error = electro_mech_dynamics_opt(x, b, beta, J1, J2, k, om, L, V0, t_vec, s0, Profile)

    R  = x(1) ;
    Km = x(2) ;

    options = odeset('RelTol', 1e-9,'AbsTol', 1e-8) ;
    [~, state] = ode15s(@(t,s) electro_mech_dynamics(t, s, b, beta, J1, J2, ...
                                                     k, Km, om, R, L, V0), ...
                                                     t_vec , s0,options) ;
    error = sum(abs(state(:, 5) - Profile(:, 2))) ;

end 

% Ex. 5.4
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function of the fluid-mechanical system dynamics.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% t = Time
% state = State vector. It includes: position of the pump pilot piston, 
%                                    velocity of the pump pilot piston, 
%                                    fluid temperature, 
%                                    capacitance layer temperature, 
%                                    volume of fluid inside the tank
% data = Struct containing all the physical and geometrical parameters
%        characterizing the system
% T = Temperature profile of the system to be cooled down
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% ds = Vector of the state derivatives
% output = Struct containing the time evolutions of the temperatures and
%          pressures of every line, as well as the tank volume evolution.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ds, output] = fluid_mech_dynamics(t, state, data, T)

x_k = state(1) ;
v_k = state(2) ;
Tf = state(3) ;
T2 = state(4) ;
V_tank = state(5) ;

% Heat exchanger
R1 = data.R1 ;
R2 = data.R2 ;
R3 = data.R3 ;
Rconv = data.Rconv ;
L_e = data.L_e ;
D_e = data.D_e ;
A_e = data.A_e ;
rho = data.rho ;
c_w = data.c_w ;
l_2 = data.l_2 ;
rho_2 = data.rho_2 ;
cp_2 = data.cp_2 ;

T1 = (1/(R1/2+R2/2) + 2/R1)^(-1) * (2/R1*T(t) + 1/(R1/2+R2/2)*T2) ;
T3 = (1/(R3/2 + Rconv) + 1/(R2/2 + R3/2))^(-1) * (1/(R2/2 + R3/2) * T2 + 1/(R3/2 + Rconv) * Tf) ;
dTf = 1/(L_e*pi*D_e^2/4*rho*c_w) * 1/(R3/2+Rconv) * (T3-Tf) ;
dT2 = 1/(A_e*l_2*rho_2*cp_2) * (1/(R1/2+R2/2) * (T1-T2) - 1/(R2/2+R3/2) * (T2-T3)) ;

% Pump 
n = data.n ;
N_p = data.N_p ;
A_p = pi*data.D_p^2/4;                  % Cross sectional area of the piston [m^2] ;
ps = data.ps ;
eta = data.eta ;                        % Pump volumetric efficency [-]

Q1 = n*N_p*A_p*ps(x_k) ;
Q2 = Q1*eta ;
[Q3, Q4, Q5, Q6] = deal(Q2) ;
Q7 = Q6*(1 - data.k_l) ;
[Q8, Q9] = deal(Q7) ;

% Tank
dV_tank = -Q1 + Q9 ;
S = pi*data.D_l^2/4 ;
Pt = data.Pt ;
D_l = data.D_l ; 
f_T1 = data.f_T1 ;
l_T1 = data.l_T1 ;
f_9T = data.f_9T ;
l_9T = data.l_9T ;
f_78 = data.f_78 ;
l_78 = data.l_78 ;
f_56 = data.f_56 ;
l_56 = data.l_56 ;
f_34 = data.f_34 ;
l_34 = data.l_34 ;

% Line T-1
P1 = Pt - f_T1*l_T1/D_l*0.5*rho*Q1/S*abs(Q1/S) ;

% Line 9-T
P9 = Pt + f_9T*l_9T/D_l*0.5*rho*Q9/S*abs(Q9/S) ;

% Heat exchager
dQ = (T3 - Tf) / (R3/2 + Rconv) ;
P8 = P9 * exp(-dQ / data.chi) ;

% Line 7-8
P7 = P8 + f_78 * l_78 / D_l * 0.5 * rho * Q7/S * abs(Q7/S) ;

% Filter
P6 = P7 + 0.5 * data.k_f * rho * Q6/S * abs(Q6/S) ;

% Line 5-6
P5 = P6 + f_56 * l_56 / D_l * 0.5 * rho * Q5 / S * abs(Q5/S) ;

% Distributor
r_o = data.d_o/2 ; 

if t < 2
    alpha = pi + pi/2*t ;
else 
    alpha = 2 * pi ;
end
Ad = r_o^2/2 * (alpha - sin(alpha)) ;
P4 = P5 + 0.5 * data.k_d * rho * Q4 / Ad * abs(Q4/Ad) ;

% Line 3-4
P3 = P4 + f_34 * l_34 / D_l * 0.5 * rho * Q3/S * abs(Q3/S) ;

% Check valve
P2 = P3 + 0.5 * data.k_cv * rho * Q2 / S * abs(Q2/S) ;

% Pump
Pk = P2 - 0.5 * data.k_p * rho * v_k * abs(v_k) * (data.A_pp/data.a_pp)^2 ;
dx_k = v_k ;
dv_k = 1/data.m_k * (Pk * data.A_pp - data.F0 - data.k_k * x_k - data.r_k * v_k) ;

output.T1 = T1;
output.T3 = T3;
output.P1 = P1;
output.P2 = P2;
output.P3 = P3;
output.P4 = P4;
output.P5 = P5;
output.P6 = P6;
output.P7 = P7;
output.P8 = P8;
output.P9 = P9;
output.Q1 = Q1;
output.Q2 = Q2;
output.Q3 = Q3;
output.Q4 = Q4;
output.Q5 = Q5;
output.Q6 = Q6;
output.Q7 = Q7;
output.Q8 = Q8;
output.Q9 = Q9;
output.V_tank = V_tank ;

ds = [dx_k; dv_k; dTf; dT2; dV_tank] ;

end

% Ex. 5.5
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function of the fluid-mechanical system dynamics with a cooler.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INPUT:
% t = Time
% state = State vector. It includes: Fluid temperature,
%                                    Temperature of layer 2
% data = Struct containing all the physical and geometrical parameters
%        characterizing the system
% T = Temperature profile of the system to be cooled down
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT:
% ds = Vector of the state derivatives
% output = Struct containing the time evolutions of the temperatures and
%          pressures of every line, as well as the tank volume evolution.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function dT = cooled_fluid_mech_dynamics(t, state, data, T)

Tf = state(1) ;
T2 = state(2) ;

% Heat exchanger
R1 = data.R1 ;
R2 = data.R2 ;
R3 = data.R3 ;
Rconv = data.Rconv ;
L_e = data.L_e ;
D_e = data.D_e ;
A_e = data.A_e ;
rho = data.rho ;
c_w = data.c_w ;
l_2 = data.l_2 ;
rho_2 = data.rho_2 ;
cp_2 = data.cp_2 ;

% Cooler
Q_cool = data.K_cool * (Tf - 293.15) ;

T1 = (1/(R1/2+R2/2) + 2/R1)^(-1) * (2/R1*T(t) + 1/(R1/2+R2/2)*T2) ;
T3 = (1/(R3/2 + Rconv) + 1/(R2/2 + R3/2))^(-1) * (1/(R2/2 + R3/2) * T2 + 1/(R3/2 + Rconv) * Tf) ;
dTf = 1/(L_e*pi*D_e^2/4*rho*c_w) * (1/(R3/2+Rconv) * (T3-Tf) - Q_cool) ;
dT2 = 1/(A_e*l_2*rho_2*cp_2) * (1/(R1/2+R2/2) * (T1-T2) - 1/(R2/2+R3/2) * (T2-T3)) ;

dT = [dTf; dT2] ;

end

function p = data_file(name)
% Full path of a course-provided input file stored in the data/ folder
% next to this script.
here = fileparts(mfilename('fullpath')) ;
if isempty(here)
    here = pwd ;
end
p = fullfile(here, 'data', name) ;
if ~isfile(p)
    error('MSAS:missingData', ['Input file not found: %s\n', ...
          'See data/README.md for where to place it.'], p) ;
end
end
