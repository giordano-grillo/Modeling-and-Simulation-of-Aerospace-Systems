% Modeling and Simulation of Aerospace Systems (2022/2023)
% Assignment #1 - Numerical methods for nonlinear equations and ODEs
% Author: Giordano Grillo
%
% Run the whole script, or one "%% Ex" section at a time. Each section
% clears the workspace and draws its own figures. Integrators and helper
% functions are defined as local functions at the end of the file.
% Requires: MATLAB R2018b or later (local functions in scripts, xline/yline).

%% Ex 1
clearvars; close all; clc; format long;

f = @(x) sin(x) + x - 1 ;
x = linspace(-1, 5, 100) ;
figure(1)
plot(x, f(x), 'LineWidth', 1)
hold on
plot(0, 0, 'ok', 'MarkerSize', 5)
plot(1, 0, 'ok', 'MarkerSize', 5)
plot(0, -1, '.r', 'MarkerSize', 15)
plot(1, 0.841470984807897, '.b', 'MarkerSize', 15)
xlabel('$x$', 'Interpreter', 'Latex')
ylabel('$f(x)$', 'Interpreter', 'Latex')
grid on

% From the plot it is easily seen how by choosing a = 0 and b = 1 the 
% requested f(a)f(b) < 0 is attained.

a = 0 ;
b = 1 ;

figure(1)
line([0, 0], [0, f(a)],'LineStyle','--','Color','k', 'LineWidth', 1)
line([1, 1], [f(b), 0],'LineStyle','--','Color','k', 'LineWidth', 1)
xline(0, 'k')
yline(0, 'k')
legend('$\sin x + x - 1$','$a = 0$', '$b = 1$', '$f(a)$', '$f(b)$', 'Interpreter', 'Latex', 'Location', 'Best')

% 1.1 Bisection Method
% We impose the tolerance so to have 8-digit accuracy, and give the
% estimation error an initial value higher than the tolerance to start the
% iterations. Then f(a) is firstly evaluated. A counter is introduced to
% take into account the number of function evaluations taking place during
% the execution of the code. It starts from 1, as f(a) needs to be
% evaluated. It is then incremented each time f(x_star) has to be
% evaluated, as well as when a changes due to the bisection method, which
% yields another evaluation of f(a). The evaluation of f(b) does not happen
% thanks to the structure of the if function, which takes into account the
% increasing monotonic behaviour of f.

iterations = 10 ; % Variable introduced to run the code multiple times so 
                  % to have an average value of the time spent by the
                  % method to converge.

t_bis = zeros(1, iterations) ;

for i = 1 : iterations

    a = 0 ;
    b = 1 ;
    toll = 1e-9 ;
    err_bis = toll + 1 ;
    x_star_bis_old = a ;
    tic
    fa = f(a) ;
    fb = f(b) ;
    fcn_eval_bis = 2 ;

    while (err_bis > toll && fa * fb < 0)
        
        x_star_bis_new = (a + b) / 2 ;
        fc = f(x_star_bis_new) ;
        fcn_eval_bis = fcn_eval_bis + 1 ;

        if fc < 0
           a = x_star_bis_new ;
           fa = fc ;
        else
           b = x_star_bis_new ;
           fb = fc ;
        end

        err_bis = abs(x_star_bis_new - x_star_bis_old) ;
        x_star_bis_old = x_star_bis_new ;

    end

    t_bis(i) = toc ;

end

t_bis_avg = mean(t_bis) ;

% 1.2 Secant Method
% Again, the initial values of the interval boundaries are 0 and 1. The
% function evaluations counter starts from 2, as the extreme values have to
% be computed for the first time. Then, each time a new extreme is found,
% another function evaluation needs to be accounted for.

t_sec = zeros(1, iterations) ;

for i = 1 : iterations

    x0_sec = 0 ;
    x1_sec = 1 ;
    toll = 1e-9 ;
    err_sec = toll + 1 ;
    x_star_sec_old = x1_sec ;

    tic
    f0_sec = f(x0_sec) ;
    f1_sec = f(x1_sec) ;
    fcn_eval_sec = 2 ;

    while err_sec > toll

          x_star_sec_new = x1_sec - (x1_sec - x0_sec) / (f1_sec - f0_sec) * f1_sec ;
          x0_sec = x1_sec ;
          x1_sec = x_star_sec_new ;
          f0_sec = f1_sec ;
          f1_sec = f(x_star_sec_new) ;
          fcn_eval_sec = fcn_eval_sec + 1 ;
          err_sec = abs(x_star_sec_new - x_star_sec_old) ;
          x_star_sec_old = x_star_sec_new ;

    end

    t_sec(i) = toc ;

end

t_sec_avg = mean(t_sec) ;

% 1.3 Regula Falsi Method
% The initial values of the interval are 0 and 1. The function evaluation
% counter this time starts from 3, as the interval extremes and the first
% point need to be computed. It is then incremented each time an extreme of
% the interval considered is updated.

t_rf = zeros(1, iterations) ;

for i = 1 : iterations

    x0_rf = 0 ;
    x1_rf = 1 ;
    x_star_rf_old = x1_rf ;
    toll = 1e-9 ;
    err_rf = toll + 1 ;

    tic
    f0_rf = f(x0_rf) ;
    f1_rf = f(x1_rf) ;

    fcn_eval_rf = 2 ;

    while err_rf > toll

        x_star_rf_new = x1_rf - (x1_rf - x0_rf) / (f1_rf - f0_rf) * f1_rf ;
        f_star_rf = f(x_star_rf_new) ;
        fcn_eval_rf = fcn_eval_rf + 1 ;

        if (f0_rf * f_star_rf > 0)
            x0_rf = x_star_rf_new ;
            f0_rf = f_star_rf ;
        else
            x1_rf = x_star_rf_new ;
            f1_rf = f_star_rf ;
        end

        err_rf = abs(x_star_rf_new - x_star_rf_old) ;
        x_star_rf_old = x_star_rf_new ;
    
    end
    
    t_rf(i) = toc ;

end

t_rf_avg = mean(t_rf) ;

% Final comments
% As seen, the function evaluation counters of the Secant Method and the
% Regula Falsi Method are similar to each other, as the time spent to run
% each of them is.
% As expected, the Bisection Method is the slowest one, being that it does 
% about three times the function evaluations.

%% Ex 2
clearvars; %close all; clc; format long;

f = @(x1, x2) [x1^2 + x2 - 5; x2^2 - x1] ;
x = [linspace(-10, 10, 100); linspace(-10, 10, 100)] ;
[X1_rf, X2_rf] = meshgrid(x(1, :), x(2, :)) ;

F1_rf = X1_rf.^2 + X2_rf - 5 ;
F2_rf = X2_rf.^2 - X1_rf ;

% 2.1 Analytical solution.
dfdx = @(x1, x2) [2*x1 ,   1  ;
                   -1   , 2*x2] ;
toll = 1e-9 ;

% Cycle to find the first zero analytically. The starting conditions 
% choices depend on the plot.
x_guess_1 = [2 ; 2] ;
fcn_eval_an_1 = 0 ;
err_an_1 = 1 ;      % Error in x1 of the first solution, analytically evaluated.
x_old_an_1 = x_guess_1 ;
it_an_1 = 0 ;

while err_an_1 > toll

    x_new_an_1 = x_old_an_1 - dfdx(x_old_an_1(1), x_old_an_1(2)) \ ...
                                 f(x_old_an_1(1), x_old_an_1(2)) ;
    fcn_eval_an_1 = fcn_eval_an_1 + 4 ;
    err_an_1 = norm(x_new_an_1 - x_old_an_1) ;    % Error between two consecutive iterations.
    x_old_an_1 = x_new_an_1 ;
    it_an_1 = it_an_1 + 1 ;

end

F_sol_an_1 = f(x_new_an_1(1), x_new_an_1(2)) ;
F_guess_1 = f(x_old_an_1(1), x_old_an_1(2)) ;

% Cycle to find the second zero analytically.
x_guess_2 = [2 ; -2] ;
x_old_an_2 = x_guess_2 ;
fcn_eval_an_2 = 0 ;
err_an_2 = 1 ;      % Error in x1 of the second solution, analytically evaluated.
it_an_2 = 0 ;

while err_an_2 > toll

    x_new_an_2 = x_old_an_2 - dfdx(x_old_an_2(1), x_old_an_2(2)) \ ...
                                 f(x_old_an_2(1), x_old_an_2(2)) ;
    fcn_eval_an_2 = fcn_eval_an_2 + 4 ;
    err_an_2 = norm(x_new_an_2 - x_old_an_2) ;    % Error between two consecutive iterations.
    x_old_an_2 = x_new_an_2 ;
    it_an_2 = it_an_2 + 1;

end

F_sol_an_2 = f(x_new_an_2(1), x_new_an_2(2)) ;
F_guess_2 = f(x_old_an_2(1), x_old_an_2(2)) ;


figure(1)
surf(X1_rf, X2_rf, F1_rf, 'FaceColor', '[0, 0.4470, 0.7410]', 'FaceAlpha', 0.4, 'EdgeColor', 'None')
hold on
grid minor
surf(X1_rf, X2_rf, F2_rf, 'FaceColor', '[0 0.5 0]', 'FaceAlpha', 0.4, 'EdgeColor', 'None')
surf(X1_rf, X2_rf, zeros(size(X1_rf)), 'FaceColor', '[0.25 0.25 0.25]', 'FaceAlpha', 0.3, 'EdgeColor', 'None')
scatter3(x_new_an_1(1), x_new_an_1(2), F_sol_an_1(1), 'r', 'filled', 'o')
scatter3(x_new_an_2(1), x_new_an_2(2), F_sol_an_2(2), 'b', 'filled', 'o')
scatter(x_guess_1(1), x_guess_1(2), 'r', 'filled', 'd')
scatter(x_guess_2(1), x_guess_2(2), 'b', 'filled', 'd')
xlabel('$x_1$', 'Interpreter', 'Latex')
ylabel('$x_2$', 'Interpreter', 'Latex')
zlabel('$\textbf{f}(x_1, x_2)$', 'Interpreter', 'Latex')
legend('$f_1 = x_1^2 + x_2 - 5$', '$f_2 = x_2^2 - x_1$', '$\textbf{f} = [0, 0]^\top$', 'First Solution', ...
       'Second Solution', '$\textbf{x}_{guess}^{(1)}$', '$\textbf{x}_{guess}^{(2)}$', 'Location', 'Best', 'Interpreter', 'Latex')



% 2.2 Finite Differences

% Explicit components of the F vector.
f1_fd = @(x1, x2) x1^2 + x2 - 5 ;
f2_fd = @(x1, x2) x2^2 - x1 ;

epsilon = 'progressive' ;      % Determines how the value epsilon is used in the Method. 
                               % 'constant' fixes epsilon, whilst
                               % 'progressive' evaluates its value at each
                               % iteration.

% Cycle to find the first zero with centred finite differences.
x_old_fd_1 = x_guess_1 ;

switch epsilon

    case 'constant'

        eps1 = 1e-9 ;       % Value to assign to epsilon
        eps2 = 1e-9 ;

        dfdx = @(x1, x2, eps1, eps2) [(f1_fd(x1 + eps1, x2) - f1_fd(x1 - eps1, x2)) / (2 * eps1) , ...
                                      (f1_fd(x1, x2 + eps2) - f1_fd(x1, x2 - eps2)) / (2 * eps2) ; ...
                                      (f2_fd(x1 + eps1, x2) - f2_fd(x1 - eps1, x2)) / (2 * eps1) , ...
                                      (f2_fd(x1, x2 + eps2) - f2_fd(x1, x2 - eps2)) / (2 * eps2) ] ;

        toll = 1e-9 ;

        err_fd_1 = 1 ;      % Error of the first solution, evaluated with centred finite differences.

        fcn_eval_fd_1 = 0 ;

        it_fd_1 = 0 ;

        while err_fd_1 > toll

            x_new_fd_1 = x_old_fd_1 - dfdx(x_old_fd_1(1), x_old_fd_1(2), eps1, eps2)\f(x_old_fd_1(1), x_old_fd_1(2)) ;
            fcn_eval_fd_1 = fcn_eval_fd_1 + 10 ;
            err_fd_1 = norm(x_new_fd_1 - x_old_fd_1) ;    % Error between two consecutive iterations.
            x_old_fd_1 = x_new_fd_1 ;
            it_fd_1 = it_fd_1 + 1;

        end

    case 'progressive'

        eps1 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_1(1))) ;
        eps2 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_1(2))) ;

        dfdx = @(x1, x2, eps1, eps2) [(f1_fd(x1 + eps1, x2) - f1_fd(x1 - eps1, x2)) / (2 * eps1) , ...
                                      (f1_fd(x1, x2 + eps2) - f1_fd(x1, x2 - eps2)) / (2 * eps2) ; ...
                                      (f2_fd(x1 + eps1, x2) - f2_fd(x1 - eps1, x2)) / (2 * eps1) , ...
                                      (f2_fd(x1, x2 + eps2) - f2_fd(x1, x2 - eps2)) / (2 * eps2) ] ;

        toll = 1e-9 ;

        err_fd_1 = 1 ;      % Error of the first solution, evaluated with centred finite differences.

        fcn_eval_fd_1 = 0 ;

        it_fd_1 = 0 ;

        while err_fd_1 > toll

            x_new_fd_1 = x_old_fd_1 - dfdx(x_old_fd_1(1), x_old_fd_1(2), eps1, eps2)\f(x_old_fd_1(1), x_old_fd_1(2)) ;
            fcn_eval_fd_1 = fcn_eval_fd_1 + 10 ;
            err_fd_1 = norm(x_new_fd_1 - x_old_fd_1) ;    % Error between two consecutive iterations.
            x_old_fd_1 = x_new_fd_1 ;
            eps1 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_1(1))) ;
            eps2 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_1(2))) ;
            it_fd_1 = it_fd_1 + 1;

        end

end

F_sol_fd_1 = f(x_new_fd_1(1), x_new_fd_1(2)) ;

% Cycle to find the second zero with centred finite differences.
x_old_fd_2 = x_guess_2 ;

switch epsilon

    case 'constant'

        eps1 = 1e-9 ;
        eps2 = 1e-9 ;

        dfdx = @(x1, x2, eps1, eps2) [(f1_fd(x1 + eps1, x2) - f1_fd(x1 - eps1, x2)) / (2 * eps1) , ...
                                      (f1_fd(x1, x2 + eps2) - f1_fd(x1, x2 - eps2)) / (2 * eps2) ; ...
                                      (f2_fd(x1 + eps1, x2) - f2_fd(x1 - eps1, x2)) / (2 * eps1) , ...
                                      (f2_fd(x1, x2 + eps2) - f2_fd(x1, x2 - eps2)) / (2 * eps2) ] ;

        toll = 1e-9 ;

        err_fd_2 = 1 ;      % Error of the second solution, evaluated with centred finite differences.

        fcn_eval_fd_2 = 0 ;

        it_fd_2 = 0 ;

        while err_fd_2 > toll

            x_new_fd_2 = x_old_fd_2 - dfdx(x_old_fd_2(1), x_old_fd_2(2), eps1, eps2)\f(x_old_fd_2(1), x_old_fd_2(2)) ;
            fcn_eval_fd_2 = fcn_eval_fd_2 + 10 ;
            err_fd_2 = norm(x_new_fd_2 - x_old_fd_2) ;
            x_old_fd_2 = x_new_fd_2 ;
            eps1 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_2(1))) ;
            eps2 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_2(2))) ;
            it_fd_2 = it_fd_2 + 1 ;

        end

    case 'progressive'
        eps1 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_2(1))) ;
        eps2 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_2(2))) ;

        dfdx = @(x1, x2, eps1, eps2) [(f1_fd(x1 + eps1, x2) - f1_fd(x1 - eps1, x2)) / (2 * eps1) , ...
                                      (f1_fd(x1, x2 + eps2) - f1_fd(x1, x2 - eps2)) / (2 * eps2) ; ...
                                      (f2_fd(x1 + eps1, x2) - f2_fd(x1 - eps1, x2)) / (2 * eps1) , ...
                                      (f2_fd(x1, x2 + eps2) - f2_fd(x1, x2 - eps2)) / (2 * eps2) ] ;

        toll = 1e-9 ;

        err_fd_2 = 1 ;      % Error of the second solution, evaluated with centred finite differences.

        fcn_eval_fd_2 = 0 ;

        it_fd_2 = 0 ;

        while err_fd_2 > toll

            x_new_fd_2 = x_old_fd_2 - dfdx(x_old_fd_2(1), x_old_fd_2(2), eps1, eps2)\f(x_old_fd_2(1), x_old_fd_2(2)) ;
            fcn_eval_fd_2 = fcn_eval_fd_2 + 10 ;
            err_fd_2 = norm(x_new_fd_2 - x_old_fd_2) ;
            x_old_fd_2 = x_new_fd_2 ;
            eps1 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_2(1))) ;
            eps2 = max(sqrt(eps), sqrt(eps) * abs(x_old_fd_2(2))) ;
            it_fd_2 = it_fd_2 + 1 ;

        end

end

F_sol_fd_2 = f(x_new_fd_2(1), x_new_fd_2(2)) ;

% Error between the Analytical Newton's Method Solutions and the Centred
% Finite Differences Newton's Method Solutions.
diff_sol_an_1 = F_sol_an_1 ;
diff_sol_an_2 = F_sol_an_2 ;
diff_sol_fd_1 = F_sol_fd_1 ;
diff_sol_fd_2 = F_sol_fd_2 ;

%% Ex 3
clearvars; close all; clc; format long;

f = @(t, x) - ((t ^ 2 - 1) / (t ^ 2 + 1)) * x ;
x_0 = 1 ;
t_max = 2 ;
t = linspace(0, t_max, 100) ;
x_an = @(t) exp(2 * atan(t) - t) ;
figure()
plot (t, x_an(t))
hold on
grid on

% 3.1
% A general-purpose, fixed-step Heun's method is implemented in the
% function Heun.

% 3.2

h = [0.5, 0.2, 0.05, 0.01] ;
l_h = length(h) ;
figure(1)
figure(2)
Markers = {'o' '+' '*' 'none' } ;

iterations = 1000;                   % Variable introduced to take an average of the results of the times.
CPU_t_H = zeros(l_h, iterations) ;   % Vector containing the time spent by the CPU to compute the results at each iteration.
err_H_vec = zeros(l_h, iterations) ; % Vector of the errors due to Heun's Method.

for i = 1 : l_h
    for j = 1 : iterations
        [t_H, x_H, CPU_t_H(i, j)] = Heun(f, t_max, x_0, h(i)) ;
        err_H_vec(i, j) = max(abs(x_H - x_an(t_H))) ;
    end
    err_H = abs(x_H - x_an(t_H)) ;
    figure(1)
    plot (t_H, x_H)
    hold on
    grid on
    figure(2)
    subplot(1, 2, 1)
    semilogy(t_H, err_H, 'Marker', Markers(i))
    grid on
    hold on

end

figure(1)
title  ('Analytical vs Numerical (RK2) Solution')
legend ('Analytical Solution', 'h = 0.5', 'h = 0.2', 'h = 0.05', ...
                               'h = 0.01', 'Location', 'Best')

figure(2)
subplot(1, 2, 1)
title  ('RK2: Integration Error', 'Interpreter', 'Latex')
legend ('$h_1 = 0.5$', '$h_2 = 0.2$', '$h_3 = 0.05$', ...
        '$h_4 = 0.01$', 'Interpreter', 'Latex', 'Location', 'SouthEast')
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('Error', 'Interpreter', 'Latex')

% 3.3
% A general-purpose, fixed-step Runge-Kutta Method of the fourth order is
% implemented in the function RK4. Points 3.1 and 3.2 are repeated with
% said method.

figure(4)
plot (t, x_an(t))
hold on
grid on

CPU_t_RK4 = zeros(l_h, iterations) ;    % Vector containing the time spent by the CPU to compute the results at each iteration.
err_RK4_vec = zeros(l_h, iterations) ;  % Vector of the errors due to RK4 Method.

for i = 1 : l_h
    for j = 1 : iterations
        [t_RK4, x_RK4, CPU_t_RK4(i, j)] = RK4(f, t_max, x_0, h(i)) ;
        err_RK4_vec(i, j) = max(abs(x_RK4 - x_an(t_RK4))) ;
    end
    err_RK4 = abs(x_RK4 - x_an(t_RK4)) ;
    figure(4)
    plot (t_RK4, x_RK4)
    figure(2)
    subplot(1, 2, 2)
    semilogy(t_RK4, err_RK4, 'Marker', Markers(i))
    grid on
    hold on
end

figure(2)
subplot(1, 2, 2)
title  ('RK4: Integration Error', 'Interpreter', 'Latex')
legend ('$h_1 = 0.5$', '$h_2 = 0.2$', '$h_3 = 0.05$', ...
        '$h_4 = 0.01$', 'Interpreter', 'Latex', 'Location', 'SouthEast')
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('Error', 'Interpreter', 'Latex')

% The averages are not considering the first iterations as they are slower
% compared to the others, due to Matlab's initialization.

CPU_h_mean =  [mean(CPU_t_H(1, round(iterations / 2) : end)), ...
               mean(CPU_t_H(2, round(iterations / 2) : end)), ...
               mean(CPU_t_H(3, round(iterations / 2) : end)), ...
               mean(CPU_t_H(4, round(iterations / 2) : end))] ;

CPU_RK4_mean =  [mean(CPU_t_RK4(1, round(iterations / 2) : end)), ...
                 mean(CPU_t_RK4(2, round(iterations / 2) : end)), ...
                 mean(CPU_t_RK4(3, round(iterations / 2) : end)), ...
                 mean(CPU_t_RK4(4, round(iterations / 2) : end))] ;

figure(3)
plot(err_H_vec(1, round(iterations / 2) : end), CPU_t_H(1, round(iterations / 2) : end), ...
     '^', 'MarkerEdgeColor', [0 0.4470 0.7410], 'Markersize', 5)
hold on
plot(err_H_vec(2, round(iterations / 2) : end), CPU_t_H(2, round(iterations / 2) : end), ...
     '^', 'MarkerEdgeColor', [0.8500 0.3250 0.0980], 'Markersize', 5)
plot(err_H_vec(3, round(iterations / 2) : end), CPU_t_H(3, round(iterations / 2) : end), ...
     '^', 'MarkerEdgeColor', [0.4660 0.6740 0.1880], 'Markersize', 5)
plot(err_H_vec(4, round(iterations / 2) : end), CPU_t_H(4, round(iterations / 2) : end), ...
     '^', 'MarkerEdgeColor', [0.6350 0.0780 0.1840], 'Markersize', 5)
plot(0, 0, '^k', 'MarkerSize', 5)
plot(err_RK4_vec(1, round(iterations / 2) : end), CPU_t_RK4(1, round(iterations / 2) : end), ...
     's', 'MarkerEdgeColor', [0 0.4470 0.7410], 'Markersize', 5)
plot(err_RK4_vec(2, round(iterations / 2) : end), CPU_t_RK4(2, round(iterations / 2) : end), ...
     's', 'MarkerEdgeColor', [0.8500 0.3250 0.0980], 'Markersize', 5)
plot(err_RK4_vec(3, round(iterations / 2) : end), CPU_t_RK4(3, round(iterations / 2) : end), ...
     's', 'MarkerEdgeColor', [0.4660 0.6740 0.1880], 'Markersize', 5)
plot(err_RK4_vec(4, round(iterations / 2) : end), CPU_t_RK4(4, round(iterations / 2) : end), ...
     's', 'MarkerEdgeColor', [0.6350 0.0780 0.1840], 'Markersize', 5)
plot(0, 0, 'sk', 'MarkerSize', 5)
set(gca, 'xscale', 'log', 'yscale', 'log')
plot(err_H_vec(1, 1), CPU_h_mean(1), ...
     '.', 'Color', [0 0 0], 'Markersize', 30)
plot(err_H_vec(2, 1), CPU_h_mean(2), ...
     '.', 'Color', [0 0 0], 'Markersize', 30)
plot(err_H_vec(3, 1), CPU_h_mean(3), ...
     '.', 'Color', [0 0 0], 'Markersize', 30)
plot(err_H_vec(4, 1), CPU_h_mean(4), ...
     '.', 'Color', [0 0 0], 'Markersize', 30)
plot(err_RK4_vec(1, 1), CPU_RK4_mean(1), ...
     '.', 'Color', [0 0 0], 'Markersize', 30)
plot(err_RK4_vec(2, 1), CPU_RK4_mean(2), ...
     '.', 'Color', [0 0 0], 'Markersize', 30)
plot(err_RK4_vec(3, 1), CPU_RK4_mean(3), ...
     '.', 'Color', [0 0 0], 'Markersize', 30)
plot(err_RK4_vec(4, 1), CPU_RK4_mean(4), ...
     '.', 'Color', [0 0 0], 'Markersize', 30)
grid on
h1 = plot(nan, nan, 'color', [0 0.4470 0.7410]);
h2 = plot(nan, nan, 'color', [0.8500 0.3250 0.0980]);
h3 = plot(nan, nan, 'color', [0.4660 0.6740 0.1880]);
h4 = plot(nan, nan, 'color', [0.6350 0.0780 0.1840]);
legend ('', '', '', '', 'Heun', ...
        '', '', '', '', 'RK4', ...
        '', '', '', '$t_{CPU}^{mean}$', ...
        '', '', '', '', ...
        '$h_1 = 0.5$', '$h_2 = 0.2$','$h_3 = 0.05$', '$h_4 = 0.01$', ...
        'Interpreter', 'Latex')
xlabel ('Error', 'Interpreter', 'Latex')
ylabel ('$t_{CPU}$', 'Interpreter', 'Latex')

figure(4)
title  ('Analytical vs Numerical (RK4) Solution')
legend ('Analytical Solution', 'h = 0.5', 'h = 0.2', 'h = 0.05', ...
        'h = 0.01', 'Location', 'Best')

%% Ex 4
clearvars; close all; clc; format long;

A = @(a) [ 0,        1    
          -1,   2 * cos(a) ] ;

% 4.1
% Operator F_RK2.

F_RK2 = @(h, a) eye(2) + h * A(a) + h^2 / 2 * (A(a)) ^ 2 ;

% 4.2
a = pi ;

h_RK2 = fzero (@(h) max (abs (eig (F_RK2(h, a)) ) ) - 1, 5) ;

% 4.3
a_vec_RK2 = 0 : 0.015 : pi ;        % Values of alpha
l = length(a_vec_RK2) ;
h_RK2_vec = zeros (1, l) ;          % Solution vector initialization

for i = 1 : l
    
    h_RK2_vec(i) = fzero (@(h) max (abs (eig (F_RK2(h, a_vec_RK2(i))) ) ) - 1, 1.5) ;

end

% Numerical eigenvalues
h_RK2_plus  = h_RK2_vec .* [cos(a_vec_RK2);   sin(a_vec_RK2)] ;
h_RK2_minus = h_RK2_vec .* [cos(a_vec_RK2); - sin(a_vec_RK2)] ;

% 4.4
% Operator F_RK4.

a_vec_RK4 = 0 : 0.001 : pi ;
k = length(a_vec_RK4) ;

F_RK4 = @(h, a) eye(2) + h * A(a)      + 1 / 2  * (h * A(a)) ^ 2 + ...
                1 / 6 * (h * A(a)) ^ 3 + 1 / 24 * (h * A(a)) ^ 4 ;

% h_RK4 = fzero (@(h) max (abs (eig (F_RK4(h, a)) ) ) - 1, 5) ;

h_RK4_vec = zeros (1, k) ;

% This vector is used to find the solutions that are part of the "lobes"
% in the region of the plane where the real part of h * lambda is positive.

h_RK4_vec_lob = zeros (1, k) ;

for i = 1 : k
    
    h_RK4_vec(i) = fzero (@(h) max (abs (eig (F_RK4(h, a_vec_RK4(i))) ) ) - 1, 2.5) ;
    h_RK4_vec_lob(i) = fzero (@(h) max (abs (eig (F_RK4(h, a_vec_RK4(i))) ) ) - 1, 1.35) ;

end

% This check is done to avoid to have the first elements of both vectors
% near zero, so to not plot points from a = 0° to a ~= 85° and to obtain a
% smoother plot.

for i = 1 : (k - 1)
      if h_RK4_vec(i) < 1e-8 && h_RK4_vec(i + 1) > 1e-8
         index_1 = i + 1 ;
      end

       if h_RK4_vec_lob(i) < 1e-8 && h_RK4_vec_lob(i + 1) > 1e-8
          index_2 = i + 1 ;
      end

end

% The vectors are then flipped, so that when plotting them Matlab connects
% correctly the last point of the vector coming from the first guess to the
% first point of the one evaluated starting from the second guess.

a_plot = [fliplr((a_vec_RK4(index_1 : k))) , a_vec_RK4(index_2 : k)] ;
h_plot = [fliplr((h_RK4_vec(index_1 : k))) , h_RK4_vec_lob(index_2 : k)] ;
m = length(a_plot) ;

h_RK4_vec_tot = zeros (4, m) ;

h_RK4_vec_tot(1 : 2, :) = h_plot .* [cos(a_plot);   sin(a_plot)] ;
h_RK4_vec_tot(3 : 4, :) = h_plot .* [cos(a_plot); - sin(a_plot)] ;

figure(1)
plot(h_RK4_vec_tot(1, :), h_RK4_vec_tot(2, :), 'b', ...
     h_RK4_vec_tot(3, :), h_RK4_vec_tot(4, :), 'b', 'LineWidth', 1.5)
hold on
fill(h_RK4_vec_tot(1, :), h_RK4_vec_tot(2, :), 'b', ...
     h_RK4_vec_tot(3, :), h_RK4_vec_tot(4, :), 'b', 'FaceAlpha', 0.2)
plot(h_RK2_plus (1, :), h_RK2_plus (2, :), 'r', ...
     h_RK2_minus(1, :), h_RK2_minus(2, :), 'r', 'LineWidth', 1.5)
hold on
fill(h_RK2_plus (1, :), h_RK2_plus (2, :), 'r', ...
     h_RK2_minus(1, :), h_RK2_minus(2, :), 'r', 'FaceAlpha', 0.3)
grid on
axis([-3 1 -3 3])
xlabel('$\Re(h\lambda)$', 'Interpreter', 'Latex')
ylabel('$\Im(h\lambda)$', 'Interpreter', 'Latex')

% 4.4
% The IVP of exercise 3 is a scalar one, therefore the eigenvalue is
% - (t^2 - 1) / (t^2 + 1). This yields a positive real part for the
% eigenvalue up to when its numerator remains positive. This happens for
% 0 < t < 1. For t = 1 we are on the marginal stability domain. For values
% 1 < t < 2 the method becomes stable.
 
h = [0.5, 0.2, 0.05, 0.01] ;
t_lam = @(t) - (t ^ 2 - 1) / (t ^ 2 + 1) ;
t_plot = [0, 1, 2] ;

figure(1)
plot(real(t_lam(t_plot(1)) .* h), imag(t_lam(t_plot(1)) .* h), '*', ...
     'Color', [0.4660 0.6740 0.1880], 'MarkerSize', 10, 'LineWidth', 1.5)
hold on
plot(real(t_lam(t_plot(2)) .* h), imag(t_lam(t_plot(2)) .* h), '*r', ...
     real(t_lam(t_plot(3)) .* h), imag(t_lam(t_plot(3)) .* h), '*k', ...
     'MarkerSize', 10, 'LineWidth', 1.5)
xline(0, 'k', 'LineWidth', 1)
yline(0, 'k', 'LineWidth', 1)
legend('', '', '', 'RK4 Stability Region', '', ...
       '', '', 'RK2 Stability Region', '$h\lambda \ @ \ t = 0$', ...
       '$h\lambda \ @ \ t = 1$', '$h\lambda \ @ \ t = 2$', ...
       'Interpreter', 'Latex', 'Location', 'NorthWest')
axes('position', [.16 .18 .2 .2])
axis tight
plot(real(t_lam(t_plot(1)) .* h(4)), imag(t_lam(t_plot(1)) .* h(4)), '*', ...
     'Color', [0.4660 0.6740 0.1880], 'MarkerSize', 10, 'LineWidth', 1.5)
hold on
plot(real(t_lam(t_plot(2)) .* h(4)), imag(t_lam(t_plot(2)) .* h(4)), '*r', ...
     real(t_lam(t_plot(3)) .* h(4)), imag(t_lam(t_plot(3)) .* h(4)), '*k', ...
     'MarkerSize', 10, 'LineWidth', 1.5)
xline(0, 'k', 'LineWidth', 1)
yline(0, 'k', 'LineWidth', 1)
grid minor

% It can be clearly seen from the plot that the problem considered in Ex. 3
% is unstable for every h when t < 1. When t = 1, the problem is marginally
% stable for every value of h, whilst for t > 1 the problem enters the
% stability regions of both RK2 and RK4.

%% Ex. 5
clearvars; close all; clc; format long;

x_0 = [1; 1] ;
t_f = 1 ;
A = @(a) [ 0,        1    
          -1,   2 * cos(a) ] ;
x_an = @(t, a) expm(A(a) .* t) * x_0 ;
tol = [1e-3, 1e-4, 1e-5, 1e-6] ;
k = length(tol) ;

% 5.1

a_vec = 0 : 0.01 : 2 * pi ;
l = length(a_vec) ;
h_RK1_vec = zeros (2 * k, l) ;

% Cycle to obtain the result searched for each tolerance with Runge-Kutta
% of the first order.
for i = 1 : l
    h_RK1_vec(1, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 1) - x_an (t_f, a_vec(i)), Inf ) - tol (1) ), 1e-3 ) ;
    h_RK1_vec(3, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 1) - x_an (t_f, a_vec(i)), Inf ) - tol (2) ), 1e-4 ) ;
    h_RK1_vec(5, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 1) - x_an (t_f, a_vec(i)), Inf ) - tol (3) ), 1e-5 ) ;
    h_RK1_vec(7, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 1) - x_an (t_f, a_vec(i)), Inf ) - tol (4) ), 1e-6 ) ;
end

% 5.2

% Vectors containing the eigenvalues h*lambda. Two consecutive rows contain 
% the eigenvalues computed starting from the resulting value of h obtained 
% in the previous cycle with each tolerance threshold.
h_RK1_vec(1 : 2, :)  = h_RK1_vec(1, :) .* [cos(a_vec); sin(a_vec)] ;
h_RK1_vec(3 : 4, :)  = h_RK1_vec(3, :) .* [cos(a_vec); sin(a_vec)] ;
h_RK1_vec(5 : 6, :)  = h_RK1_vec(5, :) .* [cos(a_vec); sin(a_vec)] ;
h_RK1_vec(7 : 8, :)  = h_RK1_vec(7, :) .* [cos(a_vec); sin(a_vec)] ;

figure(1)
plot(h_RK1_vec(1, :), h_RK1_vec(2, :), 'r', ...
     h_RK1_vec(3, :), h_RK1_vec(4, :), 'b', ...
     h_RK1_vec(5, :), h_RK1_vec(6, :), 'c', ...
     h_RK1_vec(7, :), h_RK1_vec(8, :), 'm', ...
     'LineWidth', 1.5)
grid minor
xline(0, 'k', 'LineWidth', 1)
yline(0, 'k', 'LineWidth', 1)
legend('$tol = 10^{-3}$', '$tol = 10^{-4}$', '$tol = 10^{-5}$', '$tol = 10^{-6}$', ...
       'Location', 'Best', 'Interpreter', 'Latex')
xlabel('$\Re(h\lambda)$', 'Interpreter', 'Latex')
ylabel('$\Im(h\lambda)$', 'Interpreter', 'Latex')
title('RK1')
axes('position', [.16 .18 .2 .2])
box on
plot(h_RK1_vec(5, :), h_RK1_vec(6, :), 'c', ...
     h_RK1_vec(7, :), h_RK1_vec(8, :), 'm', ...
     'LineWidth', 1.5)
axis tight
xline(0, 'k', 'LineWidth', 1)
yline(0, 'k', 'LineWidth', 1)
grid minor

% Code to obtain the number of function evaluations needed by RK1 to
% satisfy each tolerance level.
h_RK1_pi = zeros(1, 4) ;

h_RK1_pi(1) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 1) - x_an (t_f, pi), Inf ) - tol (1) ), 1e-3 ) ;
h_RK1_pi(2) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 1) - x_an (t_f, pi), Inf ) - tol (2) ), 1e-4 ) ;
h_RK1_pi(3) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 1) - x_an (t_f, pi), Inf ) - tol (3) ), 1e-5 ) ;
h_RK1_pi(4) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 1) - x_an (t_f, pi), Inf ) - tol (4) ), 1e-6 ) ;

n_RK1_pi = zeros(1, 4) ;
n_RK1_pi (1) = floor(t_f / h_RK1_pi(1)) + 1 ;
n_RK1_pi (2) = floor(t_f / h_RK1_pi(2)) + 1 ;
n_RK1_pi (3) = floor(t_f / h_RK1_pi(3)) + 1 ;
n_RK1_pi (4) = floor(t_f / h_RK1_pi(4)) + 1 ;

figure(4)
loglog(tol, n_RK1_pi, 'LineWidth', 1)
grid on
hold on

% 5.3

% As for RK1, this cycle is to obtain the values of h satisfying each
% tolerance.
h_RK2_vec = zeros (2 * k, l) ;

for i = 1 : l
    h_RK2_vec(1, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 2) - x_an (t_f, a_vec(i)), Inf ) - tol (1) ), 1e-1 ) ;
    h_RK2_vec(3, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 2) - x_an (t_f, a_vec(i)), Inf ) - tol (2) ), 1e-2 ) ;
    h_RK2_vec(5, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 2) - x_an (t_f, a_vec(i)), Inf ) - tol (3) ), 1e-2 ) ;
    h_RK2_vec(7, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 2) - x_an (t_f, a_vec(i)), Inf ) - tol (4) ), 1e-3 ) ;
end

% Vectors of the eigenvalues h*lambda.
h_RK2_vec(1 : 2, :)  = h_RK2_vec(1, :) .* [cos(a_vec); sin(a_vec)] ;
h_RK2_vec(3 : 4, :)  = h_RK2_vec(3, :) .* [cos(a_vec); sin(a_vec)] ;
h_RK2_vec(5 : 6, :)  = h_RK2_vec(5, :) .* [cos(a_vec); sin(a_vec)] ;
h_RK2_vec(7 : 8, :)  = h_RK2_vec(7, :) .* [cos(a_vec); sin(a_vec)] ;

figure(2)
plot(h_RK2_vec(1, :), h_RK2_vec(2, :), 'r', ...
     h_RK2_vec(3, :), h_RK2_vec(4, :), 'b', ...
     h_RK2_vec(5, :), h_RK2_vec(6, :), 'c', ...
     h_RK2_vec(7, :), h_RK2_vec(8, :), 'm', ...
     'LineWidth', 1.5)
grid minor
xline(0, 'k', 'LineWidth', 1)
yline(0, 'k', 'LineWidth', 1)
legend('$tol = 10^{-3}$', '$tol = 10^{-4}$', '$tol = 10^{-5}$', '$tol = 10^{-6}$', ...
       'Location', 'Best', 'Interpreter', 'Latex')
xlabel('$\Re(h\lambda)$', 'Interpreter', 'Latex')
ylabel('$\Im(h\lambda)$', 'Interpreter', 'Latex')
title('RK2')

% Number of function evaluations needed by RK2 to achieve the needed
% tolerance level.
h_RK2_pi = zeros(1, 4) ;

h_RK2_pi(1) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 2) - x_an (t_f, pi), Inf ) - tol (1) ), 1e-1 ) ;
h_RK2_pi(2) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 2) - x_an (t_f, pi), Inf ) - tol (2) ), 1e-2 ) ;
h_RK2_pi(3) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 2) - x_an (t_f, pi), Inf ) - tol (3) ), 1e-2 ) ;
h_RK2_pi(4) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 2) - x_an (t_f, pi), Inf ) - tol (4) ), 1e-3 ) ;

n_RK2_pi = zeros(1, 4) ;
n_RK2_pi (1) = 2 * (floor(t_f / h_RK2_pi(1)) + 1) ;
n_RK2_pi (2) = 2 * (floor(t_f / h_RK2_pi(2)) + 1) ;
n_RK2_pi (3) = 2 * (floor(t_f / h_RK2_pi(3)) + 1) ;
n_RK2_pi (4) = 2 * (floor(t_f / h_RK2_pi(4)) + 1) ;

figure(4)
loglog(tol, n_RK2_pi, 'LineWidth', 1)
grid on

% Cycle to obtain the values of h satisfying each tolerance with the RK4
% method.
h_RK4_vec = zeros (2 * k, l) ;

for i = 1 : l
    h_RK4_vec(1, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 4) - x_an (t_f, a_vec(i)), Inf ) - tol (1) ), 1 ) ;
    h_RK4_vec(3, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 4) - x_an (t_f, a_vec(i)), Inf ) - tol (2) ), 1 ) ;
    h_RK4_vec(5, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 4) - x_an (t_f, a_vec(i)), Inf ) - tol (3) ), 1 ) ;
    h_RK4_vec(7, i) = fzero( @(h) ( norm ( find_x_RK (A(a_vec(i)), h, t_f, x_0, 4) - x_an (t_f, a_vec(i)), Inf ) - tol (4) ), 1e-1 ) ;
end

% Vectors of the eigenvalues h*lambda.
h_RK4_vec(1 : 2, :)  = h_RK4_vec(1, :) .* [cos(a_vec); sin(a_vec)] ;
h_RK4_vec(3 : 4, :)  = h_RK4_vec(3, :) .* [cos(a_vec); sin(a_vec)] ;
h_RK4_vec(5 : 6, :)  = h_RK4_vec(5, :) .* [cos(a_vec); sin(a_vec)] ;
h_RK4_vec(7 : 8, :)  = h_RK4_vec(7, :) .* [cos(a_vec); sin(a_vec)] ;

figure(3)
plot(h_RK4_vec(1, :), h_RK4_vec(2, :), 'r', ...
     h_RK4_vec(3, :), h_RK4_vec(4, :), 'b', ...
     h_RK4_vec(5, :), h_RK4_vec(6, :), 'c', ...
     h_RK4_vec(7, :), h_RK4_vec(8, :), 'm', ...
     'LineWidth', 1.5)
grid minor
xline(0, 'k', 'LineWidth', 1)
yline(0, 'k', 'LineWidth', 1)
legend('$tol = 10^{-3}$', '$tol = 10^{-4}$', '$tol = 10^{-5}$', '$tol = 10^{-6}$', ...
       'Location', 'Best', 'Interpreter', 'Latex')
xlabel('$\Re(h\lambda)$', 'Interpreter', 'Latex')
ylabel('$\Im(h\lambda)$', 'Interpreter', 'Latex')
title('RK4')

% Code to find the number of function evaluations performed with RK4 to
% attain the requested tolerance.
h_RK4_pi = zeros(1, 4) ;

h_RK4_pi(1) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 4) - x_an (t_f, pi), Inf ) - tol (1) ), 1 ) ;
h_RK4_pi(2) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 4) - x_an (t_f, pi), Inf ) - tol (2) ), 1 ) ;
h_RK4_pi(3) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 4) - x_an (t_f, pi), Inf ) - tol (3) ), 1 ) ;
h_RK4_pi(4) = fzero( @(h) ( norm ( find_x_RK (A(pi), h, t_f, x_0, 4) - x_an (t_f, pi), Inf ) - tol (4) ), 1e-1 ) ;

n_RK4_pi = zeros(1, 4) ;
n_RK4_pi (1) = 4 * (floor(t_f / h_RK4_pi(1)) + 1) ;
n_RK4_pi (2) = 4 * (floor(t_f / h_RK4_pi(2)) + 1) ;
n_RK4_pi (3) = 4 * (floor(t_f / h_RK4_pi(3)) + 1) ;
n_RK4_pi (4) = 4 * (floor(t_f / h_RK4_pi(4)) + 1) ;

figure(4)
loglog(tol, n_RK4_pi, 'LineWidth', 1)
grid on
xlabel('$tol$', 'Interpreter', 'Latex')
ylabel('f evaluations', 'Interpreter', 'Latex')
legend('$RK1$', '$RK2$', '$RK4$', 'Location', 'Best', 'Interpreter', 'Latex')

%% Ex. 6
clearvars; close all; clc; format long;

% 6.1

% The mathematical steps followed to derive the operator B are present in
% the report.

% 6.2
A = @(a) [ 0,        1    
          -1,   2 * cos(a) ] ;

BI2 = @(a, theta, h) ( eye (size(A(a), 1)) - (1 - theta) * h * A(a) + ...
                     ( ( ( (1 - theta) * h) ^ 2 ) / 2 ) * (A(a)) ^ 2 ) \ ...
                     ( eye (size(A(a), 1)) + theta * h * A(a) + ...
                     ( ( (theta * h) ^ 2 ) / 2 ) * (A(a)) ^ 2 ) ;

% Cycle to find the stability region for the BI method of the second order
% with theta equal to 0.4.
a_vec = 0 : 0.015 : pi ;
l = length(a_vec) ;

h_BI204_vec = zeros (1, l) ;
h_BI204_vec(1) = fzero (@(h) max (abs (eig (BI2(a_vec(1), 0.4, h)) ) ) - 1, 10) ;

for i = 2 : l
    h_BI204_vec(i) = fzero (@(h) max (abs (eig (BI2(a_vec(i), 0.4, h)) ) ) - 1, h_BI204_vec(i - 1)) ;
end

% Vectors containing the eigenvalues h*lambda.
h_BI204_plus  = h_BI204_vec .* [cos(a_vec);  sin(a_vec)] ;
h_BI204_minus = h_BI204_vec .* [cos(a_vec); -sin(a_vec)] ;

figure(1)
plot(h_BI204_plus (1, :), h_BI204_plus (2, :), ...
     h_BI204_minus(1, :), h_BI204_minus(2, :), 'color', [0 0.4470 0.7410], ... 
     'LineWidth', 1)
grid minor
hold on
xline(0, 'k', 'LineWidth', 1)
yline(0, 'k', 'LineWidth', 1)
legend('$BI2_{0.4}$', 'Location', 'Best', 'Interpreter', 'Latex')
xlabel('$\Re(h\lambda)$', 'Interpreter', 'Latex')
ylabel('$\Im(h\lambda)$', 'Interpreter', 'Latex')


% 6.3
% Cycle to find the stability region for the BI method of the second order
% with theta equal to 0.1, 0.3, 0.7 and 0.9.

h_BI201_vec = zeros (1, l) ;
h_BI203_vec = zeros (1, l) ;
h_BI207_vec = zeros (1, l) ;
h_BI209_vec = zeros (1, l) ;

h_BI201_vec(1) = fzero (@(h) max (abs (eig (BI2(a_vec(1), 0.1, h)) ) ) - 1, 2) ;
h_BI203_vec(1) = fzero (@(h) max (abs (eig (BI2(a_vec(1), 0.3, h)) ) ) - 1, 5) ;
h_BI207_vec(1) = fzero (@(h) max (abs (eig (BI2(a_vec(1), 0.7, h)) ) ) - 1, 5) ;
h_BI209_vec(1) = fzero (@(h) max (abs (eig (BI2(a_vec(1), 0.9, h)) ) ) - 1, 2) ;

for i = 2 : l
    h_BI201_vec(i) = fzero (@(h) max (abs (eig (BI2(a_vec(i), 0.1, h)) ) ) - 1, h_BI201_vec(i - 1)) ;
    h_BI203_vec(i) = fzero (@(h) max (abs (eig (BI2(a_vec(i), 0.3, h)) ) ) - 1, h_BI203_vec(i - 1)) ;
    h_BI207_vec(i) = fzero (@(h) max (abs (eig (BI2(a_vec(i), 0.7, h)) ) ) - 1, h_BI207_vec(i - 1) + .5) ;
    h_BI209_vec(i) = fzero (@(h) max (abs (eig (BI2(a_vec(i), 0.9, h)) ) ) - 1, h_BI209_vec(i - 1) + .5) ;
end

% Vectors containing the eigenvalues h*lambda.
h_BI201_plus  = h_BI201_vec .* [cos(a_vec);  sin(a_vec)] ;
h_BI201_minus = h_BI201_vec .* [cos(a_vec); -sin(a_vec)] ;

h_BI203_plus  = h_BI203_vec .* [cos(a_vec);  sin(a_vec)] ;
h_BI203_minus = h_BI203_vec .* [cos(a_vec); -sin(a_vec)] ;

h_BI207_plus  = h_BI207_vec .* [cos(a_vec);  sin(a_vec)] ;
h_BI207_minus = h_BI207_vec .* [cos(a_vec); -sin(a_vec)] ;

h_BI209_plus  = h_BI209_vec .* [cos(a_vec);  sin(a_vec)] ;
h_BI209_minus = h_BI209_vec .* [cos(a_vec); -sin(a_vec)] ;

figure(2)
plot(h_BI201_plus (1, :), h_BI201_plus (2, :), ...
     h_BI201_minus(1, :), h_BI201_minus(2, :), 'color', [0 0.4470 0.7410], ...
     'LineWidth', 1)
hold on
plot(h_BI203_plus (1, :), h_BI203_plus (2, :), ...
     h_BI203_minus(1, :), h_BI203_minus(2, :), 'color', [0.8500 0.3250 0.0980], ...
     'LineWidth', 1)
plot(h_BI204_plus (1, :), h_BI204_plus (2, :), ...
     h_BI204_minus(1, :), h_BI204_minus(2, :), 'color', [0.9290 0.6940 0.1250], ... 
     'LineWidth', 1)
plot(h_BI207_plus (1, :), h_BI207_plus (2, :), ...
     h_BI207_minus(1, :), h_BI207_minus(2, :), 'color', [0.4940, 0.1840, 0.5560], ...
     'LineWidth', 1)
plot(h_BI209_plus (1, :), h_BI209_plus (2, :), ...
     h_BI209_minus(1, :), h_BI209_minus(2, :), 'color', [0.4660, 0.6740, 0.1880], ...
     'LineWidth', 1)
xline(0, 'k', 'LineWidth', 1)
yline(0, 'k', 'LineWidth', 1)
legend('$BI2_{0.1}$', '',  '$BI2_{0.3}$', '',  '$BI2_{0.4}$', '', ...
       '$BI2_{0.7}$', '',  '$BI2_{0.9}$', 'Location', 'Best', 'Interpreter', 'Latex')
xlabel('$\Re(h\lambda)$', 'Interpreter', 'Latex')
ylabel('$\Im(h\lambda)$', 'Interpreter', 'Latex')
grid minor

%% Ex. 7
clearvars; close all; clc; format long;

B = [-180.5,  219.5
      179.5, -220.5] ;
lambda = eig(B) ;

% It can be seen from the magnitude of the eigenvalues of the B matrix that
% the problem considered is a stiff problem. 

x_0 = [1; 1] ;

h = 0.1 ;

h_lambda = h * lambda ;

t_f = 5 ;
t_vec = 0 : h : t_f ;
l_t = length(t_vec) ;

% Analytical solution.
f_an = @(t) expm(B * t) * x_0 ;
x_an(:, 1) = x_0 ;

for i = 2 : l_t
    x_an(:, i) = f_an(t_vec(i)) ;
end

figure(1)
plot3(t_vec, x_an(1, :), x_an(2, :), 'LineWidth', 1)
hold on
grid on
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('$x_1$', 'Interpreter', 'Latex')
zlabel('$x_2$', 'Interpreter', 'Latex')
title('Analytical Solution')

% 7.1

% RK4 solution.
x_RK4_vec = find_x_RK4_vec (B, h, t_f, x_0) ;

figure(2)
plot3(t_vec, x_an(1, :), x_an(2, :), 'k', 'LineWidth', 1)
hold on
plot3(t_vec, x_RK4_vec(1, :), x_RK4_vec(2, :), 'r', 'LineWidth', 1)
grid on
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('$x_1$', 'Interpreter', 'Latex')
zlabel('$x_2$', 'Interpreter', 'Latex')
title('Analytical vs RK4')

% RK4 is unstable in this case, because the value of the time-step h is too
% high to correctly map both eigenvalues in its stability region.

% 7.2

% IEX4 solution.
x_IEX4_vec = find_x_IEX4 (B, h, t_f, x_0) ;

figure(3)
plot3(t_vec, x_an(1, :), x_an(2, :), '-r', 'LineWidth', 1)
hold on
plot3(t_vec, x_IEX4_vec(1, :), x_IEX4_vec(2, :), '.b', 'MarkerSize', 12)
grid on
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('$x_1$', 'Interpreter', 'Latex')
zlabel('$x_2$', 'Interpreter', 'Latex')
title('Analytical vs IEX4')
legend('Analytical Solution', 'IEX4 Solution', 'Interpreter', 'Latex', 'Location', 'Best')

% IEX4 instead maps correctly the problem even with this value of h, as
% both eigenvalues have a negative real part, thus falling in the stability
% region.

err_RK4 = abs((x_an - x_RK4_vec)) ;

err_IEX4 = abs((x_an - x_IEX4_vec)) ;

figure(4)
subplot(2, 1, 1)
semilogy(t_vec, err_RK4(1, :), 'b', t_vec, err_RK4(2, :), '--r', 'LineWidth', 1 )
grid on
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('Error', 'Interpreter', 'Latex')
legend('Error in $x_1$', 'Error in $x_2$', 'Interpreter', 'Latex')
title('Error in RK4')

figure(4)
subplot(2, 1, 2)
semilogy(t_vec, err_IEX4(1, :), 'b', t_vec, err_IEX4(2, :), 'r', 'LineWidth', 1)
grid on
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('Error', 'Interpreter', 'Latex')
legend('Error in $x_1$', 'Error in $x_2$', 'Interpreter', 'Latex')
title('Error in IEX4')

% 7.3

A = @(a) [ 0,        1    
          -1,   2 * cos(a) ] ;

% The section below comes from Ex. 4.3 to plot the stability region of RK4.

a_vec_RK4 = 0 : 0.001 : pi ;
k = length(a_vec_RK4) ;

F_RK4 = @(h, a) eye(2) + h * A(a)      + 1 / 2  * (h * A(a)) ^ 2 + ...
                1 / 6 * (h * A(a)) ^ 3 + 1 / 24 * (h * A(a)) ^ 4 ;

h_RK4_vec = zeros (1, k) ;

h_RK4_vec_lob = zeros (1, k) ;

for i = 1 : k
    
    h_RK4_vec(i) = fzero (@(h) max (abs (eig (F_RK4(h, a_vec_RK4(i))) ) ) - 1, 2.5) ;
    h_RK4_vec_lob(i) = fzero (@(h) max (abs (eig (F_RK4(h, a_vec_RK4(i))) ) ) - 1, 1.35) ;

end

for i = 1 : (k - 1)
      if h_RK4_vec(i) < 1e-8 && h_RK4_vec(i + 1) > 1e-8
         index_1 = i + 1 ;
      end

      if h_RK4_vec_lob(i) < 1e-8 && h_RK4_vec_lob(i + 1) > 1e-8
         index_2 = i + 1 ;
      end

end

a_plot = [fliplr((a_vec_RK4(index_1 : k))) , a_vec_RK4(index_2 : k)] ;
h_plot = [fliplr((h_RK4_vec(index_1 : k))) , h_RK4_vec_lob(index_2 : k)] ;
m = length(a_plot) ;

h_RK4_vec_tot = zeros (4, m) ;

h_RK4_vec_tot(1 : 2, :) = h_plot .* [cos(a_plot);   sin(a_plot)] ;
h_RK4_vec_tot(3 : 4, :) = h_plot .* [cos(a_plot); - sin(a_plot)] ;

figure(5)
plot(h_RK4_vec_tot(1, :), h_RK4_vec_tot(2, :), 'b', ...
     h_RK4_vec_tot(3, :), h_RK4_vec_tot(4, :), 'b', 'LineWidth', 1.5)
hold on
grid on

% Below the section to plot the stability region of IEX4.

a_vec_IEX4 = 0 : 0.001 : pi ;

n = length(a_vec_IEX4) ;

F_IEX4 = @(h, a) (-1/6) * ((eye(2) - h * A(a))\eye(2))                + 4 * (((eye(2) - h / 2 * A(a)) ^ 2)\eye(2)) + ...
                (-27/2) * (((eye(2) - h / 3 * A(a)) ^ 3)\eye(2)) + (32/3) * (((eye(2) - h / 4 * A(a)) ^ 4)\eye(2)) ;

h_IEX4_vec = zeros(1, n) ;
h_IEX4_vec(1) = fzero (@(h) max (abs (eig (F_IEX4(h, a_vec_IEX4(1))) ) ) - 1, 15) ;


for i = 2 : n

    h_IEX4_vec(i) = fzero (@(h) max (abs (eig (F_IEX4(h, a_vec_IEX4(i))) ) ) - 1, h_IEX4_vec(i - 1)) ;

end

h_IEX4_plus  = h_IEX4_vec .* [cos(a_vec_IEX4);   sin(a_vec_IEX4)] ;
h_IEX4_minus = h_IEX4_vec .* [cos(a_vec_IEX4); - sin(a_vec_IEX4)] ;

figure(5)
plot(h_IEX4_plus (1, :), h_IEX4_plus (2, :), ...
     h_IEX4_minus(1, :), h_IEX4_minus(2, :), ...
     'color', [0.4660, 0.6740, 0.1880], 'LineWidth', 1.5)
axis([-50 15 -25 25])
xlabel('$\Re(h\lambda)$', 'Interpreter', 'Latex')
ylabel('$\Im(h\lambda)$', 'Interpreter', 'Latex')
area(linspace( - 50, 15), linspace(  25,   25), 'EdgeColor', 'none', 'FaceColor', '[0.4660, 0.6740, 0.1880]',  'FaceAlpha', 0.4)
area(linspace( - 50, 15), linspace(- 25, - 25), 'EdgeColor', 'none', 'FaceColor', '[0.4660, 0.6740, 0.1880]',  'FaceAlpha', 0.4)
area(h_RK4_vec_tot(1, :), h_RK4_vec_tot(2, :), 'EdgeColor', 'none', 'FaceColor', 'b', 'FaceAlpha', 0.5)
area(h_RK4_vec_tot(3, :), h_RK4_vec_tot(4, :), 'EdgeColor', 'none', 'FaceColor', 'b', 'FaceAlpha', 0.5)
plot(real(h_lambda(1)), imag(h_lambda(1)), '*r', ...
     real(h_lambda(2)), imag(h_lambda(2)), '*r', ...
     'MarkerSize', 10, 'LineWidth', 1)
area(h_IEX4_plus (1, :), h_IEX4_plus (2, :), 'EdgeColor', 'none', 'FaceColor', 'w', 'FaceAlpha', 0.75)
area(h_IEX4_minus (1, :), h_IEX4_minus (2, :), 'EdgeColor', 'none', 'FaceColor', 'w', 'FaceAlpha', 0.75)
xline(0, 'k', 'LineWidth', 1)
yline(0, 'k', 'LineWidth', 1)
legend('RK4 Stability Margin', '', 'IEX4 Stability Margin', '', 'IEX4 Stability Region', '', ...
       'RK4 Stability Region', '', '$h\lambda_1$', '$h\lambda_2$', 'Interpreter', 'Latex', ...
       'Location', 'NorthWest')

%% Ex. 8
clearvars; close all; clc; format long;

B = @(x, t) [(- 5 / 2) * (1 + 8 * sin(t)) * x(1) ; 
                       (1 - x(1)) * x(2) + x(1)] ;
x_0 = [1; 1] ;
h = 0.1 ;
t_f = 3 ;
t_vec = 0 : h : t_f ;

% 8.1
% Adam-Bashforth Method
x_AB3 = find_x_AB3(B, x_0, h, t_f) ;

% 8.2

% Adam-Moulton Method
x_AM3 = find_x_AM3 (x_0, h, t_f) ;

% Adam-Bashforth-Moulton Method  
x_ABM3 = find_x_ABM3 (B, x_0, h, t_f) ;

% Backward Differentiation Formula
x_BDF3 = find_x_BDF3 (x_0, h, t_f) ;

% Section to plot the error of each multi-step method compared to the
% analytical solution of the problem.

x_an = @(t) exp(-20 - 5 / 2 * t + 20 * cos(t)) ;    % Analytical solution of x

err_x_AB3 = abs(x_an(t_vec) - x_AB3(1, :)) ;
err_x_AM3 = abs(x_an(t_vec) - x_AM3(1, :)) ;
err_x_ABM3 = abs(x_an(t_vec) - x_ABM3(1, :)) ;
err_x_BDF3 = abs(x_an(t_vec) - x_BDF3(1, :)) ;

figure(1)
plot(t_vec, x_an(t_vec), ...
     t_vec, x_AM3(1, :), ...
     t_vec, x_ABM3(1, :), ...
     t_vec, x_BDF3(1, :), 'LineWidth', 1.5)
grid on
legend('Analytical Solution', 'AM3', 'ABM3', 'BDF3', 'Interpreter', 'Latex')
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('$x$', 'Interpreter', 'Latex')

figure(2)
semilogy(t_vec, err_x_AB3, ...
         t_vec, err_x_AM3, ...
         t_vec, err_x_ABM3, ...
         t_vec, err_x_BDF3, 'LineWidth', 1.5)
grid minor
legend('AB3', 'AM3', 'ABM3', 'BDF3', 'Interpreter', 'Latex')
title('Error in $x$ integration', 'Interpreter', 'Latex')
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('$x_{err} = |x_{an} - x_{num}|$', 'Interpreter', 'Latex')

% The analytical solution of y is computed through ode45 considering a very
% strict tolerance, so that the solution found can be considered almost
% identical to the real analytical one.

options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
[~, y_an] = ode45(@(t,y) ( (1-x_an(t))*y+x_an(t)), t_vec, x_0(2), options );

figure(3)
plot(t_vec, y_an, ...
     t_vec, x_AM3(2, :), ...
     t_vec, x_ABM3(2, :), ...
     t_vec, x_BDF3(2, :), 'LineWidth', 1.5)
grid on
legend('Analytical Solution', 'AM3', 'ABM3', 'BDF3', 'Interpreter', 'Latex')
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('$y$', 'Interpreter', 'Latex')

err_y_AB3 = abs(y_an' - x_AB3(2, :)) ;
err_y_AM3 = abs(y_an' - x_AM3(2, :)) ;
err_y_ABM3 = abs(y_an' - x_ABM3(2, :)) ;
err_y_BDF3 = abs(y_an' - x_BDF3(2, :)) ;

figure(4)
subplot(2, 1, 1)
semilogy(t_vec, err_y_AB3, ...
         t_vec, err_y_AM3, ...
         t_vec, err_y_ABM3, ...
         t_vec, err_y_BDF3, 'LineWidth', 1.5)
grid minor
legend('AB3', 'AM3', 'ABM3', 'BDF3', 'Interpreter', 'Latex', 'Location', ...
       'NorthWest')
title('Error in $y$ integration', 'Interpreter', 'Latex')
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('$y_{err} = |y_{an} - y_{num}|$', 'Interpreter', 'Latex')

figure(4)
subplot(2, 1, 2)
semilogy(0, 0, ...
         t_vec, err_y_AM3, ...
         t_vec, err_y_ABM3, ...
         t_vec, err_y_BDF3, 'LineWidth', 1.5)
grid minor
legend('', 'AM3', 'ABM3', 'BDF3', 'Interpreter', 'Latex', 'Location', ...
       'NorthWest')
xlabel('$t \ [s]$', 'Interpreter', 'Latex')
ylabel('$y_{err} = |y_{an} - y_{num}|$', 'Interpreter', 'Latex')

% The eigenvalues are easily retrievable, being that the system of
% equations is uncoupled in terms of x, in the sense that the evolution of
% x depends only on time, whilst the evolution of y depends both on x and 
% time. Both eigenvalues have no imaginary part.

lambda_x = @(t) (- 5 / 2) * (1 + 8 * sin(t)) ;       % Coefficient of x
lambda_y = @(t) 1 - x_an(t) ;                       % Coefficient of y (1 - x(t), see report)

% The stability margins for the real part of the eigenvalues of each method
% used are known. Their values are approximately the following. Whenever
% the real part of the eigenvalues has to be smaller in magnitude with
% respect to the following stability margins (sm).

sm_AB3 = - 0.6 ;
sm_AM3 = - 6 ;
sm_ABM3 = - 1.7 ;

% For what concerns the Backward Differentiation technique, instead, the
% real part of the eigenvalues has to be greater in magnitude than the
% stability margin. In this case, in fact, the stability region is outside
% of the margin.

sm_BDF3 = 6 ;

headWidth = 8;
headLength = 8;
LineLength = 0.08;

figure(5)
xline(0, 'k', 'LineWidth', 1)
hold on
plot(linspace(sm_AB3, sm_AB3, 10), linspace(0, t_f, 10), '--', ...
    'Color', 'm', 'Linewidth', 1)
plot(linspace(sm_AM3, sm_AM3, 10), linspace(0, t_f, 10), '--', ...
    'Color', 'r', 'Linewidth', 1)
plot(linspace(sm_ABM3, sm_ABM3, 10), linspace(0, t_f, 10), '--', ...
    'Color', 'g', 'Linewidth', 1)
plot(linspace(sm_BDF3, sm_BDF3, 10), linspace(0, t_f, 10), '--', ...
    'Color', 'b', 'Linewidth', 1)
plot(h * lambda_x(t_vec), t_vec, 'Color', [0.4940, 0.1840, 0.5560], 'LineWidth', 1.5) 
plot(h * lambda_y(t_vec), t_vec, 'LineWidth', 1.5)
quiver(0, 1.6, sm_AB3, 0, 'm', 'MaxHeadSize', 0.85, 'LineWidth', 1, 'AutoScale', 'off')
quiver(0, 1.5, sm_AM3, 0, 'r', 'MaxHeadSize', 0.1, 'LineWidth', 1, 'AutoScale', 'off')
quiver(0, 1.4, sm_ABM3, 0, 'g', 'MaxHeadSize', 0.3, 'LineWidth', 1, 'AutoScale', 'off')
quiver(0, 1.5, sm_BDF3, 0, 'b', 'MaxHeadSize', 0.1, 'LineWidth', 1, 'AutoScale', 'off')

xlabel('$\Re(h\lambda)$', 'Interpreter', 'Latex')
ylabel('$t \ [s]$', 'Interpreter', 'Latex')
legend('', '', '', '', '', '$\Re(h\lambda_{x})$', '$\Re(h\lambda_{y})$', ...
       'AB3 Stability Region', 'AM3 Stability Region', ...
       'ABM3 Stability Region', 'BDF3 Instability Region',...
       'Interpreter', 'Latex', 'Location', 'NorthWest')
grid minor
axis ([-6.5 6.5 0 3])

%% Functions

% Ex 3

% Heun's Method (RK2)
% INPUTS
% f = RHS scalar function; t_max = final time; x_0 = initial condition; h =
% stepsize
% OUTPUTS
% t_h = time vector; x_h = solution vector; CPU_h = computational time
% vector

function [t_h, x_h, CPU_h] = Heun(f, t_max, x_0, h)


t_0 = 0 ;
t_h = t_0 : h : t_max ; % Time instants vector

N_inst = length(t_h) ;
x_h = zeros(1, N_inst) ; % Solution vector
x_h(1) = x_0 ;

tic
for i = 2 : N_inst
    x_h(i) = x_h(i-1) + h/2 * (f(t_h(i-1), x_h(i-1)) + ...
             f(t_h(i), x_h(i-1) + h * f(t_h(i-1), x_h(i-1)))) ;
end
CPU_h = toc ;

end

% Runge-Kutta Method of the fourth order (RK4)
% INPUTS
% f = RHS scalar function; t_max = final time; x_0 = initial condition; h =
% stepsize
% OUTPUTS
% t_h = time vector; x_h = solution vector; CPU_h = computational time
% vector

function [t_RK4, x_RK4, CPU_RK4] = RK4(f, t_max ,x_0, h)

t_0 = 0 ;
t_RK4 = t_0 : h : t_max ;  % Time instants vector

N_inst = length(t_RK4) ;
x_RK4 = zeros(1, N_inst) ;  % Solution vector

x_RK4(1) = x_0 ;

tic
for i = 2 : N_inst

    k_1 = f(t_RK4(i-1), x_RK4(i-1)) ;
    k_2 = f(t_RK4(i-1) + 0.5 * h, x_RK4(i-1) + 0.5 * h * k_1) ;
    k_3 = f(t_RK4(i-1) + 0.5 * h, x_RK4(i-1) + 0.5 * h * k_2) ;
    k_4 = f(t_RK4(i-1) + h, x_RK4(i-1) + k_3 * h) ;

    x_RK4(i) = x_RK4(i-1) + 1/6 * (k_1 + 2 * k_2 + 2 * k_3 + k_4) * h ;

end
CPU_RK4 = toc ;


end

% Ex. 5

% Function to find x_RK with a variable stepsize for the final iteration.
% INPUTS
% A = RHS matrix; h = step size; t_f = final time; x_0 = initial condition;
% n = the order of the method to use
% OUTPUT
% x_RK = solution vector

function x_RK = find_x_RK (A, h, t_f, x_0, n)

% This is done to guarantee that the iterations are an integer number,
% because the value of h found with the function fzero in the main code
% could not be a divisor of t_f, so the need to find a different value of h
% for the final step in order to arrive at exactly t_f.

n_it = floor(t_f / h) ;     % Integer number of iterations depending on the value of h found using fzero in the code.
h_f = t_f - n_it * h ;      % Value of the last time step so to arrive to exactly t_f.

switch n

    case 1
        x_RK = ( (eye(2) + h_f * A) * mpower(eye(2) + h * A, n_it) ) * x_0 ;
    case 2
        x_RK = (eye(2) + h_f * A + h_f ^ 2 / 2 * A ^ 2 ) * mpower((eye(2) + h * A + h^2 / 2 * A ^ 2 ), n_it) * x_0 ;
    case 4
        x_RK = (eye(2) + h_f * A + 1 / 2 * (h_f * A) ^ 2 + 1 / 6 * (h_f * A) ^ 3 + 1 / 24 * (h_f * A) ^ 4) * ...
                mpower((eye(2) + h * A + 1 / 2 * (h * A) ^ 2 + 1 / 6 * (h * A) ^ 3 + 1 / 24 * (h * A) ^ 4), n_it) * x_0 ;
end

end

% Ex. 7

% Function to find the numerical solution vector with the Runge-Kutta
% Method of the fourth order.
% INPUTS
% B = matrix multiplying x; h = step size; t_f = final time; x_0 = initial
% conditions
% OUTPUT
% x_RK4 = solution vector

function x_RK4 = find_x_RK4_vec (B, h, t_f, x_0)

t = 0 : h : t_f ;
l_t = length(t) ;
x_RK4 = zeros(2, l_t) ;

for i = 1 : l_t

    x_RK4(:, i) = mpower((eye(2) + h * B + 1 / 2 * (h * B) ^ 2 + 1 / 6 * (h * B) ^ 3 + 1 / 24 * (h * B) ^ 4), (i - 1)) * x_0 ;

end

end

% Function to find the numerical solution vector with the Implicit
% Extrapolation Technique of the fourth order.
% INPUTS
% B = matrix multiplying x; h = step size; t_f = final time; x_0 = initial
% conditions
% OUTPUT
% x_IEX4 = solution vector

function x_IEX4 = find_x_IEX4(B, h, t_f, x_0)

t = 0 : h : t_f ;
l_t = length(t) ;
x_IEX4 = zeros(2, l_t) ;

x_IEX4(:, 1) = x_0 ;

for i = 2 : l_t

    k1 = ( eye(2) - h * B ) \ x_IEX4(:, i - 1) ;
    k2 = ( ( eye(2) - h / 2 * B ) ^ 2 ) \ x_IEX4(:, i - 1) ;
    k3 = ( ( eye(2) - h / 3 * B ) ^ 3 ) \ x_IEX4(:, i - 1) ;
    k4 = ( ( eye(2) - h / 4 * B ) ^ 4 ) \ x_IEX4(:, i - 1) ;

    x_IEX4(:, i) = - 1 / 6 * k1 + 4 * k2 - 27 / 2 * k3 + 32 / 3 * k4 ;

end

end

% Ex. 8

% Function to implement the Adam-Bashforth Method.
% INPUTS
% B = matrix multiplying x; x_0 = initial conditions; h = step size; 
% t_f = final time 
% OUTPUT
% x_AB3 = solution vector

function x_AB3 = find_x_AB3 (B, x_0, h, t_f)

t = 0 : h : t_f ;
l_t = length(t) ;
x_AB3 = zeros(size(x_0, 1), l_t) ;
x_AB3(:, 1) = x_0 ;

% AB1
x_AB3(:, 2) = x_AB3(:, 1) + h * (B(x_AB3(:, 1), t(1))) ;

% AB2
x_AB3(:, 3) = x_AB3(:, 2) + h / 2 * (3 * B(x_AB3(:, 2), t(2)) - B(x_AB3(:, 1), t(1))) ;

% AB3
for i = 4 : l_t
    x_AB3(:, i) = x_AB3(:, i - 1) + h / 12 * (23 * B(x_AB3(:, i - 1), t(i - 1)) - ...
                                              16 * B(x_AB3(:, i - 2), t(i - 2)) + ...
                                               5 * B(x_AB3(:, i - 3), t(i - 3))) ;
end

end

% Function to implement the Adam-Moulton Method. It treats firstly the x
% and then it feeds it to the y to compute for its next time step value.
% INPUTS
% x_0 = initial conditions; h = step size; t_f = final time 
% OUTPUT
% x_AM3 = solution vector

function x_AM3 = find_x_AM3 (x_0, h, t_f)

t = 0 : h : t_f ;
l_t = length(t) ;
x_AM3 = zeros(size(x_0, 1), l_t) ;
x_AM3(:, 1) = x_0 ;

F = @(t) - 5 / 2 * (1 + 8 * sin(t)) ;

% AM1
x_AM3(1, 2) =  x_AM3(1, 1) / ( 1 - h * F(t(2)) ) ;
x_AM3(2, 2) = (x_AM3(2, 1) + h * x_AM3(1, 2)) / (1 - h * (1 - x_AM3(1, 2))) ;

% AM2
x_AM3(1, 3) = (1 + 0.5 * h * F(t(2))) / (1 - 0.5 * h * F(t(3))) * x_AM3(1, 2) ;
x_AM3(2, 3) = ( (1 + 0.5 * h * (1 - x_AM3(1, 2))) * x_AM3(2, 2) + 0.5 * h * (x_AM3(1, 2) + x_AM3(1, 3)) ) / ...
              (1 - 0.5 * h * (1 - x_AM3(1, 3)) ) ;

% AM3
for i = 4 : l_t
    x_AM3(1, i) = ( (1 + 8 / 12 * h * F(t(i - 1))) * x_AM3(1, i - 1) - h / 12 * F(t(i - 2)) * x_AM3(1, i - 2) ) / ...
                  (  1 - 5 / 12 * h * F(t(i))  ) ;
    x_AM3(2, i) = ( (1 + 8 / 12 * h * (1 - x_AM3(1, i - 1)) ) * x_AM3(2, i - 1) - h / 12 * (1 - x_AM3(1, i - 2)) * x_AM3(2, i - 2) + ...
                     5 / 12 * h * x_AM3(1, i) + 8 / 12 * h * x_AM3(1, i - 1) - h / 12 * x_AM3(1, i - 2) ) / ...
                  (  1 - 5 / 12 * h * (1 - x_AM3(1, i))  ) ;
end

end

% Function to implement the Adam-Bashforth-Moulton Method.
% INPUTS
% B = matrix multiplying x; x_0 = initial conditions; h = step size; 
% t_f = final time 
% OUTPUT
% x_ABM3 = solution vector

function x_ABM3 = find_x_ABM3 (B, x_0, h, t_f)

t = 0 : h : t_f ;
l_t = length(t) ;
x_ABM3 = zeros(size(x_0, 1), l_t) ;
x_ABM3(:, 1) = x_0 ;

% ABM1
x_ABM3(:, 2) = x_ABM3(:, 1) + h * (B(x_ABM3(:, 1), t(1))) ;     % AB1 Predictor
x_ABM3(:, 2) = x_ABM3(:, 1) + h * (B(x_ABM3(:, 2), t(2))) ;     % AM1 Corrector

% ABM2
x_ABM3(:, 3) = x_ABM3(:, 2) + h / 2 * (3 * B(x_ABM3(:, 2), t(2)) - B(x_ABM3(:, 1), t(1))) ;  % AB2 Predictor
x_ABM3(:, 3) = x_ABM3(:, 2) + h / 2 * (B(x_ABM3(:, 3), t(3)) + B(x_ABM3(:, 2), t(2)) )    ;  % AM2 Corrector

% ABM3
for i = 4 : l_t
    x_ABM3(:, i) = x_ABM3(:, i - 1) + h / 12 * (23 * B(x_ABM3(:, i - 1), t(i - 1)) - ...
                                                16 * B(x_ABM3(:, i - 2), t(i - 2)) + ...
                                                 5 * B(x_ABM3(:, i - 3), t(i - 3))) ;        % AB3 Predictor
    x_ABM3(:, i) = x_ABM3(:, i - 1) + h / 12 *  (5 * B(x_ABM3(:, i), t(i)) + ...
                                                 8 * B(x_ABM3(:, i - 1), t(i - 1)) - ...
                                                 1 * B(x_ABM3(:, i - 2), t(i - 2))) ;        % AM3 Corrector

end

end

% Function to implement the Backward Differentiation Formula of the third
% order. It treats firstly the x and then it feeds it to the y to compute 
% for its next time step value.
% INPUTS
% x_0 = initial conditions; h = step size; t_f = final time 
% OUTPUT
% x_BDF3 = solution vector

function x_BDF3 = find_x_BDF3 (x_0, h, t_f)

t = 0 : h : t_f ;
l_t = length(t) ;
x_BDF3 = zeros(size(x_0, 1), l_t) ;
x_BDF3(:, 1) = x_0 ;

F = @(t) - 5 / 2 * (1 + 8 * sin(t)) ;

% BDF1
x_BDF3(1, 2) =  x_BDF3(1, 1) / ( 1 - h * F(t(2)) ) ;
x_BDF3(2, 2) = (x_BDF3(2, 1) + h * x_BDF3(1, 2)) / (1 - h * (1 - x_BDF3(1, 2))) ;

% BDF2
x_BDF3(1, 3) = ( 4 / 3 * x_BDF3(1, 2) - 1 / 3 * x_BDF3(1, 1) ) / ...
               ( 1 - 2 / 3 * h * F(t(3)) ) ;
x_BDF3(2, 3) = ( 2 / 3 * h * x_BDF3(1, 3) + 4 / 3 * x_BDF3(2, 2) - 1 / 3 * x_BDF3(2, 1) ) / ...
               ( 1 - 2 / 3 *  h * (1 - x_BDF3(1, 3))) ;

% BDF3
for i = 4 : l_t
    x_BDF3(1, i) = ( 18 / 11 * (x_BDF3(1, i - 1)) - 9 / 11 * x_BDF3(1, i - 2) + 2 / 11 * x_BDF3(1, i - 3) ) / ...
                   ( 1 - 6 / 11 * h * F(t(i)) ) ;
    x_BDF3(2, i) = ( 6 / 11 * h * x_BDF3(1, i) + 18 / 11 * (x_BDF3(2, i - 1)) - 9 / 11 * x_BDF3(2, i - 2) + 2 / 11 * x_BDF3(2, i - 3) ) / ...
                   ( 1 - 6 / 11 * h * (1 - x_BDF3(1, i))) ;
end


end


















