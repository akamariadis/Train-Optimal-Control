%% Train Optimal Control Using Dynamic Programming
% Solution of Questions 4 to 5 using Dynamic Programming
% and comparison with Question 8 (BVP + LTV LQR) 
% for perturbed initial conditions
clear;
close all;
clc;

%% System and Cost Function Parameters
p.k1 = 0.5;
p.k2 = 0.1;
p.k3 = 1.0;
p.k4 = 10.0;
p.R = 0.3;
p.c1 = 1000.0;
p.c2 = 1000.0;
p.x1f = 10.0;
p.Imin = -2.0;
p.Imax = 2.0;
p.T = 10.0;

%% Time, state space and input discretization
Nt = 100;
dt = p.T / Nt;
t_dp = linspace(0, p.T, Nt + 1);
Nx1 = 181;
Nx2 = 81;
Nu = 81;
x1_grid = linspace(-1.0, 12.0, Nx1);
x2_grid = linspace(-0.8, 2.8, Nx2);
u_grid = linspace(p.Imin, p.Imax, Nu);
fprintf('Dynamic Programming is starting (%dx%d states, %d inputs, %d steps)...\n', ...
        Nx1, Nx2, Nu, Nt);
tic;
[X1, X2, U] = ndgrid(x1_grid, x2_grid, u_grid);
% Runge-Kutta
f2_1 = -p.k1 * X2 - p.k2 * (X2.^2) + p.k3 * U;
X2_mid = X2 + 0.5 * dt * f2_1;
f2_2 = -p.k1 * X2_mid - p.k2 * (X2_mid.^2) + p.k3 * U;
X1_next = X1 + dt * X2_mid;
X2_next = X2 + dt * f2_2;
stage_cost = dt * (p.k4 * X2_mid .* U + p.R * (U.^2));
oob_pen = 1e4 * (max(0, X1_next - x1_grid(end)).^2 + max(0, x1_grid(1) - X1_next).^2 + ...
                 max(0, X2_next - x2_grid(end)).^2 + max(0, x2_grid(1) - X2_next).^2);
clear X1 X2 U f2_1 X2_mid f2_2;

%% Bellman Recursion (k = Nt to 1)
[X1_2d, X2_2d] = ndgrid(x1_grid, x2_grid);
V_next = p.c1 * (X1_2d - p.x1f).^2 + p.c2 * (X2_2d.^2);
U_policy = zeros(Nx1, Nx2, Nt);
for k = Nt:-1:1
    F_V = griddedInterpolant({x1_grid, x2_grid}, V_next, 'linear', 'linear');
    J_total = stage_cost + F_V(X1_next, X2_next) + oob_pen;
    [V_curr, best_idx] = min(J_total, [], 3);
    U_policy(:, :, k) = reshape(u_grid(best_idx), Nx1, Nx2);
    V_next = V_curr;
end
V0 = V_next;
fprintf('Dynamic Programming done in %.2f s.\n\n', toc);

%% Calculation of the solution to Question 8 (BVP + LTV LQR) for direct comparison
fprintf('Solution to TPBVP and LTV LQR ...\n');
[sol_bvp, t_ric, K_ric] = solve_q8_controller(p);

%% 5. Προσομοίωση & Σύγκριση για ονομαστικές και διαταραγμένες αρχικές συνθήκες
cases(1).name = 'Nominal [0, 0]';
cases(1).x0 = [0.0; 0.0];
cases(2).name = 'Small Disturbance [0.2, 0.1]';
cases(2).x0 = [0.2; 0.1];
cases(3).name = 'Larger Disturbance [-0.5, 0.4]';
cases(3).x0 = [-0.5; 0.4];
ode_opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
fprintf('\n- COMPARISON BETWEEN QUESTIONS 8 AND 9 -\n');
fprintf('%-32s | %-10s | %8s | %8s | %10s | %10s\n', ...
        'Initial Condition', 'Method', 'x1(T)', 'x2(T)', 'Energy E', 'Cost J');
fprintf('------------------------------------------------------------------------------------------------------\n');

for idx = 1:length(cases)
    x0 = cases(idx).x0;
    [t_q8, x_q8] = ode45(@(t, x) train_q8_ode(t, x, sol_bvp, t_ric, K_ric, p, true), ...
                         [0 p.T], x0, ode_opts);
    u_q8 = zeros(size(t_q8));
    for j = 1:length(t_q8)
        [~, u_q8(j)] = train_q8_ode(t_q8(j), x_q8(j,:)', sol_bvp, t_ric, K_ric, p, true);
    end
    [J_q8, E_q8] = compute_cost(t_q8, x_q8, u_q8, p);
    [t_dp_sim, x_dp_sim, u_dp_sim] = simulate_dp_policy(x0, x1_grid, x2_grid, U_policy, dt, Nt, p);
    [J_dp, E_dp] = compute_cost(t_dp_sim, x_dp_sim, u_dp_sim, p);
    cases(idx).t_q8 = t_q8;
    cases(idx).x_q8 = x_q8;
    cases(idx).u_q8 = u_q8;
    cases(idx).t_dp = t_dp_sim;
    cases(idx).x_dp = x_dp_sim;
    cases(idx).u_dp = u_dp_sim;
    cases(idx).J_q8 = J_q8;
    cases(idx).J_dp = J_dp;
    fprintf('%-32s | %-10s | %8.4f | %8.4f | %10.4f | %10.4f\n', ...
            cases(idx).name, 'Question 8 - LQR', x_q8(end,1), x_q8(end,2), E_q8, J_q8);
    fprintf('%-32s | %-10s | %8.4f | %8.4f | %10.4f | %10.4f\n', ...
            '', 'Question 9 - DP', x_dp_sim(end,1), x_dp_sim(end,2), E_dp, J_dp);
    fprintf('------------------------------------------------------------------------------------------------------\n');
end

%% PLOTS

% PLOT 1 -> Comparison for small disturbance
plot_comparison(cases(2), p, 'Comparison: Question 8 vs Question 9 (DP)');

% PLOT 2 -> Comparison for larger disturbance
plot_comparison(cases(3), p, 'Comparison: Question 8 vs Question 9 (DP)');

% PLOT 3 -> Optimal Policy Map and Value Function
figure('Name', 'Policy and Value Function (DP) at t = 0', 'Position', [180 120 900 400]);
subplot(1,2,1);
imagesc(x1_grid, x2_grid, U_policy(:, :, 1)');
set(gca, 'YDir', 'normal'); colorbar;
xlabel('Position x_1'); ylabel('Speed x_2');
title('Optimal Policy u^*(x_1, x_2, t=0)');

subplot(1,2,2);
contourf(x1_grid, x2_grid, log10(max(V0', 1e-2)), 20);
colorbar; xlabel('Position x_1'); ylabel('Speed x_2');
title('Value Function log_{10}(V_0(x_1, x_2))');

%% Functions

function [t_out, x_out, u_out] = simulate_dp_policy(x0, x1_grid, x2_grid, U_policy, dt, Nt, p)
    n_sub = 10;
    h = dt / n_sub;
    total_pts = Nt * n_sub + 1;
    t_out = zeros(total_pts, 1);
    x_out = zeros(total_pts, 2);
    u_out = zeros(total_pts, 1);
    x = x0(:);
    x_out(1, :) = x';
    ptr = 1;

    for k = 1:Nt
        F_u = griddedInterpolant({x1_grid, x2_grid}, U_policy(:, :, k), 'linear', 'nearest');
        uk = F_u(x(1), x(2));
        uk = min(max(uk, p.Imin), p.Imax);
        for s = 1:n_sub
            u_out(ptr) = uk;
            k1 = train_dyn(x, uk, p);
            k2 = train_dyn(x + 0.5*h*k1, uk, p);
            k3 = train_dyn(x + 0.5*h*k2, uk, p);
            k4 = train_dyn(x + h*k3, uk, p);
            x = x + (h/6) * (k1 + 2*k2 + 2*k3 + k4);
            ptr = ptr + 1;
            t_out(ptr) = (ptr - 1) * h;
            x_out(ptr, :) = x';
        end
    end
    u_out(end) = u_out(end - 1);
end

function dx = train_dyn(x, u, p)
    dx = [x(2);
          -p.k1*x(2) - p.k2*x(2)^2 + p.k3*u];
end

function plot_comparison(c, p, fig_title)
    figure('Name', fig_title, 'Position', [120 80 780 620]);
    subplot(3,1,1);
    plot(c.t_q8, c.x_q8(:,1), 'b', 'LineWidth', 1.5);
    hold on;
    plot(c.t_dp, c.x_dp(:,1), 'r--', 'LineWidth', 1.5);
    yline(p.x1f, 'k:');
    ylabel('Position x_1(t)');
    legend(sprintf('Ερ. 8: BVP+LQR (J=%.2f)', c.J_q8), ...
           sprintf('Ερ. 9: DP (J=%.2f)', c.J_dp), 'Location', 'southeast');
    title([fig_title, ' — ', c.name]); grid on;
    subplot(3,1,2);
    plot(c.t_q8, c.x_q8(:,2), 'b', 'LineWidth', 1.5);
    hold on;
    plot(c.t_dp, c.x_dp(:,2), 'r--', 'LineWidth', 1.5);
    ylabel('Speed x_2(t)'); grid on;
    subplot(3,1,3);
    plot(c.t_q8, c.u_q8, 'b', 'LineWidth', 1.5);
    hold on;
    plot(c.t_dp, c.u_dp, 'r--', 'LineWidth', 1.5);
    yline(p.Imax, 'k:'); yline(p.Imin, 'k:');
    ylabel('Current u(t)'); xlabel('Time t (s)');
    ylim([p.Imin - 0.4, p.Imax + 0.4]);
    grid on;
end

function [sol_bvp, t_ric, K_ric] = solve_q8_controller(p)
    t_init = linspace(0, p.T, 200);
    guess_fcn = @(t) [p.x1f * (t / p.T); p.x1f / p.T; -15.0; -11.0];
    sol = bvpinit(t_init, guess_fcn);
    bvp_opts = bvpset('RelTol', 1e-5, 'AbsTol', 1e-7, 'NMax', 5000);
    p_tmp = p;
    for c_val = [1, 10, 50, 200, p.c1]
        p_tmp.c1 = c_val; p_tmp.c2 = c_val;
        sol = bvp4c(@(t, z) train_bvp_ode(t, z, p_tmp, true), ...
                    @(za, zb) train_bvp_bc(za, zb, p_tmp), sol, bvp_opts);
    end
    sol_bvp = bvp4c(@(t, z) train_bvp_ode(t, z, p, false), ...
                    @(za, zb) train_bvp_bc(za, zb, p), sol, bvp_opts);
    Q = diag([2, 2]); Qf = diag([20, 20]); Rv = 1.0;
    ode_opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
    [t_b, P_b] = ode45(@(t, Pvec) riccati_ode(t, Pvec, sol_bvp, Q, Rv, p), ...
                       [p.T 0], [Qf(1,1); Qf(1,2); Qf(2,2)], ode_opts);
    t_ric = flipud(t_b);
    P_ric = flipud(P_b);
    K_ric = (p.k3 / Rv) * [P_ric(:, 2), P_ric(:, 3)];
end

function u = calc_u_opt(x2, lam2, p, use_smooth)
    u_unc = -(p.k4 .* x2 + p.k3 .* lam2) ./ (2 * p.R);
    if use_smooth
        u_mid = 0.5 * (p.Imax + p.Imin);
        u_half = 0.5 * (p.Imax - p.Imin);
        u = u_mid + u_half .* tanh((u_unc - u_mid) ./ u_half);
    else
        u = min(max(u_unc, p.Imin), p.Imax);
    end
end

function dz = train_bvp_ode(~, z, p, use_smooth)
    u = calc_u_opt(z(2), z(4), p, use_smooth);
    dz = [z(2);
          -p.k1*z(2) - p.k2*z(2)^2 + p.k3*u;
          0;
          -z(3) + (p.k1 + 2*p.k2*z(2))*z(4) - p.k4*u];
end

function res = train_bvp_bc(za, zb, p)
    res = [za(1); za(2);
           zb(3) - 2*p.c1*(zb(1) - p.x1f);
           zb(4) - 2*p.c2*zb(2)];
end

function dPvec = riccati_ode(t, Pvec, sol_bvp, Q, Rv, p)
    tc = min(max(t, 0), p.T);
    z_star = deval(sol_bvp, tc);
    A = [0, 1; 0, -p.k1 - 2*p.k2*z_star(2)];
    B = [0; p.k3];
    P = [Pvec(1), Pvec(2); Pvec(2), Pvec(3)];
    dP = -(A'*P + P*A - P*(B*(1/Rv)*B')*P + Q);
    dPvec = [dP(1,1); dP(1,2); dP(2,2)];
end

function [dx, u] = train_q8_ode(t, x, sol_bvp, t_ric, K_ric, p, apply_sat)
    tc = min(max(t, 0), p.T);
    z_star = deval(sol_bvp, tc);
    u_star = calc_u_opt(z_star(2), z_star(4), p, false);
    K = interp1(t_ric, K_ric, tc, 'pchip');
    u = u_star - K(:)' * (x - z_star(1:2));
    if apply_sat
        u = min(max(u, p.Imin), p.Imax);
    end
    dx = train_dyn(x, u, p);
end

function [J, E] = compute_cost(t, x, u, p)
    E = trapz(t, p.k4 .* x(:,2) .* u + p.R .* u.^2);
    J = p.c1 * (x(end,1) - p.x1f)^2 + p.c2 * x(end,2)^2 + E;
end