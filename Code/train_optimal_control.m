%% PART B 5 - 8
clear;
close all;
clc;

%% System and Cost Function Parameters
p.k1 = 0.5;
p.k2 = 0.1;
p.k3 = 1.0;
p.k4 = 10.0;
p.R = 0.3;
p.x1f = 10.0;
p.Imin = -2.0;
p.Imax = 2.0;
p.T = 10.0;
c_target = 1000.0;

%% 5 -> Numerical solution to the TPBVP using bvp4c
t_init = linspace(0, p.T, 200);
guess_fcn = @(t) [p.x1f * (t / p.T); p.x1f / p.T; -15.0; -11.0];
sol = bvpinit(t_init, guess_fcn);
bvp_opts = bvpset('RelTol', 1e-5, 'AbsTol', 1e-7, 'NMax', 5000);
c_seq = [1, 10, 50, 200, c_target];
for c_val = c_seq
    p.c1 = c_val;
    p.c2 = c_val;
    sol = bvp4c(@(t, z) train_bvp_ode(t, z, p, true), ...
                @(za, zb) train_bvp_bc(za, zb, p), sol, bvp_opts);
end
p.c1 = c_target;
p.c2 = c_target;
sol_bvp = bvp4c(@(t, z) train_bvp_ode(t, z, p, false), ...
                @(za, zb) train_bvp_bc(za, zb, p), sol, bvp_opts);
t_nom = linspace(0, p.T, 1000)';
z_nom = deval(sol_bvp, t_nom)';
x_nom = z_nom(:, 1:2);
lam_nom = z_nom(:, 3:4);
u_nom = calc_u_opt(x_nom(:,2), lam_nom(:,2), p, false);
ode_opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
[t_ver, x_ver] = ode45(@(t, x) train_ol_ode(t, x, sol_bvp, p), [0 p.T], [0; 0], ode_opts);
u_ver = arrayfun(@(t) get_u_star(t, sol_bvp, p), t_ver);
[J_nom, E_nom] = compute_cost(t_ver, x_ver, u_ver, p);

%% 6 -> Open Loop Simulation for disturbed initial conditions
x0_pert = [0.2; 0.1];
[t_ol, x_ol] = ode45(@(t, x) train_ol_ode(t, x, sol_bvp, p), [0 p.T], x0_pert, ode_opts);
u_ol = arrayfun(@(t) get_u_star(t, sol_bvp, p), t_ol);
[J_ol, E_ol] = compute_cost(t_ol, x_ol, u_ol, p);

%% 7 -> Linearization around the optimal trajectory & LTV LQR (DRE)
Q  = diag([2, 2]);
Qf = diag([20, 20]);
Rv = 1.0;
P_T_vec = [Qf(1,1); Qf(1,2); Qf(2,2)];
[t_ric_b, P_ric_b] = ode45(@(t, Pvec) riccati_ode(t, Pvec, sol_bvp, Q, Rv, p), ...
                           [p.T 0], P_T_vec, ode_opts);
t_ric = flipud(t_ric_b);
P_ric = flipud(P_ric_b);
K_ric = (p.k3 / Rv) * [P_ric(:, 2), P_ric(:, 3)];

%% 8 -> Closed Loop Simulation u(t) + v(y) for the same disturbances
apply_saturation = true; % false for u*(t) + v(y) without saturation
[t_cl, x_cl] = ode45(@(t, x) train_cl_ode(t, x, sol_bvp, t_ric, K_ric, p, apply_saturation), ...
                     [0 p.T], x0_pert, ode_opts);
u_cl = zeros(size(t_cl));
for k = 1:length(t_cl)
    [~, u_cl(k)] = train_cl_ode(t_cl(k), x_cl(k,:)', sol_bvp, t_ric, K_ric, p, apply_saturation);
end
[J_cl, E_cl] = compute_cost(t_cl, x_cl, u_cl, p);

%% RESULTS
fprintf('\nRESULTS\n');
fprintf('Initial Disturbance: x1(0) = %.3f, x2(0) = %.3f\n\n', x0_pert(1), x0_pert(2));
fprintf('%-22s | %8s | %8s | %10s | %10s\n', 'Case', 'x1(T)', 'x2(T)', 'Energy E', 'Cost J');
fprintf('---------------------------------------------------------------------\n');
fprintf('%-22s | %8.4f | %8.4f | %10.4f | %10.4f\n', 'Nominal', x_ver(end,1), x_ver(end,2), E_nom, J_nom);
fprintf('%-22s | %8.4f | %8.4f | %10.4f | %10.4f\n', 'Open Loop', x_ol(end,1), x_ol(end,2), E_ol, J_ol);
fprintf('%-22s | %8.4f | %8.4f | %10.4f | %10.4f\n', 'Closed Loop', x_cl(end,1), x_cl(end,2), E_cl, J_cl);
fprintf('---------------------------------------------------------------------\n');

%% PLOTS

% PLOT 1 -> Nominal Optimal Trajectory and Costate Variables
figure('Name', 'Optimal Train Trajectory', 'Position', [100 100 780 650]);
subplot(4,1,1);
plot(t_nom, x_nom(:,1), 'b', 'LineWidth', 1.5);
hold on;
yline(p.x1f, 'k--', 'x_{1f} = 10');
ylabel('Position x_1^*(t)'); title('Nominal Optimal Open Loop Solution');
grid on;
subplot(4,1,2);
plot(t_nom, x_nom(:,2), 'r', 'LineWidth', 1.5);
ylabel('Speed x_2^*(t)');
grid on;
subplot(4,1,3);
plot(t_nom, u_nom, 'k', 'LineWidth', 1.5); 
hold on;
yline(p.Imax, 'r--'); yline(p.Imin, 'r--');
ylabel('Current u^*(t)'); ylim([p.Imin-0.4, p.Imax+0.4]);
grid on;
subplot(4,1,4);
plot(t_nom, lam_nom(:,1), 'b', t_nom, lam_nom(:,2), 'm', 'LineWidth', 1.4);
legend('\lambda_1(t)', '\lambda_2(t)', 'Location', 'best');
ylabel('Costates \lambda(t)'); xlabel('Time t (s)');
grid on;

% PLOT 2 -> Riccati Matrix & Feedback Gain LQR
figure('Name', 'LQR Gain', 'Position', [150 120 750 480]);
subplot(2,1,1);
plot(t_ric, P_ric(:,1), 'b', t_ric, P_ric(:,2), 'r', t_ric, P_ric(:,3), 'g', 'LineWidth', 1.4);
legend('p_{11}(t)', 'p_{12}(t)', 'p_{22}(t)', 'Location', 'northwest');
ylabel('Elements of P(t)'); title('Riccati Differential Equation Solution and LQR Gain');
grid on;
subplot(2,1,2);
plot(t_ric, K_ric(:,1), 'b', t_ric, K_ric(:,2), 'r', 'LineWidth', 1.5);
legend('K_1(t)', 'K_2(t)', 'Location', 'northwest');
ylabel('Gain K(t)'); xlabel('Time t (s)'); 
grid on;

% PLOT 3 -> Comparison Open vs Closed Loop
% Errors: y(t) = x(t) - x*(t)
x_star_at_ol = deval(sol_bvp, t_ol)'; x_star_at_ol = x_star_at_ol(:, 1:2);
x_star_at_cl = deval(sol_bvp, t_cl)'; x_star_at_cl = x_star_at_cl(:, 1:2);
err_ol = x_ol - x_star_at_ol;
err_cl = x_cl - x_star_at_cl;
figure('Name', 'Comparison: Open vs Closed Loop', 'Position', [200 80 820 680]);
subplot(3,2,1);
plot(t_nom, x_nom(:,1), 'k--', 'LineWidth', 1.2);
hold on;
plot(t_ol, x_ol(:,1), 'r', 'LineWidth', 1.4);
plot(t_cl, x_cl(:,1), 'b', 'LineWidth', 1.4);
ylabel('Positiont x_1(t)');
legend('Nominal', 'Open Loop', 'Closed Loop', 'Location', 'southeast');
title('System States');
grid on;
subplot(3,2,2);
plot(t_ol, err_ol(:,1), 'r', 'LineWidth', 1.4);
hold on;
plot(t_cl, err_cl(:,1), 'b', 'LineWidth', 1.4);
yline(0, 'k:');
ylabel('Position Error y_1(t)');
title('Deviations from the Optimal Trajectory');
grid on;
subplot(3,2,3);
plot(t_nom, x_nom(:,2), 'k--', 'LineWidth', 1.2);
hold on;
plot(t_ol, x_ol(:,2), 'r', 'LineWidth', 1.4);
plot(t_cl, x_cl(:,2), 'b', 'LineWidth', 1.4);
ylabel('Speed x_2(t)');
grid on;
subplot(3,2,4);
plot(t_ol, err_ol(:,2), 'r', 'LineWidth', 1.4);
hold on;
plot(t_cl, err_cl(:,2), 'b', 'LineWidth', 1.4);
yline(0, 'k:'); ylabel('Speed Error y_2(t)');
grid on;
subplot(3,2,[5 6]);
plot(t_nom, u_nom, 'k--', 'LineWidth', 1.2);
hold on;
plot(t_cl, u_cl, 'b', 'LineWidth', 1.5);
yline(p.Imax, 'r:');
yline(p.Imin, 'r:');
legend('u^*(t) (Open Loop)', 'u^*(t) + v(y) (Closed Loop)', 'Location', 'northeast');
ylabel('Input u(t)');
xlabel('Time t (s)');
ylim([p.Imin-0.5, p.Imax+0.5]);
grid on;

%% Functions

function u = calc_u_opt(x2, lam2, p, use_smooth)
    u_unc = -(p.k4 .* x2 + p.k3 .* lam2) ./ (2 * p.R);
    if use_smooth
        u_mid  = 0.5 * (p.Imax + p.Imin);
        u_half = 0.5 * (p.Imax - p.Imin);
        u = u_mid + u_half .* tanh((u_unc - u_mid) ./ u_half);
    else
        u = min(max(u_unc, p.Imin), p.Imax);
    end
end

function dz = train_bvp_ode(~, z, p, use_smooth)
    x2   = z(2);
    lam1 = z(3);
    lam2 = z(4);
    u = calc_u_opt(x2, lam2, p, use_smooth);
    dz = [x2;
          -p.k1*x2 - p.k2*x2^2 + p.k3*u;
          0;
          -lam1 + (p.k1 + 2*p.k2*x2)*lam2 - p.k4*u];
end

function res = train_bvp_bc(za, zb, p)
    res = [za(1);
           za(2);
           zb(3) - 2*p.c1*(zb(1) - p.x1f);
           zb(4) - 2*p.c2*zb(2)];
end

function u = get_u_star(t, sol_bvp, p)
    tc = min(max(t, 0), p.T);
    z = deval(sol_bvp, tc);
    u = calc_u_opt(z(2), z(4), p, false);
end

function dx = train_ol_ode(t, x, sol_bvp, p)
    u = get_u_star(t, sol_bvp, p);
    dx = [x(2);
          -p.k1*x(2) - p.k2*x(2)^2 + p.k3*u];
end

function dPvec = riccati_ode(t, Pvec, sol_bvp, Q, Rv, p)
    tc = min(max(t, 0), p.T);
    z_star = deval(sol_bvp, tc);
    x2_star = z_star(2);
    A = [0, 1;
         0, -p.k1 - 2*p.k2*x2_star];
    B = [0; p.k3];
    P = [Pvec(1), Pvec(2);
         Pvec(2), Pvec(3)];
    dP = -(A'*P + P*A - P*(B*(1/Rv)*B')*P + Q);
    dPvec = [dP(1,1); dP(1,2); dP(2,2)];
end

function [dx, u] = train_cl_ode(t, x, sol_bvp, t_ric, K_ric, p, apply_sat)
    tc = min(max(t, 0), p.T);
    z_star = deval(sol_bvp, tc);
    x_star = z_star(1:2);
    u_star = calc_u_opt(z_star(2), z_star(4), p, false);
    K = interp1(t_ric, K_ric, tc, 'pchip');
    K = K(:)';
    y = x - x_star;
    v = -K * y;
    u = u_star + v;
    if apply_sat
        u = min(max(u, p.Imin), p.Imax);
    end

    dx = [x(2);
          -p.k1*x(2) - p.k2*x(2)^2 + p.k3*u];
end

function [J, E] = compute_cost(t, x, u, p)
    E = trapz(t, p.k4 .* x(:,2) .* u + p.R .* u.^2);
    term_cost = p.c1 * (x(end,1) - p.x1f)^2 + p.c2 * x(end,2)^2;
    J = term_cost + E;
end