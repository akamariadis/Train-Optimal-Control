clear;
close all;
clc;

A = [0 1; 2 3];
B = [4; 5];
Qf = diag([5, 8]);
xd = [10; 0];
T = 10;
x0 = [0; -1];
yT = [Qf(1,1); Qf(1,2); Qf(2,2); -Qf(1,1)*xd(1); -Qf(2,2)*xd(2)];
opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-11);
[t_back, y_back] = ode45(@(t,y) sweep_ode(t, y, A, B), [T 0], yT, opts);
t_grid = flipud(t_back);
y_grid = flipud(y_back);
[t_sol, x_sol] = ode45(@(t,x) state_ode(t, x, A, B, t_grid, y_grid), [0 T], x0, opts);
u_sol = zeros(size(t_sol)); % Optimal Input -> u*(t)
for k = 1:length(t_sol)
    yk = interp1(t_grid, y_grid, t_sol(k));
    P = [yk(1) yk(2); yk(2) yk(3)];
    s = [yk(4); yk(5)];
    u_sol(k) = -B' * (P * x_sol(k,:)' + s);
end

fprintf('Final State x1(10) = %.4f, x2(10) = %.4f\n', x_sol(end,1), x_sol(end,2));

figure;
subplot(2,1,1);
plot(t_sol, x_sol(:,1), 'b', t_sol, x_sol(:,2), 'r', 'LineWidth', 1.3);
legend('x_1(t)', 'x_2(t)');
ylabel('States'); 
grid on; 
title('Optimal Trajectory');
subplot(2,1,2); 
plot(t_sol, u_sol, 'k', 'LineWidth', 1.3);
xlabel('t (s)'); 
ylabel('u^*(t)');
grid on;

function dy = sweep_ode(~, y, A, B)
P = [y(1) y(2); y(2) y(3)];
s = [y(4); y(5)];
dP = -(A'*P + P*A - P*(B*B')*P);
ds = -(A - (B*B')*P)' * s;
dy = [dP(1,1); dP(1,2); dP(2,2); ds(1); ds(2)];
end

function dx = state_ode(t, x, A, B, t_grid, y_grid)
yk = interp1(t_grid, y_grid, t);
P = [yk(1) yk(2); yk(2) yk(3)];
s = [yk(4); yk(5)];
u = -B' * (P*x + s);
dx = A*x + B*u;
end