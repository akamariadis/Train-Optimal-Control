clear;
close all;
clc;

dt = 1e-3;
t = 0:dt:3;
N = length(t);
x0 = [-1; 0];

% Simulate for b = 1 && b = 1.02
b_vals = [1.0, 1.02];

for idx = 1:2
    b = b_vals(idx);
    x_ol = zeros(2, N); x_ol(:,1) = x0;
    x_cl = zeros(2, N); x_cl(:,1) = x0;
    u_ol = zeros(1, N);
    u_cl = zeros(1, N);
    for k = 1:N-1
        % Open Loop
        if t(k) < 1 
            u1 = 1;
        elseif t(k) <= 2
            u1 = -1;
        else
            u1 = 0;
        end
        u_ol(k) = u1;
        x_ol(:,k+1) = rk4_step(@(x,u) [x(2); b*u], x_ol(:,k), u1, dt);

        % Closed Loop
        x = x_cl(:,k);
        s = x(1) + 0.5 * x(2) * abs(x(2));
        if norm(x) < 1e-4
            u2 = 0;
        elseif s > 0 || (s == 0 && x(2) > 0)
            u2 = -1;
        else
            u2 = 1;
        end
        u_cl(k) = u2;
        x_cl(:,k+1) = rk4_step(@(x,u) [x(2); b*u], x_cl(:,k), u2, dt);
    end

    figure('Name', sprintf('b = %.2f', b));
    subplot(3,1,1);
    plot(t, x_ol(1,:), 'b', t, x_cl(1,:), 'r--', 'LineWidth', 1.2);
    ylabel('x_1(t)');
    legend('Open Loop', 'Closed Loop');
    grid on;
    title(sprintf('Response for b = %.2f', b));
    subplot(3,1,2); 
    plot(t, x_ol(2,:), 'b', t, x_cl(2,:), 'r--', 'LineWidth', 1.2);
    ylabel('x_2(t)');
    grid on;
    subplot(3,1,3); 
    plot(t, u_ol, 'b', t, u_cl, 'r--', 'LineWidth', 1.2);
    ylabel('u(t)'); 
    xlabel('t (s)'); 
    ylim([-1.2 1.2]); 
    grid on;
end

function x_next = rk4_step(f, x, u, dt)
k1 = f(x, u);
k2 = f(x + 0.5*dt*k1, u);
k3 = f(x + 0.5*dt*k2, u);
k4 = f(x + dt*k3, u);
x_next = x + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
end