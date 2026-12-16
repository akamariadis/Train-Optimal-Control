clear; clc; close all;

%% LTV omega = 2π && T = 100
w = 2*pi;
T = 100;
B = [0; 1];
Q = eye(2);
Qf = 100 * eye(2);
R = 1;

opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
pT = [Qf(1,1); Qf(1,2); Qf(2,2)];
[t_b, p_b] = ode45(@(t,p) dre_ode(t, p, w, B, Q, R), [T 0], pT, opts);
t_grid = flipud(t_b);
p_grid = flipud(p_b);

% Closed Loop Simulation 
x0 = [1; 1];
[t_cl, x_cl] = ode45(@(t,x) cl_ltv_ode(t, x, w, B, R, t_grid, p_grid), [0 T], x0, opts);
u_cl = zeros(size(t_cl));
for k = 1:length(t_cl)
    pk = interp1(t_grid, p_grid, t_cl(k));
    u_cl(k) = -(pk(2)*x_cl(k,1) + pk(3)*x_cl(k,2));
end

figure('Name', 'LTV (w=2*pi, T=100)');
subplot(3,1,1); 
plot(t_grid, p_grid(:,1), t_grid, p_grid(:,2), t_grid, p_grid(:,3));
legend('p_{11}', 'p_{12}', 'p_{22}'); 
ylabel('P(t)'); xlim([0 10]); 
grid on;
title('Riccati Matrix Elements P(t) (first 10s)');
subplot(3,1,2);
plot(t_cl, x_cl(:,1), 'b', t_cl, x_cl(:,2), 'r', 'LineWidth', 1.2);
legend('x_1(t)', 'x_2(t)'); 
ylabel('Καταστάσεις'); 
xlim([0 15]); 
grid on;
subplot(3,1,3); 
plot(t_cl, u_cl, 'k', 'LineWidth', 1.2);
xlabel('t (s)'); 
ylabel('u(t)');
xlim([0 15]); 
grid on;

%% LTI omega = 0, T = inf
A_lti = [0 1; 0 0];
[K_inf, P_inf] = lqr(A_lti, B, Q, R);
disp('Πίνακας P (ARE):'); disp(P_inf);
disp('Κέρδος K (LQR):'); disp(K_inf);
[t_lti, x_lti] = ode45(@(t,x) (A_lti - B*K_inf)*x, [0 15], x0, opts);
figure('Name', 'LTI (w=0, T=inf)');
plot(t_lti, x_lti(:,1), 'b', t_lti, x_lti(:,2), 'r', 'LineWidth', 1.3);
legend('x_1(t)', 'x_2(t)');
xlabel('t (s)');
ylabel('States');
title('Closed Loop for \omega = 0, T = \infty');
grid on;

function dp = dre_ode(t, p, w, B, Q, R)
P = [p(1) p(2); p(2) p(3)];
A = [0, cos(w*t); sin(w*t), 0];
dP = -(A'*P + P*A - P*(B*(1/R)*B')*P + Q);
dp = [dP(1,1); dP(1,2); dP(2,2)];
end

function dx = cl_ltv_ode(t, x, w, B, R, t_grid, p_grid)
pk = interp1(t_grid, p_grid, t);
P = [pk(1) pk(2); pk(2) pk(3)];
A = [0, cos(w*t); sin(w*t), 0];
u = -(1/R) * B' * P * x;
dx = A*x + B*u;
end