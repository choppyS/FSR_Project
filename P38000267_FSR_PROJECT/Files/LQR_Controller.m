function [x_sim] = LQR_Controller(x_d, y_d, theta_d, t_d, phi0, v0, omega0, A_ltv, B_ltv, N, dt, Tf)
%% ====================
% LQR Controller along trajectory
Q = diag([500 500 200 5 20 0.01]); % State weights
R = diag([0.1 10]);              % Input weights

x_sim = zeros(6,N);
U = zeros(2,N-1);
x_sim(:,1) = [x_d(1); y_d(1); theta_d(1); phi0; v0; omega0];

for i = 1:N-1
    x_err = x_sim(:,i) - [x_d(i); y_d(i); theta_d(i); phi0; v0; omega0];
    % Local LQR at each time step
    [K,~,~] = lqr(squeeze(A_ltv(:,:,i)), squeeze(B_ltv(:,:,i)), Q, R);
    u = -K*x_err;
    U(:,i) = u;
    dx_sim = squeeze(A_ltv(:,:,i))*x_err + squeeze(B_ltv(:,:,i))*u;
    x_sim(:,i+1) = x_sim(:,i) + dx_sim*dt;
end

%% ====================
% Plot Trajectory
figure('Name','Trajectory Tracking','Color','w');
plot(x_d, y_d,'r--','LineWidth',1.5); hold on;
plot(x_sim(1,:), x_sim(2,:),'b--','LineWidth',1.5);
axis equal; grid on;
xlabel('x [m]'); ylabel('y [m]');
legend('Desired','Simulated','Location','best');
title('Car-Like Robot Trajectory Tracking - LQR');

%% ====================
% Unified plot: Errors, Steering, and Inputs
figure('Name','Tracking Errors, \phi and Control Inputs','Color','w');
sgtitle('Tracking Errors, Steering Angle $\phi$ and Control Inputs - LQR', 'Interpreter','latex')

% 1) x error
subplot(2,3,1);
plot(t_d, x_d - x_sim(1,:), 'LineWidth',1.5, 'Color',[0.8500 0.3250 0.0980]);
xlabel("Time [s]")
ylabel('$e_x$ [m]', 'Interpreter','latex');
grid on; xlim([0 Tf]);

% 2) y error
subplot(2,3,2);
plot(t_d, y_d - x_sim(2,:), 'LineWidth',1.5, 'Color',[0.9290 0.6940 0.1250]);
xlabel("Time [s]")
ylabel('$e_y$ [m]', 'Interpreter','latex');
grid on; xlim([0 Tf]);

% 3) theta error
subplot(2,3,3);
plot(t_d, theta_d - x_sim(3,:), 'LineWidth',1.5, 'Color',[0.4940 0.1840 0.5560]);
xlabel("Time [s]")
ylabel('$e_\theta$ [rad]', 'Interpreter','latex');
grid on; xlim([0 Tf]);

% 4) Steering angle phi
subplot(2,3,4);
plot(t_d, x_sim(4,:), 'LineWidth',1.5, 'Color',[0 0.4470 0.7410]);
xlabel("Time [s]")
ylabel('$\phi$ [rad]', 'Interpreter','latex');
grid on; xlim([0 Tf]);

% 5) Longitudinal velocity input v
subplot(2,3,5);
plot(t_d(1:end-1), U(1,:), 'b', 'LineWidth',1.5);
xlabel("Time [s]")
ylabel('$v$ [m/s]', 'Interpreter','latex');
grid on; xlim([0 Tf]);

% 6) Yaw rate input omega
subplot(2,3,6);
plot(t_d(1:end-1), U(2,:), 'r', 'LineWidth',1.5);
ylabel('$\omega$ [rad/s]', 'Interpreter','latex');
xlabel('Time [s]');
grid on; xlim([0 Tf]);

end