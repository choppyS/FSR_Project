function [x,y] = IO_Linearization_Controller(x_des, y_des, theta_des, phi0, v0, omega0, l, dt, Tf)
% IO_Linearization_Controller - I/O Linearization

N = length(x_des); 

% Parameters
Kp = 6;
Kd = 5;
b = 0.6; % distance from rear wheel to point B
a_max = 5;
a_min = -5;
omega_max = 1;
omega_min = -1;

% Initialize state vectors
x = zeros(1,N);
y = zeros(1,N);
theta = zeros(1,N);
phi = zeros(1,N); 
v = zeros(1,N);
omega = zeros(1,N);

x(1)=x_des(1);
y(1)=y_des(1);
theta(1)=theta_des(1);
phi(1)=phi0;
v(1)=v0;
omega(1)=omega0;

u_log = zeros(2,N-1);  % real control inputs [a; omega]
error_log = zeros(3,N); % tracking errors [ex; ey; e_theta]

% Compute derivatives of desired trajectory
dx_des = gradient(x_des, dt);
dy_des = gradient(y_des, dt);
ddx_des = gradient(dx_des, dt);
ddy_des = gradient(dy_des, dt);

for k = 1:N-1
    % Rotation and transformation matrices
    R = [cos(theta(k)) -sin(theta(k));
         sin(theta(k))  cos(theta(k))];
    A = [cos(phi(k)) , -v(k)*sin(phi(k));
         (b/l)*sin(phi(k)), (b/l)*v(k)*cos(phi(k))];
    P = [ (b/l)*v(k)^2 * sin(phi(k))^2;
         -(1/l)*v(k)^2 * sin(phi(k))*cos(phi(k)) ];
    
    % --- Tracking errors
    ex = x_des(k) - x(k);
    ey = y_des(k) - y(k);
    e_theta = theta_des(k) - theta(k);
    error_log(:,k) = [ex; ey; e_theta];
    
    % --- Virtual inputs for I/O linearization
    u1 = ddx_des(k) + Kd*(dx_des(k) - v(k)*cos(theta(k))*cos(phi(k))) + Kp*ex;
    u2 = ddy_des(k) + Kd*(dy_des(k) - v(k)*sin(theta(k))*cos(phi(k))) + Kp*ey;
    gamma = [u1; u2];
    
    % --- Compute real control inputs [a; omega]
    epsA = 1e-6;
    a_omega = (A + epsA*eye(2)) \ (R' * (gamma + R*P));

    a_omega(1) = saturate(a_omega(1), a_min, a_max);
    a_omega(2) = saturate(a_omega(2), omega_min, omega_max);

    a = a_omega(1);
    omega(k) = a_omega(2);
    u_log(:,k) = a_omega;
    
    % Integrate states
    x(k+1) = x(k) + v(k)*cos(theta(k))*cos(phi(k))*dt;
    y(k+1) = y(k) + v(k)*sin(theta(k))*cos(phi(k))*dt;
    theta(k+1) = theta(k) + (v(k)/l)*sin(phi(k))*dt;
    phi(k+1) = phi(k) + omega(k)*dt;
    v(k+1) = v(k) + a*dt;
end


%% PLOTS
t = 0:dt:(N-1)*dt;

% Figure with Subplots
figure('Name','I/O Linearization Results','NumberTitle','off');

subplot(2,3,1);
plot(t, error_log(1,:), 'r','LineWidth',1.5);
ylabel('$e_x$ [m]','Interpreter','latex'); xlabel('Time [s]'); grid on; title('Tracking Error $e_x$','Interpreter','latex');
xlim([0 Tf]);

subplot(2,3,2);
plot(t, error_log(2,:), 'b','LineWidth',1.5);
ylabel('$e_y$ [m]','Interpreter','latex'); xlabel('Time [s]'); grid on; title('Tracking Error $e_y$','Interpreter','latex');
xlim([0 Tf]);

subplot(2,3,3);
plot(t, phi, 'k','LineWidth',1.5);
ylabel('$\phi$ [rad]','Interpreter','latex'); xlabel('Time [s]'); grid on; title('Steering Angle $\phi$','Interpreter','latex');
xlim([0 Tf]);

subplot(2,3,4);
plot(t(1:end-1), u_log(1,:), 'r','LineWidth',1.5);
ylabel('$a$ [m/s$^2$]','Interpreter','latex'); xlabel('Time [s]'); grid on; title('Control Input $a$','Interpreter','latex');
xlim([0 Tf]);

subplot(2,3,5);
plot(t(1:end-1), u_log(2,:), 'b','LineWidth',1.5);
ylabel('$\omega$ [rad/s]','Interpreter','latex'); xlabel('Time [s]'); grid on; title('Control Input $\omega$','Interpreter','latex');
xlim([0 Tf]);

subplot(2,3,6);
plot(x_des, y_des,'r--','LineWidth',1.5); hold on;
plot(x, y,'b--','LineWidth',1.5);
xlabel('x [m]'); ylabel('y [m]'); grid on;
legend('Desired','Actual','Location','Best');
title('Trajectory Tracking','Interpreter','latex');


sgtitle('I/O Linearization Controller - Results','Interpreter','latex');


end


function u_sat = saturate(u, u_min, u_max)
    u_sat = min(max(u, u_min), u_max);
end
