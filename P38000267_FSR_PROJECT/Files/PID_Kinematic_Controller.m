function [X] = PID_Kinematic_Controller(xd, yd, thetad, phi0, dt, L, Tf)

% Outer loop: lateral/heading control
% Inner loop: steering control (phi)
N = length(xd);
t = 0:dt:(N-1)*dt;

% Compute derivatives of the desired trajectory
dxd = gradient(xd, dt);
dyd = gradient(yd, dt);
ddxd = gradient(dxd, dt);
ddyd = gradient(dyd, dt);

% Initialize states, inputs, errors
X = zeros(4,N);
X(:,1) = [xd(1); yd(1); thetad(1); phi0];
U = zeros(2,N);
E = zeros(4,N);
EY = zeros(1,N); % global Y error for plotting

% Initialize memory struct
mem = struct('Ix',0,'dex',0,'delat',0,'deth',0,'dphi',0,...
             'ex_prev',0,'elat_prev',0,'eth_prev',0,'ephi_prev',0);

% Gains in compact form
Kp = diag([0.2, 2.5, 0, 20]);    % proportional gains: [x, lateral, theta, phi]
Ki = diag([0.01, 0, 0, 0]);      % integral gains (only on x)
Kd = diag([0.3, 0.6, 0, 3.0]);   % derivative gains
alpha = 0.1;                     % derivative filter coefficient

for k=1:N-1
    % Feedforward longitudinal velocity & curvature
    vd = hypot(dxd(k),dyd(k));
    kappa = (dxd(k)*ddyd(k) - dyd(k)*ddxd(k)) / max((dxd(k)^2 + dyd(k)^2)^(3/2), 1e-8);
    theta_dot_ff = kappa * vd;
    
    % Lateral error in Frenet frame
    elat = -(X(1,k)-xd(k))*sin(thetad(k)) + (X(2,k)-yd(k))*cos(thetad(k));
    eth = wrapToPi(thetad(k) - X(3,k));
    
    % Outer loop: lateral + heading correction
    theta_dot_corr = theta_dot_ff - (Kp(2,2)*elat + Kd(2,2)*((elat-mem.elat_prev)/dt));
    
    % Desired steering angle (phi)
    phi_des = asin( L*theta_dot_corr/max(vd,1e-6) );
    ephi = wrapToPi(phi_des - X(4,k));
    
    % Derivative filtering
    dex = (xd(k)-X(1,k)-mem.ex_prev)/dt;
    mem.dex = alpha*dex + (1-alpha)*mem.dex;
    delat = (elat - mem.elat_prev)/dt;
    mem.delat = alpha*delat + (1-alpha)*mem.delat;
    dephi = (ephi - mem.ephi_prev)/dt; 
    mem.dphi = alpha*dephi + (1-alpha)*mem.dphi;
    
    % Integrator
    mem.Ix = mem.Ix + (xd(k)-X(1,k))*dt;
    
    % Control commands
    v_cmd = vd + Kp(1,1)*(xd(k)-X(1,k)) + Ki(1,1)*mem.Ix + Kd(1,1)*mem.dex;
    omega_cmd = Kp(4,4)*ephi + Kd(4,4)*mem.dphi;
    
    % Log
    ey = X(2,k) - yd(k); % global Y error
    E(:,k) = [xd(k)-X(1,k); elat; eth; ephi];
    EY(k) = ey;
    U(:,k) = [v_cmd; omega_cmd];
    
    % State integration (Euler)
    dx = vd*cos(X(3,k))*cos(X(4,k));
    dy = vd*sin(X(3,k))*cos(X(4,k));
    dtheta = vd/L*sin(X(4,k));
    dphi = omega_cmd;
    X(:,k+1) = X(:,k) + dt*[dx; dy; dtheta; dphi];
    
    % Update memory
    mem.ex_prev = xd(k)-X(1,k);
    mem.elat_prev = elat;
    mem.eth_prev = eth;
    mem.ephi_prev = ephi;
end

% Output struct
sim.t = t;
sim.X = X;
sim.U = U;
sim.E = E;
sim.EY = EY;
sim.Xd = [xd; yd; thetad];

%% Plots

% Tracking errors
figure('Name','Tracking Errors','NumberTitle','off','Color','w');
sgtitle('Tracking Errors, Steering Angle $\phi$ and Control Inputs - PID', 'FontSize',14, 'Interpreter','latex');
subplot(2,3,1);
plot(t,E(1,:),'LineWidth',1.5,'Color',[0.8500 0.3250 0.0980]);
grid on; xlabel('Time [s]'); ylabel('e_x [m]'); 
xlim([0 Tf]);

subplot(2,3,2);
plot(t,EY,'LineWidth',1.5,'Color',[0.3010 0.7450 0.9330]);
grid on; xlabel('Time [s]'); ylabel('e_y [m]'); 
xlim([0 Tf]);

subplot(2,3,3);
plot(t,E(3,:),'LineWidth',1.5,'Color',[0.4940 0.1840 0.5560]);
grid on; xlabel('Time [s]'); ylabel('e_\theta [rad]'); 
xlim([0 Tf]);

subplot(2,3,4);
plot(t,X(4,:),'LineWidth',1.5,'Color',[0.4660 0.6740 0.1880]);
grid on; xlabel('Time [s]'); ylabel('\phi [rad]'); title('Steering Angle \phi');
xlim([0 Tf]);


% Control inputs
subplot(2,3,5);
plot(t,U(1,:),'b','LineWidth',1.5); grid on; xlabel('Time [s]'); ylabel('v [m/s]');
xlim([0 Tf]);

subplot(2,3,6);
plot(t,U(2,:),'r','LineWidth',1.5); grid on; xlabel('Time [s]'); ylabel('\omega [rad/s]');
xlim([0 Tf]);


% Global Y error
figure('Name','Lateral Error','NumberTitle','off','Color','w');
plot(t,E(2,:),'LineWidth',1.5,'Color',[0.9290 0.6940 0.1250]);
grid on; xlabel('Time [s]'); ylabel('e_{lat} [m]'); title('Lateral Error e_{lat}');
xlim([0 Tf]);


% Trajectory tracking
figure('Name','Trajectory Tracking','NumberTitle','off','Color','w');
plot(xd,yd,'r--','LineWidth',1.5); hold on;
plot(X(1,:),X(2,:),'b--','LineWidth',1);
grid on; axis equal;
xlabel('X [m]'); ylabel('Y [m]');
title('Trajectory Tracking - PID Controller');
legend('Desired trajectory','Actual trajectory','Location','best');

end
