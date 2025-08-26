function ref = flower_desired_trajectory(A, k, omega, dt)
    % FLOWER_DESIRED_TRAJECTORY Generates a "flower" (rose curve) reference path
    % that completes exactly one cycle and returns to the starting point.

    % Determine the total angle to close the flower
    if mod(k,2)==1
        theta_end = pi;      % odd k closes after pi
    else
        theta_end = 2*pi;    % even k closes after 2*pi
    end

    % Compute total simulation time to complete one flower
    Tf = theta_end / omega;

    % Path configuration
    cfg.A = A;
    cfg.k = k;
    cfg.omega = omega;
    cfg.Tf = Tf;
    cfg.dt = dt;

    % Generate trajectory
    ref = make_flower(cfg);

    % --- Plot XY Path ---
    figure('Name','Flower Path','NumberTitle','off','Color','w');
    plot(ref.x, ref.y, 'y', 'LineWidth', 1.5);
    grid on; axis equal;
    xlabel('x [m]'); 
    ylabel('y [m]');
    title('Reference Trajectory - Flower Path (Rose Curve)');
    
    % --- Plot Reference Variables over Time ---
    figure('Name','Reference Trajectory','NumberTitle','off','Color','w');
    
    subplot(3,1,1);
    plot(ref.t, ref.x, 'b', 'LineWidth', 1.5);
    grid on;
    ylabel('x_d [m]');
    xlim([0 Tf]);
    title('Reference X Position');
    
    subplot(3,1,2);
    plot(ref.t, ref.y, 'g', 'LineWidth', 1.5);
    grid on;
    ylabel('y_d [m]');
    xlim([0 Tf]);
    title('Reference Y Position');
    
    subplot(3,1,3);
    plot(ref.t, ref.theta, 'm', 'LineWidth', 1.5);
    grid on;
    ylabel('\theta_d [rad]');
    xlim([0 Tf]);
    xlabel('Time [s]');
    title('Reference Heading \theta_d');
end

function ref = make_flower(cfg)
    % MAKE_FLOWER Generates the rose curve positions and heading

    % Time vector
    t = 0:cfg.dt:cfg.Tf;

    % Rose curve equations
    r = cfg.A * cos(cfg.k * cfg.omega * t);
    x = r .* cos(cfg.omega * t);
    y = r .* sin(cfg.omega * t);

    % Compute derivatives to get heading
    dx = gradient(x, cfg.dt);
    dy = gradient(y, cfg.dt);
    theta = atan2(dy, dx);

    % Output struct
    ref.t = t;
    ref.x = x;
    ref.y = y;
    ref.theta = theta;
end
