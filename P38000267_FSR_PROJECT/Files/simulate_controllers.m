function simulate_controllers(x_ref, y_ref, X, Y, t, filename, scale)
% SIMULATE_CONTROLLERS Create a video with 4 subplots of trajectory tracking
%
% INPUT:
%   x_ref, y_ref : desired trajectory
%   X, Y         : cell arrays {x1,x2,x3,x4}, {y1,y2,y3,y4}
%   t            : time vector
%   filename     : name of the output video file (e.g. 'simulation.avi')
%   scale        : scaling factor for car size

    if nargin < 7
        scale = 1; % default car scale
    end

    % --- setup video ---
    v = VideoWriter(filename);
    v.FrameRate = 60; % faster video
    open(v);

    % --- create full-screen figure ---
    fig = figure('Units','normalized','OuterPosition',[0 0 1 1]);
    titles = {'LQR Controller','AMPC Controller','PID Controller','I/O Linearization Controller'};
    colors = {'b','g','m','k'};
    
    % --- initialize subplots and graphics handles ---
    for i = 1:4
        ax(i) = subplot(2,2,i);
        hold(ax(i), 'on'); grid(ax(i), 'on'); axis(ax(i), 'equal');
        
        % plot desired trajectory
        plot(ax(i), x_ref, y_ref, 'r--','LineWidth',1.5);
        
        % plot actual trajectory (initially empty)
        h_traj{i} = plot(ax(i), NaN, NaN, colors{i},'LineWidth',1.5);
        
        % car symbol (patch, initially hidden)
        h_car{i} = fill(ax(i), NaN, NaN, colors{i}, 'FaceAlpha',0.8);
        
        title(ax(i), titles{i})
        xlabel(ax(i), 'x [m]')
        ylabel(ax(i), 'y [m]')
    end
    
    % --- extend axes limits for wider view ---
    allX = [x_ref, X{1}, X{2}, X{3}, X{4}];
    allY = [y_ref, Y{1}, Y{2}, Y{3}, Y{4}];
    margin = 2;
    for i = 1:4
        xlim(ax(i), [min(allX)-margin, max(allX)+margin])
        ylim(ax(i), [min(allY)-margin, max(allY)+margin])
    end
    
    % --- animation loop ---
    step = 2; % skip frames to speed up animation
    for k = 2:step:length(t)
        for i = 1:4
            % update trajectory
            set(h_traj{i}, 'XData', X{i}(1:k), 'YData', Y{i}(1:k));
            
            % update car rectangle
            theta = atan2(Y{i}(k)-Y{i}(k-1), X{i}(k)-X{i}(k-1));
            [px, py] = car_rectangle(X{i}(k), Y{i}(k), theta, scale);
            set(h_car{i}, 'XData', px, 'YData', py);
        end
        
        drawnow;
        frame = getframe(fig);
        writeVideo(v, frame);
    end
    
    close(v);
    disp(['Video saved as: ' filename])
end

% --- auxiliary function for car rectangle ---
function [px, py] = car_rectangle(x, y, theta, scale)
% CAR_RECTANGLE Generate rectangle coordinates for a car
%
% INPUT:
%   x, y   : position of the car
%   theta  : heading angle [rad]
%   scale  : scaling factor for car size
%
% OUTPUT:
%   px, py : rectangle coordinates

    if nargin < 4
        scale = 1; % default scale
    end

    L = 0.4 * scale; % car length
    W = 0.2 * scale; % car width

    % rectangle centered at (0,0)
    pts = [ L/2,  W/2;
            L/2, -W/2;
           -L/2, -W/2;
           -L/2,  W/2]';
    
    % rotation
    R = [cos(theta) -sin(theta);
         sin(theta)  cos(theta)];
    pts = R*pts;
    
    % translation
    pts(1,:) = pts(1,:) + x;
    pts(2,:) = pts(2,:) + y;
    
    px = pts(1,:);
    py = pts(2,:);
end
