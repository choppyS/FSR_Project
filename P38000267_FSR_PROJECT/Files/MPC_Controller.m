function [q_log] = MPC_Controller(xd, yd, thetad, phi0, v0, omega0, A_lin, B_lin, dt, Tf)
% MPC tracking for LTV linearized Car-Like Robot around a trajectory

%% PARAMETERS
Np = 18;        % Prediction horizon
Nc = 3;         % Control horizon
nx = 6;
nu = 2;
Ts = dt;
Nsim = length(xd);
B_const = B_lin(:,:,1);

% Cost matrices
Q = diag([2000 2000 50 1 1.5 1.5]);    % tracking weights
R = 1e-4*eye(nu);                      % input penalty

% Initialize state
q = [xd(1); yd(1); thetad(1); phi0; v0; omega0];
q_log = zeros(nx,Nsim);
q_log(:,1) = q;
u_applied = zeros(nu,Nsim-1);

% Options for quadprog
options = optimoptions('quadprog','Display','off');

% Ensure trajectories are row vectors
xd = xd(:)';
yd = yd(:)';
thetad = thetad(:)';

%% MAIN LOOP
for k = 1:Nsim-1
    % Build reference over horizon
    len_horizon = min(Np, Nsim-k);
    q_ref = [ xd(k:k+len_horizon-1);
              yd(k:k+len_horizon-1);
              thetad(k:k+len_horizon-1);
              repmat(phi0,1,len_horizon);
              repmat(v0,1,len_horizon);
              repmat(omega0,1,len_horizon)];
    if len_horizon < Np
        q_ref = [q_ref, repmat(q_ref(:,end),1,Np-len_horizon)];
    end
    q_ref_vec = q_ref(:);


    % Extract LTV A matrices along horizon
    A_seq = zeros(nx,nx,Np);
    for i = 1:Np
        idxA = min(k+i-1,Nsim-1);
        A_seq(:,:,i) = A_lin(:,:,idxA);
    end


    % Build prediction matrices
    [Phi, Gamma] = build_LTV_matrices(A_seq, B_const, Np, Nc);

    % Quadratic cost function
    Qbar = kron(eye(Np),Q);
    Rbar = kron(eye(Nc),R);
    H = Gamma'*Qbar*Gamma + Rbar;
    H = (H + H')/2;  % symmetrize
    f = Gamma'*Qbar*(Phi*q - q_ref_vec);

    % Solve QP
    U = quadprog(H,f,[],[],[],[],[],[],[],options);

    % Apply first input and log
    u = U(1:nu);
    q = A_lin(:,:,k)*q + B_const*u;
    q_log(:,k+1) = q;
    u_applied(:,k) = u;
end


%% PLOTS
t = (0:Nsim-1)*Ts;

% Trajectory Tracking
figure('Name','Trajectory Tracking','Color','w'); hold on;
plot(xd, yd, 'r--', 'LineWidth',2, 'DisplayName','Desired Trajectory');
plot(q_log(1,:), q_log(2,:), 'b--', 'LineWidth',2, 'DisplayName','Tracked Trajectory');
xlabel('$x\ [\mathrm{m}]$', 'Interpreter','latex', 'FontSize',12);
ylabel('$y\ [\mathrm{m}]$', 'Interpreter','latex', 'FontSize',12);
title('Trajectory Tracking - Adaptive MPC', 'FontSize',14, 'Interpreter','latex');
legend('Location','best'); grid on; axis equal;

% Tracking Errors including steering angle phi
figure('Name','Tracking Errors','Color','w');
sgtitle('Tracking Errors, Steering Angle $\phi$ and Control Inputs - Adaptive MPC', 'FontSize',14, 'Interpreter','latex');
subplot(2,3,1);
plot(t, xd - q_log(1,:), 'LineWidth',1.5, 'Color',[0.8500 0.3250 0.0980]);
ylabel('$e_x\ [\mathrm{m}]$', 'Interpreter','latex', 'FontSize',12);
xlim([0 Tf]);
grid on;

subplot(2,3,2);
plot(t, yd - q_log(2,:), 'LineWidth',1.5, 'Color',[0.4660 0.6740 0.1880]);
ylabel('$e_y\ [\mathrm{m}]$', 'Interpreter','latex', 'FontSize',12); grid on;
xlim([0 Tf]);

subplot(2,3,3);
plot(t, thetad - q_log(3,:), 'LineWidth',1.5, 'Color',[0.0000 0.4470 0.7410]);
ylabel('$e_\theta\ [\mathrm{rad}]$', 'Interpreter','latex', 'FontSize',12);
xlim([0 Tf]);
xlabel('$t\ [\mathrm{s}]$', 'Interpreter','latex', 'FontSize',12); grid on;

subplot(2,3,4);
plot(t, q_log(4,:), 'LineWidth',1.5, 'Color',[0.6350 0.0780 0.1840]);
ylabel('$\phi\ [\mathrm{rad}]$', 'Interpreter','latex', 'FontSize',12);
xlim([0 Tf]);
xlabel('$t\ [\mathrm{s}]$', 'Interpreter','latex', 'FontSize',12); grid on;


% Control Inputs
subplot(2,3,5);
stairs(t(1:end-1), u_applied(1,:), 'LineWidth',1.5, 'Color',[0.8500 0.3250 0.0980]);
ylabel('$a_1\ [\mathrm{m/s^2}]$', 'Interpreter','latex', 'FontSize',12);
xlim([0 Tf]);
grid on;

subplot(2,3,6);
stairs(t(1:end-1), u_applied(2,:), 'LineWidth',1.5, 'Color',[0.0000 0.4470 0.7410]);
ylabel('$a_2\ [\mathrm{rad/s^2}]$', 'Interpreter','latex', 'FontSize',12);
xlim([0 Tf]);
xlabel('$t\ [\mathrm{s}]$', 'Interpreter','latex', 'FontSize',12); grid on;

end

%% Build LTV prediction matrices
function [Phi, Gamma] = build_LTV_matrices(A_seq,B,Np,Nc)
nx = size(A_seq,1);
nu = size(B,2);

Phi = zeros(nx*Np,nx);
Gamma = zeros(nx*Np,nu*Nc);

for i = 1:Np
    % Phi step i
    Phi_block = eye(nx);
    for j = 1:i
        Phi_block = A_seq(:,:,j) * Phi_block;
    end
    Phi((i-1)*nx+1:i*nx,:) = Phi_block;

    % Gamma step i
    for j = 1:min(i,Nc)
        Aprod = eye(nx);
        for m = j:i-1
            Aprod = A_seq(:,:,m) * Aprod;
        end
        Gamma((i-1)*nx+1:i*nx,(j-1)*nu+1:j*nu) = Aprod * B;
    end
end
end
