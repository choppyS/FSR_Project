%% Main Script: LTV Car-Like Robot Tracking (Flower trajectory)
clear; clc; close all;

%% ====================
% Trajectory Parameters
A_ref     = 200;   % Petal amplitude [m]
k_ref     = 2;     % Number of petals
omega_ref = 0.05;  % Angular speed [rad/s]
dt    = 0.02;      % Time step [s]

% Bicycle dynamic parameters
m  = 1;       % Mass [kg]
Iz = 0.1;     % Inertia [kg*m^2]
l  = 0.3;     % Wheelbase [m]
phi0   = 0.0; % Nominal steering angle [rad]
v0     = 1.0; % Nominal velocity [m/s]
omega0 = 0.0; % Nominal yaw rate [rad/s]

%% ====================
% Generate Desired Trajectory

% Tf = Total simulation time [s]
Tf = (2*pi/omega_ref);   % one full cycle

ref = flower_desired_trajectory(A_ref, k_ref, omega_ref, dt);
x_d     = ref.x;
y_d     = ref.y;
theta_d = ref.theta;
t_d     = ref.t;
N       = length(t_d);

%% ====================
% Symbolic LTV Model
syms x y theta phi v omega a1 a2 real
x_vec = [x; y; theta; phi; v; omega];
u_vec = [a1; a2];

% Bicycle dynamics
dx     = v*cos(theta)*cos(phi);
dy     = v*sin(theta)*cos(phi);
dtheta = v/l * sin(phi);
dphi   = omega;
dv     = 2*(cos(phi)*sin(phi)*(Iz/l^2 - m)*dphi*v)/(m*(cos(phi)^2*cos(theta)^2 + sin(phi)^2*sin(theta)^2) + Iz/l^2*sin(phi)^2) + a1;
domega = a2;

f = [dx; dy; dtheta; dphi; dv; domega];
g = [0 0; 0 0; 0 0; 0 0; 1 0; 0 1];

% Symbolic linearization
A_sym = jacobian(f, x_vec);
B_sym = g;

%% ====================
% Evaluate continuous and discrete LTV along the trajectory
A_ltv = zeros(6,6,N);
B_ltv = zeros(6,2,N);

nx = size(A_ltv,1);
nu = size(B_ltv,2);
Nsim = size(A_ltv,3);
A_d = zeros(nx,nx,Nsim);
B_d = zeros(nx,nu,Nsim);

for i = 1:N
    subs_vals = [x_d(i); y_d(i); theta_d(i); phi0; v0; omega0];
    A_ltv(:,:,i) = double(subs(A_sym, x_vec, subs_vals));
    B_ltv(:,:,i) = double(subs(B_sym, x_vec, subs_vals));
    A_d(:,:,i) = eye(nx) + A_ltv(:,:,i)*dt;
    B_d(:,:,i) = B_ltv(:,:,i)*dt;

end


%% ====================
% Interpolation-based functions for A(t) and B(t) using A_ltv and B_ltv
A_interp = @(t) interp1(t_d, reshape(permute(A_ltv, [3 1 2]), N, []), ...
                        t, 'linear', 'extrap');
B_interp = @(t) interp1(t_d, reshape(permute(B_ltv, [3 1 2]), N, []), ...
                        t, 'linear', 'extrap');

% Functions that return A(t) and B(t) as matrices (not vectors)
A = @(t) reshape(A_interp(t), 6, 6);
B = @(t) reshape(B_interp(t), 6, 2);

% Controllability parameters
t0 = t_d(1);
t1 = t_d(end);
n  = size(A_ltv, 1);

% Integrate the state-transition matrix: dΦ/dt = A(t)*Φ,  Φ(t0) = I
odefun = @(t, Xvec) reshape(A(t) * reshape(Xvec, n, n), n*n, 1);
X0     = reshape(eye(n), n*n, 1);

% Time grid for integration
ts = linspace(t0, t1, 400);

% Numerical integration of the state-transition matrix
[~, Xsol] = ode45(odefun, ts, X0);

% Reconstruct Φ(t, t0) from the integrated result
Phi_t_t0 = zeros(n, n, numel(ts));
for k = 1:numel(ts)
    Phi_t_t0(:,:,k) = reshape(Xsol(k,:)', n, n);
end

% Compute the controllability Gramian:
%    W(t0, t1) = ∫[t0,t1] Φ(t1, τ) B(τ) B(τ)^T Φ(t1, τ)^T dτ
Phi_t1_t0 = Phi_t_t0(:,:,end);
W = zeros(n);

for k = 1:numel(ts)
    Phi_tau_t0 = Phi_t_t0(:,:,k);
    Phi_t1_tau = Phi_t1_t0 / Phi_tau_t0; % more stable than inv()
    Bt = B(ts(k));

    integrand = Phi_t1_tau * Bt * (Bt') * (Phi_t1_tau');

    % Trapezoidal integration weights
    if k == 1 || k == numel(ts)
        w = 0.5;
    else
        w = 1;
    end

    W = W + integrand * w;
end

% Scale by the time step
W = W * (ts(2) - ts(1));


% Controllability evaluation
rankW = rank(W);
eigW  = eig(W);

fprintf('rank(W) = %d out of %d\n', rankW, n);
disp('Gramian eigenvalues:');
disp(eigW);

if rankW == n
    disp(' The system is controllable over [t0, t1]');
else
    disp(' The system is NOT fully controllable over [t0, t1]');
end


%% ====================
% Controller Choice

% controller_type = 1  -> LQR
% controller_type = 2  -> Adaptive MPC
% controller_type = 3  -> PID
% controller_type = 4  -> I/O Linearization
% controller_type = 5  -> Generation of Video Simulation 
controller_type = 1;


switch controller_type
    case 1
        LQR_Controller(x_d, y_d, theta_d, t_d, phi0, v0, omega0, A_ltv, B_ltv, N, dt, Tf)
    case 2
        MPC_Controller(x_d, y_d, theta_d, phi0, v0, omega0, A_d, B_d, dt, Tf)
    case 3
        PID_Kinematic_Controller(x_d, y_d, theta_d, phi0, dt, l, Tf)
    case 4
        IO_Linearization_Controller(x_d, y_d, theta_d, phi0, v0, omega0, l, dt, Tf)
    case 5
        xy_LQR = LQR_Controller(x_d, y_d, theta_d, t_d, phi0, v0, omega0, A_ltv, B_ltv, N, dt, Tf);
        xy_MPC = MPC_Controller(x_d, y_d, theta_d, phi0, v0, omega0, A_d, B_d, dt, Tf);
        xy_PID = PID_Kinematic_Controller(x_d, y_d, theta_d, phi0, dt, l, Tf);
        [x_IO, y_IO] = IO_Linearization_Controller(x_d, y_d, theta_d, phi0, v0, omega0, l, dt, Tf);

        X_sim = {xy_LQR(1,:), xy_MPC(1,:), xy_PID(1,:), x_IO};
        Y_sim = {xy_LQR(2,:), xy_MPC(2,:), xy_PID(2,:), y_IO};
        simulate_controllers(x_d, y_d, X_sim, Y_sim, t_d, 'controllers_simulation.avi', 100)
end
