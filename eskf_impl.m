function [q_est, bias_est,P_out,K_out,dtheta_acc_deg,dtheta_heading_deg,dtheta_gyro_step_deg] = eskf_impl(acc, gyro, Q_theta_x, Q_theta_y, Q_theta_z, T, V_mag, Q_bias_x, Q_bias_y, Q_bias_z, vertebra_n)
%#codegen

% function called from the simulink model
% moved to external .m file so anyone without a Matlab license can open it
%
% input: acceleration & gyroscope readings in IMU frame, process noise roll & pitch, yaw, time
% output: current orientation in hamiltonian convention, i.e., rotates a
% point from local IMU to global world frame
% step /sec, process noise of bias roll & pitch, yaw
% frame convention, dummy magnetometer: initial IMU X points north
north = [1 0 0]';
east = [0 1 0]';
down = [0 0 1]';
up = -down;
%% Parameters
% For Aachen https://www.ptb.de/cms/en/ptb/fachabteilungen/abt1/fb-11/fb-11-sis/g-extractor.html
g = 9.81085;

% Calibration by mearuing IMU on flat plane. Bias neglible for relative motion.
% V is the measurment noise (commonly called R, which is the rotaiton
% matrix for q).
% Variances have been estiamted using a static experiment on a flat table
if vertebra_n == 1
    V_acc = [8.912672572214724e-05;	1.168783208960585e-04;	1.150851087009277e-04];
    acc_bias = [-0.279653080406147;	9.722667398480398-g;	-0.065974329623361];
else
    V_acc = [1.144457992758922e-04;	9.480198803297953e-05;	1.340547947140672e-04];
    acc_bias = [-0.037802851071306;	9.704162614160312-g;	0.337088558415916];
end

V = diag([V_acc; V_mag; V_mag; V_mag]);
Q = diag([Q_theta_x, Q_theta_y, Q_theta_z, Q_bias_x, Q_bias_y, Q_bias_z]);

%% Persistent state variables
% Covariance of the error state
persistent P;
if isempty(P)
  P = diag([0,0,0,0,0,0]); % Change for warm start
end
persistent q;
if isempty(q)
  % approximately flipped 90º about x axis relative to NED
  q = quaternion(eul2quat([0,0,-pi/2],'ZYX'));
end
persistent theta_err;
if isempty(theta_err)
  theta_err = zeros(3,1);
end
persistent bias;
if isempty(bias)
    if vertebra_n == 1
        bias = [0.001828935692026;	0.002555525539606;	0.000226529478022];
    else
        bias= [0.005110046740849;	-0.002984087907677;	0.007389419660224];
    end
end
persistent bias_err;
if isempty(bias_err)
  bias_err = zeros(3,1);
end

%% Prediction
% Sola (115), Matlabs rotmat(q, "point") and other quaternion functions
R_imu2world = rotmat(q, "point");

% Sola, kinematics (260c) &  (198)
% Conveniently local frame since measurements are in this frame
omega_delta_local = (gyro - bias) * T;
% rotvec implements the exponential map
q_delta_local = quaternion(omega_delta_local', "rotvec");
q_pred = normalize(q * q_delta_local);

% Sola (310c)
theta_err = theta_err - R_imu2world * (bias_err) * T;

% Jacobian of f() with respect to the errors, Sola (311)
Fx = [ eye(3),   -R_imu2world * T;
  zeros(3), eye(3)];
% Jacobian of f() with respect to the perturbations, Sola (312)
Fi = eye(6);

x_err = [theta_err; bias_err];
% Covariance prediction of the error state
P = Fx * P * Fx' + Fi * Q * Fi';

%% Observation - use predicted values
% Great resource with slightly different conventions: https://thepoorengineer.com/en/ekf-impl/
% Passive rotation = 'frame' in Matlab
R_world2imu = rotmat(q_pred, "frame");
% Transform gravitation vector to IMU body frame, force points down, acceleration up
% Measurement is gravity + acceleormeter bias
h_g = R_world2imu * g * up + acc_bias;
% Reference north in global frame
h_mag = R_world2imu * north;

%% Virtual magnetometer measurement
% Idea: the filter's innovation should change only the rotation component in the horizontal plane of the global frame
% R_imu2world * (virtual_mag - h_mag) = R_plane * north
% Assemble R_plane by calculating the basis vectors
north_rot = R_imu2world * north;
north_plane = normalize(north_rot - dot(north_rot, down) * down, 'norm', 2);
east_plane = normalize(cross(down, north_plane), 'norm', 2);
R_plane = ...
  [north_plane';
  east_plane';
  down'];
% formula from the idea above rearranged for the virtual measurement
virtual_mag = h_mag - R_world2imu * R_plane * north;

%% Measurement jacobian
[qw,qx,qy,qz] = parts(q_pred);
% up vector -> only 3rd column of R relevant, get sign right via up(3)
Hx_g_q = 2 * up(3) * g * [...
  -qy, qz, -qw, qx;
  qx, qw, qz,  qy;
  qw, -qx, -qy, qz];
% north vector -> only 1st row of R relevant
Hx_mag_q = 2 * [...
  qw, qx, -qy, -qz;
  -qz, qy, qx, -qw;
  qy, qz, qw, qx];

% dh/dx=[dh/dq, dh/dbias], gyro bias not part of measurement equation -> 0
Hx = [ Hx_g_q, zeros(3);
  Hx_mag_q, zeros(3)];

% Quaternion term (313c) of Jacobian
X_theta = 0.5 * [...
  -qx, -qy, -qz;
  qw, qz, -qy;
  -qz, qw, qx;
  qy, -qx, qw];

% Jacobian true state with respect to error state, Sola (279)
X_x_err = [ X_theta, zeros(4,3);
  zeros(3), eye(3)];

% Measurement jacobian with respect to error state (278)
H = Hx * X_x_err;
% Kalman gain & update
K = P*H'*(H*P*H' + V)^(-1);
x_err = x_err + K * [acc-h_g; virtual_mag-h_mag];
P = (eye(6)-K*H)*P;
% Inject error state into nominal state
theta_err = x_err(1:3);
bias_err = x_err(4:6);
q_err = quaternion(theta_err', "rotvec");
% global frame: pre-multiply
q = q_err * q_pred;
bias = bias + bias_err;

% ESKF reset
% Jacobian for reset, Sola (317), "skew matrix" or "cross product matrix"
G_theta = eye(3) + 0.5 * cross([theta_err, theta_err, theta_err], eye(3));
G = [   G_theta,    zeros(3);
  zeros(3),   eye(3)];
P = G * P * G';


% Reset after P which requires theta_err, Sola (315)
theta_err = zeros(3,1);
bias_err = zeros(3,1);

% Output
q_est = compact(q)';
bias_est = bias;
P_out = P;
K_out = K;

% Temporary for Analysis
r_acc = acc - h_g;
r_heading = virtual_mag - h_mag;
 
dtheta_acc_deg = rad2deg(K(1:3,1:3) * r_acc);
dtheta_heading_deg = rad2deg(K(1:3,4:6) * r_heading);
dtheta_gyro_step_deg = rad2deg(norm((gyro - bias) * T));
end
