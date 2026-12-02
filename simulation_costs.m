function [costs] = simulation_costs(acc_ts,gyro_ts,gt_ts,vertebra_n,q_marker,Q_bias_x,Q_bias_y,Q_bias_z,Q_theta_x,Q_theta_y,Q_theta_z,V_mag)
% `simulation_costs` Calculates the alignment cost, by running the filter for the given parameters
%
% The function takes the following arguments:
% - `acc_ts`: The acceleration time series.
% - `gyro_ts`: The gyroscope time series.
% - `gt_ts`: The ground truth time series.
% - `q_marker`: The quaternion transformation from the IMU to the marker target.
% - `Q_bias_x`, `Q_bias_y`, `Q_bias_z`: The quaternion bias cost functions.
% - `Q_theta_x`, `Q_theta_y`, `Q_theta_z`: The quaternion theta cost functions.
% - `V_mag`: Variance of the magnetometer measurment noise.

%% Run simulink model
T = 1/120.48;
T_cam = 1/120.48;
%simin = Simulink.SimulationInput('KF_vertebra_ws');
simin = Simulink.SimulationInput('global_eskf_ws');
simin = simin.setModelParameter('FixedStep', num2str(T));
simin = simin.setModelParameter('StartTime',num2str(acc_ts.Time(1)),'StopTime',num2str(acc_ts.Time(end)));
simin = simin.setVariable('Q_bias_x', Q_bias_x);
simin = simin.setVariable('Q_bias_y', Q_bias_y);
simin = simin.setVariable('Q_bias_z', Q_bias_z);
simin = simin.setVariable('Q_theta_x', Q_theta_x);
simin = simin.setVariable('Q_theta_y', Q_theta_y);
simin = simin.setVariable('Q_theta_z', Q_theta_z);
simin = simin.setVariable('V_mag', V_mag);
simin = simin.setVariable('T', T);
simin = simin.setVariable('acc_in', acc_ts);
simin = simin.setVariable('gyro_in', gyro_ts);
simin = simin.setVariable('vertebra_n', vertebra_n);
simout = sim(simin);
eskf_ts = get(simout.yout, 'q_eskf').Values;

%% Preprocess data
% Align time and orientation
[gt_sync, eskf_sync] = synchronize(gt_ts, eskf_ts, 'Uniform', 'Interval', T_cam, 'InterpMethod', 'zoh');
if gt_sync.length <= 1
    % Hack if timestamps went horribly wrong
    eskf_ts.Time = eskf_ts.Time - eskf_ts.Time(1);
    gt_ts.Time = gt_ts.Time - gt_ts.Time(1);
    [gt_sync, eskf_sync] = synchronize(gt_ts, eskf_ts, 'Uniform', 'Interval', T_cam, 'InterpMethod','zoh');
end

%% Align trajectories in common frame
% convert to quaternion arrays
q_gt = quaternion(gt_sync.Data);
q_eskf = quaternion(eskf_sync.Data);
% marker frame to imu frame, locally - right multiply
q_gt_imu = q_gt .* q_marker;
% remove first samples so convergence is not included in alignment
q_gt2imu = align_trajectories(q_eskf(750:end), q_gt_imu(750:end));
costs = align_costs(q_gt2imu, q_eskf, q_gt_imu);

end

