% Get timeseries for ground truth, acc, and gyr
function [gt_ts, acc_ts, gyro_ts] = load_data(imu_file, tracking_file, vertebra)
% Use if data recorded without ROS
% Use this version if both IMUs were recorded in the Optitrack file

tracking_data = readmatrix(tracking_file);

% Columns:
% 1 = frame count
% 2 = timestamps
% 3:6 = C7 quanterion (x, y, z, w)
% 7:9 = C7 (origin) coordinates
% 10:13 = C3 quanterion (x, y, z, w)
% 14:16 = C3 (origin) coordinates
% 17:31 = C3 marker (1-5) coordinates
% 32:46 = C4 marker (1-5) coordinates
tracking_data = tracking_data(find(all(~isnan(tracking_data),2), 1, 'first'):end, :); % trim header (if exists)

if vertebra == "C3"
    tracking_ori = [tracking_data(:,6), tracking_data(:,3:5)];
elseif vertebra == "C7"
    tracking_ori = [tracking_data(:,13), tracking_data(:,10:12)];
end

q_gt = zeros(height(tracking_ori),4);
for i = 1:height(tracking_ori) 
    q = normalize(quaternion(tracking_ori(i,:)));
    q_gt(i,:) = compact(q);
end

gt_ts = timeseries(q_gt,tracking_data(:,2));

% Get acc and gyro timeseries
imu_data = readmatrix(imu_file);
if (imu_data(1,1) == 3) || (imu_data(1,1) == 7)
    imu_data = imu_data(:,2:end); % remove vertebra identifier
end
acc_ts = timeseries(imu_data(:,2:4),imu_data(:,1));
gyro_ts = timeseries(imu_data(:,5:7),imu_data(:,1));

% Interpolate to match tracking freq
freq = 1/(gt_ts.time(2)-gt_ts.time(1));
acc_ts = ip_ts(acc_ts,freq);
gyro_ts = ip_ts(gyro_ts, freq);

end

% Interpolation function
function ts_new = ip_ts(ts,freq)
    % New time vector
    t_new = ts.Time(1):1/freq:ts.Time(end);
    
    % Interpolate
    data_new = interp1(ts.Time, ts.Data, t_new, 'spline');
    
    % New timeseries
    ts_new = timeseries(data_new, t_new);
end