function [gt_aligned_ts, acc_aligned_ts, gyro_aligned_ts, w_track_aligned, w_imu_aligned] = align_signals_w(gt_ts, acc_ts, gyro_ts)

% Inputs ground truth orientation, accelerometer, and gyroscope ts
% and aligns them by using xcorr on ||w||
% Outputs aligned timeseries + w for tracking and imu (for use with
% calibrate_marker2)

freq = 1/(gt_ts.time(2)-gt_ts.time(1)); % sampling frequency

% Find ang velocity of tracking data
w_track = zeros(gt_ts.length-1,3);
for i=2:length(w_track)
  q1 = quaternion(gt_ts.Data(i-1,:));
  q2 = quaternion(gt_ts.Data(i,:));
  q_dot = (q2 - q1) * freq;
  % eq. (2) for angular velocities in local frame
  w = compact(2 * conj(q2) * q_dot);
  w_track(i,:) = w(2:4);
end

w_imu = gyro_ts.Data;

% Get mag of ang velocity
w_mag_track = vecnorm(w_track,2,2);
w_mag_imu = vecnorm(w_imu,2,2);

% Smooth with moving average filter
w_mag_track = movmean(w_mag_track,10);
w_mag_imu = movmean(w_mag_imu,10);

% Apply xcorr
[r, lags] = xcorr(w_mag_track,w_mag_imu);
[~,idx] = max(abs(r));
lag = abs(lags(idx));

% Align signals
i = min([length(gt_ts.Data),length(gyro_ts.Data)]);
if lag>0 % imu lags tracking
    w_track_aligned = w_track(1:i-lag-1,:);
    w_mag_track_aligned = w_mag_track(1:i-lag-1);
    time = gt_ts.time(1:i-lag);
    gt_aligned_ts = timeseries(gt_ts.Data(1:i-lag,:),time);

    w_imu_aligned = w_imu(1+lag:i-1,:);
    w_mag_imu_aligned = w_mag_imu(1+lag:i-1);
    acc_aligned_ts = timeseries(acc_ts.Data(1+lag:i,:), time);
    gyro_aligned_ts = timeseries(gyro_ts.Data(1+lag:i,:), time);

elseif lag<0 % tracking lags imu
    w_imu_aligned = w_imu(1:i-lag-1,:);
    w_mag_imu_aligned = w_mag_imu(1:i-lag-1);
    time = gyro_ts.time(1:i-lag);
    acc_aligned_ts = timeseries(acc_ts.Data(1:i-lag,:), time);
    gyro_aligned_ts = timeseries(gyro_ts.Data(1:i-lag,:), time);

    w_track_aligned = w_track(1+lag:i-1,:);
    w_mag_track_aligned = w_mag_track(1+lag:i-1);
    gt_aligned_ts = timeseries(gt_ts.Data(1+lag:i,:), time);
end

% % plot to verify
% figure;
% sgtitle('Timeseries Alignment')
% plot(time(1:end-1),w_mag_track_aligned)
% hold on
% plot(time(1:end-1),w_mag_imu_aligned)
% legend('tracking','imu')
% xlabel('Time (s)')
% ylabel('||\omega||')