% Do not use the VRPN bags as they tend to include errors
function [gt_ts, gt2_ts, acc_ts, acc2_ts, gyro_ts, gyro2_ts] = load_rosbag(rosfile)
bag = rosbagreader(rosfile);
% ground truth from optitrack motion capture system
gt_ts = load_ground_truth(bag, '/mocap_node/imu/pose');
gt2_ts = load_ground_truth(bag, '/mocap_node/imu2/pose');
% IMU data for the filter to be evaluated
[acc_ts, gyro_ts] = load_imu_data(bag, '/imu/esp_imu');
[acc2_ts, gyro2_ts] = load_imu_data(bag, '/imu2/esp_imu');
end

%% functions for loading and converting data from rosbags

function [gt_ts] = load_ground_truth(bag, topic_name)
% load_ground_truth loads the ground truth data from the rosbag for a given topic.
% It returns a timeseries object containing the ground truth data.
%
% @param bag          The rosbag object containing the data.
% @param topic_name   The name of the topic containing the ground truth data.
% @retval gt_ts       A timeseries object containing the ground truth data.
%
tracking_select = select(bag, 'Topic', topic_name);
tracking_msgs = readMessages(tracking_select, 'DataFormat', 'struct');
q_gt = zeros(length(tracking_msgs), 4);
tracking_time = zeros(1, length(tracking_msgs));
for i = 1:length(tracking_msgs)
  ori = tracking_msgs{i, 1}.Pose.Orientation;
  q_track = normalize(quaternion(ori.W, ori.X, ori.Y, ori.Z));
  q_gt(i, :) = compact(q_track);
  tracking_time(i) = rostime(tracking_msgs{i, 1}.Header.Stamp.Sec, tracking_msgs{i, 1}.Header.Stamp.Nsec).seconds;
end
gt_ts = timeseries(q_gt, tracking_time);
end

function [acc_ts, gyro_ts] = load_imu_data(bag, topic_name)
% load_imu_data loads the IMU data from the rosbag for a given topic.
% It returns timeseries objects containing the accelerometer and gyroscope data.
%
% @param bag          The rosbag object containing the data.
% @param topic_name   The name of the topic containing the IMU data.
% @retval acc_ts      A timeseries object containing the accelerometer data.
% @retval gyro_ts     A timeseries object containing the gyroscope data.
%
imu_select = select(bag, 'Topic', topic_name);
imu_msgs = readMessages(imu_select, 'DataFormat', 'struct');
acc = zeros(length(imu_msgs), 3);
gyro = zeros(length(imu_msgs), 3);
mag = zeros(length(imu_msgs), 3);
imu_time = zeros(1, length(imu_msgs));
for i = 1:length(imu_msgs)
  acc(i,:) = imu_msgs{i,1}.Acc;
  gyro(i,:) = imu_msgs{i,1}.Gyro;
  mag(i,:) = imu_msgs{i,1}.Mag;
  imu_time(i) = rostime(imu_msgs{i,1}.Header.Stamp.Sec, imu_msgs{i,1}.Header.Stamp.Nsec).seconds;
end
acc_ts = timeseries(acc, imu_time);
gyro_ts = timeseries(gyro, imu_time);
end
