% Find accelerometer and gyroscope bias and noise from static measurement
clear all;

imu_file = 'Data\20261127\C7_static.txt';
imu_data = readmatrix(imu_file);
if (imu_data(1,1) == 3) || (imu_data(1,1) == 7)
    imu_data = imu_data(:,2:end); % remove vertebra identifier
end
t = imu_data(:,1);
a = imu_data(:,2:4);
w = imu_data(:,5:7);

% Trim transients at start and end (e.g. 2 s)
fs = 1/median(diff(t));
n = round(2*fs);
a = a(n:end-n,:);  w = w(n:end-n,:);

a_x_bias=mean(a(:,1));
a_y_bias=mean(a(:,2));
a_z_bias=mean(a(:,3));
a_bias = [a_x_bias, a_y_bias, a_z_bias];

a_x_noise=var(a(:,1));
a_y_noise=var(a(:,2));
a_z_noise=var(a(:,3));
a_noise = [a_x_noise, a_y_noise, a_z_noise];

w_x_bias=mean(w(:,1));
w_y_bias=mean(w(:,2));
w_z_bias=mean(w(:,3));
w_bias = [w_x_bias, w_y_bias, w_z_bias];

w_x_noise=var(w(:,1));
w_y_noise=var(w(:,2));
w_z_noise=var(w(:,3));
w_noise = [w_x_noise, w_y_noise, w_z_noise];