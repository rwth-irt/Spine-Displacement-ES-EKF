function q_marker2imu = calibrate_marker2(w_track, w_imu)
% Calibrate the local frames of the marker (track_ts) and IMU (gyro_ts).
%
% The resulting q_marker2imu can be used to transform the gt quaternions
% locally the changes of rotations match.
% Local transformation implies: q_gt_imu = q_gt_marker .* q_marker2imu

% Based on Lee 2018:
% Quaternion-Based Local Frame Alignment between an Inertial Measurement
% Unit and a Motion Capture System

% Preprocess data
% Tracking system 120Hz

w_track=movmean(w_track,10); %smoothing out numerical differentiation
w_imu=movmean(w_imu,10);

%% Optimize
q_init = [1 0 0 0];
% For reproducibility
rng default
options = optimoptions('fsolve','Algorithm','levenberg-marquardt','MaxFunctionEvaluations',10^8,'MaxIterations',10^4, 'display', 'none');
opt_f = @(q) opt_fun(q, w_imu, w_track);
q_marker2imu = normalize(quaternion(fsolve(opt_f, q_init, options)));

% Plot to check if alignment is good
w_opt = rotatepoint(q_marker2imu, w_track);
% figure;
% sgtitle('Angular Velocity Alignment');
% subplot(3,1,1);
% plot(w_opt(:,1));
% hold on;
% plot(w_imu(:,1));
% legend('track x', 'imu x');
% title('X Component');
% 
% subplot(3,1,2);
% plot(w_opt(:,2));
% hold on;
% plot(w_imu(:,2));
% legend('track y', 'imu y');
% title('Y Component');
% 
% subplot(3,1,3);
% plot(w_opt(:,3));
% hold on;
% plot(w_imu(:,3));
% legend('track z', 'imu z');
% title('Z Component');

% % Check alignment with RMSE
% rmse_deg = rmse(w_opt, w_imu);
% fprintf('RMSE (X | Y | Z): (%.3f | %.3f | %.3f)\n', rmse_deg(end:-1:1));

  function F = opt_fun(q, w_to, w_from)
    q0 = q(1);
    q1 = q(2);
    q2 = q(3);
    q3 = q(4);
    F = zeros(length(w_to),4);
    % eq. (4)
    for F_idx = 1:length(w_to)
      % much faster than using quaternion functions
      % alignment cost
      F(F_idx,1) = (w_from(F_idx,1)-w_to(F_idx,1)) * q0 - (w_from(F_idx,3)+w_to(F_idx,3)) * q2 + (w_from(F_idx,2)+w_to(F_idx,2)) * q3;
      F(F_idx,2) = (w_from(F_idx,2)-w_to(F_idx,2)) * q0 + (w_from(F_idx,3)+w_to(F_idx,3)) * q1 - (w_from(F_idx,1)+w_to(F_idx,1)) * q3;
      F(F_idx,3) = (w_from(F_idx,3)-w_to(F_idx,3)) * q0 - (w_from(F_idx,2)+w_to(F_idx,2)) * q1 + (w_from(F_idx,1)+w_to(F_idx,1)) * q2;
      % quaternion normalization soft constraint
      F(F_idx,4) = 10 * (q0^2 + q1^2 + q2^2 + q3^2 - 1);

      % % This is the compact form above
      % q_quat = quaternion(q);
      % q_to = quaternion([0, w_to(F_idx,:)]);
      % q_from = quaternion([0, w_from(F_idx,:)]);
      % alignment_cost = compact(q_from * q_quat) - compact (q_quat * q_to);
      % normalization_constraint = 10 * (norm(q_quat)^2 - 1);
      % % assemble cost matrix
      % F(F_idx,:) = [alignment_cost(2:4), normalization_constraint];
    end

  end
end
