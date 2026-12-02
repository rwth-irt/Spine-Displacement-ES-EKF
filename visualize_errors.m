%% Iterate through all tests and print RMSEs to file
folder = 'Data\20261127\';
vertebrae = ["C3"; "C7"];
n_tests = 5; % number of trials in folder
save_fig = 0; % 1 if you want to export figures and tables
rmse_all = zeros(n_tests+2,6);
rmse_5s_all = zeros(n_tests+2,6);
fprintf('# ##');

for i = 1:n_tests
for vertebra_n = 1:2

fprintf(append('\b\b\b\b',string(i),'-',vertebrae(vertebra_n)));

%% Get Data
vertebra = vertebrae(vertebra_n);
test_n = i;
imu_file_experiment = append(folder,vertebra,'_',string(test_n),'.txt');
tracking_file_experiment = append(folder,string(test_n),'.csv');
imu_file_calibrate = append(folder,vertebra,'_cal.txt');
tracking_file_calibrate = append(folder,'cal.csv');

[gt_bag, acc_bag, gyro_bag] = load_data(imu_file_experiment, tracking_file_experiment, vertebra);
[gt_ts, acc_ts, gyro_ts] = align_signals_w(gt_bag, acc_bag, gyro_bag);

time_start = 0;
time_end = 300; % Change to length of test
gt_ts = getsampleusingtime(gt_ts, time_start, time_end);
acc_ts = getsampleusingtime(acc_ts, time_start, time_end);
gyro_ts = getsampleusingtime(gyro_ts, time_start, time_end);

[gt_ts_calib, acc_ts_calib, gyro_ts_calib] = load_data(imu_file_calibrate, tracking_file_calibrate, vertebra);
[gt_ts_calib, acc_ts_calib, gyro_ts_calib, w_track, w_imu] = align_signals_w(gt_ts_calib, acc_ts_calib, gyro_ts_calib);

%% Match gyroscope to marker motion for calibrating IMU & markers
q_marker2imu = calibrate_marker(w_track, w_imu);

%% Run simulink model
% time constant of the filter = time constant of IMU reading
T = 1/120.48;
% time constant of tracking system
T_cam = 1/120.48;

% Load optimized Q, only marginal differences can be achieved
[Q_bias_x, Q_bias_y, Q_bias_z, Q_theta_x, Q_theta_y, Q_theta_z, V_mag] = readvars(append('params_patternsearch_',vertebra,'.csv'));

% Hand tuning if desired
% Q_bias_x = 1e-20;
% Q_bias_y = 1e-20;
% Q_bias_z = 1e-20;
% Q_theta_x = 1e-20;
% Q_theta_y = 1e-20;
% Q_theta_z = 1e-20;
% V_mag = 1e6;

% KF with globally defined errors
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
simin = simin.setVariable('vertebra_n', vertebra_n);

acc_in=acc_ts;
gyro_in=gyro_ts;
simout = sim(simin);
eskf_ts = get(simout.yout, 'q_eskf').Values;
P = get(simout.yout, 'P').Values;
K = get(simout.yout, 'K').Values;

P_init=zeros(1,6);
for ii=1:6
  P_init(ii)=P.Data(ii,ii,end);
end

%% Apply calibration
% synchronize timestamps
[gt_sync, eskf_sync] = synchronize(gt_ts, eskf_ts, 'Uniform', 'Interval', T_cam, 'InterpMethod','zoh');
if gt_sync.length <= 1
  % If timestamps went horribly wrong
  eskf_ts.Time = eskf_ts.Time - eskf_ts.Time(1);
  gt_ts.Time = gt_ts.Time - gt_ts.Time(1);
  [gt_sync, eskf_sync] = synchronize(gt_ts, eskf_ts, 'Uniform', 'Interval', T_cam, 'InterpMethod','zoh');
end

% convert to quaternion
q_gt_cam = quaternion(gt_sync.Data);
q_kf_world = quaternion(eskf_sync.Data);


% marker frame to imu frame, locally - right multiply
q_gt_imu = q_gt_cam .* q_marker2imu;
% imu to world frame, globally - left multiply
q_imu2world = align_trajectories(q_kf_world, q_gt_imu);
q_gt_world = q_imu2world .* q_gt_imu;

% Cardan angles of N_q_B as defined in the paper: R = Rz(phi3)*Ry(phi2)*Rx(phi1),
% i.e. extrinsic rotations about n1, n2, n3 (n3 = gravity axis).
% No permutation is needed: the mounting (b2 up) is already contained in q0 = Rx(-90 deg),
% so rotations about body x, z and -y correspond to rotations about n1, n2 and n3.
gt_eul_zyx = rad2deg(quat2eul(q_gt_world, "ZYX"));   % columns: [phi3 (about n3), phi2 (about n2), phi1 (about n1)]
kf_eul_zyx = rad2deg(quat2eul(q_kf_world, "ZYX"));

%% Output error components
% RMSE
plot_times = gt_sync.Time - gt_sync.Time(1);
rmse_deg = rmse(gt_eul_zyx, kf_eul_zyx);
error_deg = kf_eul_zyx - gt_eul_zyx;
if vertebra_n == 1
    rmse_all(i,1:3) = rmse_deg(end:-1:1);
elseif vertebra_n == 2
    rmse_all(i,4:6) = rmse_deg(end:-1:1);
end

% RMSE after 5s (excludes convergence phase)
initialized_indices = plot_times > 5;
rmse_deg = rmse(gt_eul_zyx(initialized_indices,:), kf_eul_zyx(initialized_indices,:));
if vertebra_n == 1
    rmse_5s_all(i,1:3) = rmse_deg(end:-1:1);
elseif vertebra_n == 2
    rmse_5s_all(i,4:6) = rmse_deg(end:-1:1);
end

% %% Error Plot
% % Plot settings
% % Font for 0: Latex, 1: Word/PPT
% office=0;
% % Plot settings
% thinSpace = char(8201);
% plotLineWidth=1.0;
% plotFontName='Times';
% plotFontSize=8;
% set(0,'DefaultTextFontname', 'Times')
% set(0,'DefaultAxesFontName', 'Times')
% % plot colors
% graphicsbase=1/255*[246,168,0;161,16,53;189,205,0; 87,171,39;142,186,229;0,84,159];
% % axis ticks
% x1 = 140; x2 = 170; % x limits
% x_ticks=x1:5:x2; %  change based on xlim
% ylim_offset=1;
% 
% fig = figure();
% 
% % tight results in cut-offs in pdf
% tiles = tiledlayout(3, 1,'TileSpacing','compact','Padding','loose');
% fig.Units = 'centimeters';
% columnwidth = 8.6347; % for paper
% % columnwidth = 15;
% textwidth = 17.77747;
% height = 12; % for paper
% % height = 20;
% fig.Position = [0, 0, columnwidth, height];
% fig.PaperSize = [columnwidth, height];
% 
% % Roll error
% nexttile;
% y_ticks=-0.75:0.25:0.75;
% linecolor = [0.3 0.3 0.3];
% plot(plot_times, error_deg(:,3),'LineWidth',plotLineWidth);
% ylim([y_ticks(1), y_ticks(end)]);
% yticks(y_ticks);
% xlim([x1 x2]);
% xticks(x_ticks);
% xticklabels('');
% ylabel("Error Roll $\varphi_{\mathrm{" + vertebra + "}}$ ($^\circ$)", 'Interpreter', 'latex')
% % legend('error','Location','northeast','IconColumnWidth',10);
% if office==1
%   set(gca, 'FontName', 'Arial');
%   set(gca,'FontSize',10);
% else
%   set(gca,'xticklabel',[],'XGrid','on','YGrid','on','FontName',plotFontName,'FontSize',plotFontSize)
% end
% 
% % Pitch error
% nexttile;
% plot(plot_times, error_deg(:,2),'LineWidth',plotLineWidth);
% xlim([x1 x2]);
% xticks(x_ticks);
% xticklabels('');
% ylim([y_ticks(1), y_ticks(end)]);
% yticks(y_ticks);
% ylabel("Error Pitch $\theta_{\mathrm{" + vertebra + "}}$ ($^\circ$)", 'Interpreter', 'latex')
% % legend('ES-EKF','marker','Location','southeast','IconColumnWidth',10);
% if office==1
%   set(gca, 'FontName', 'Arial');
%   set(gca,'FontSize',10);
% else
%   set(gca,'xticklabel',[],'XGrid','on','YGrid','on','FontName',plotFontName,'FontSize',plotFontSize)
% end
% 
% % Yaw error 
% nexttile;
% plot(plot_times, error_deg(:,1),'LineWidth',plotLineWidth);
% xlim([x1 x2]);
% xticks(x_ticks);
% ylim([y_ticks(1), y_ticks(end)]);
% yticks(y_ticks);
% xlabel(sprintf('Time%s(s)',thinSpace));
% ylabel("Error Yaw $\psi_{\mathrm{" + vertebra + "}}$ ($^\circ$)", 'Interpreter', 'latex')
% % legend('ES-EKF','marker','Location','southeast','IconColumnWidth',10);
% if office==1
%   set(gca, 'FontName', 'Arial');
%   set(gca,'FontSize',10);
% else
%   set(gca,'XGrid','on','YGrid','on','FontName',plotFontName,'FontSize',plotFontSize)
% end
% 
% if save_fig == 1
%     if office==1
%       set(gcf,'units','centimeters','position',[4,4,12,12]);
%       saveas(gcf,sprintf('error%s.emf', vertebra));
%     else
%       % saveas somehow removes borders
%         exportgraphics(fig, append(folder,'error_',string(vertebra),'_',string(test_n),'.pdf'), 'ContentType', 'vector');
%     end
% end

%% Plot Euler angles
% Plot settings
% Font for 0: Latex, 1: Word/PPT
office=0;
% Plot settings
thinSpace = char(8201);
plotLineWidth=1.0;
plotFontName='Times';
plotFontSize=8;
set(0,'DefaultTextFontname', 'Times')
set(0,'DefaultAxesFontName', 'Times')
% plot colors
graphicsbase=1/255*[246,168,0;161,16,53;189,205,0; 87,171,39;142,186,229;0,84,159];
% axis ticks
x1 = 140; x2 = 170; % x limits; change to what duration of test you want visualized 
x_ticks=x1:5:x2;
ylim_offset=1;
fig = figure();

% tight results in cut-offs in pdf
tiles = tiledlayout(3, 1,'TileSpacing','compact','Padding','loose');
fig.Units = 'centimeters';
columnwidth = 8.6347; % for paper
textwidth = 17.77747; % for paper
height = 12; % for paper
fig.Position = [0, 0, columnwidth, height];
fig.PaperSize = [columnwidth, height];

% Roll
nexttile;
y_ticks=-10:5:10;
plot(plot_times, kf_eul_zyx(:,3),'LineWidth',plotLineWidth,'Color',graphicsbase(6,:));
hold on
plot(plot_times, gt_eul_zyx(:,3),'--','LineWidth',plotLineWidth,'Color',graphicsbase(1,:));
ylim([y_ticks(1)-1, y_ticks(end)+1]-90);
yticks(y_ticks-90);
xlim([x1 x2]);
xticks(x_ticks);
xticklabels('');
ylabel("Roll $\varphi_{\mathrm{" + vertebra + "}}$ ($^\circ$)", 'Interpreter', 'latex')
legend('ES-EKF','marker','Location','northoutside','NumColumns',2,'IconColumnWidth',10);
if office==1
  set(gca, 'FontName', 'Arial');
  set(gca,'FontSize',10);
else
  set(gca,'xticklabel',[],'XGrid','on','YGrid','on','FontName',plotFontName,'FontSize',plotFontSize)
end

% Pitch
nexttile;
if vertebra_n == 1
    y_ticks=0:1:5;
else
    y_ticks=-5:1:0;
end
plot(plot_times, kf_eul_zyx(:,2),'LineWidth',plotLineWidth,'Color',graphicsbase(6,:));
hold on
plot(plot_times, gt_eul_zyx(:,2),'--','LineWidth',plotLineWidth,'Color',graphicsbase(1,:));
xlim([x1 x2]);
xticks(x_ticks);
xticklabels('');
ylim([y_ticks(1), y_ticks(end)]);
yticks(y_ticks);
ylabel("Pitch $\theta_{\mathrm{" + vertebra + "}}$ ($^\circ$)", 'Interpreter', 'latex')
% legend('ES-EKF','marker','Location','southeast','IconColumnWidth',10);
if office==1
  set(gca, 'FontName', 'Arial');
  set(gca,'FontSize',10);
else
  set(gca,'xticklabel',[],'XGrid','on','YGrid','on','FontName',plotFontName,'FontSize',plotFontSize)
end

% Yaw
nexttile;
y_ticks=-1:0.8:3;
plot(plot_times, kf_eul_zyx(:,1),'LineWidth',plotLineWidth,'Color',graphicsbase(6,:));
hold on
plot(plot_times, gt_eul_zyx(:,1),'--','LineWidth',plotLineWidth,'Color',graphicsbase(1,:));
xlim([x1 x2]);
xticks(x_ticks);
ylim([y_ticks(1), y_ticks(end)]);
yticks(y_ticks);
xlabel(sprintf('Time%s(s)',thinSpace));
ylabel("Yaw $\psi_{\mathrm{" + vertebra + "}}$ ($^\circ$)", 'Interpreter', 'latex')
if office==1
  set(gca, 'FontName', 'Arial');
  set(gca,'FontSize',10);
else
  set(gca,'XGrid','on','YGrid','on','FontName',plotFontName,'FontSize',plotFontSize)
end

if save_fig == 1
    if office==1
      set(gcf,'units','centimeters','position',[4,4,12,12]);
      saveas(gcf,sprintf('euler%s.emf', vertebra));
    else
      % saveas somehow removes borders
        exportgraphics(fig, append(folder,'euler_',string(vertebra),'_',string(test_n),'.pdf'), 'ContentType', 'vector');
    end
end

end
end

%% Table formatting
% Add mean
rmse_all(end-1,:) = mean(rmse_all(1:end-2,:),1);
rmse_5s_all(end-1,:) = mean(rmse_5s_all(1:end-2,:),1);
rmse_all = round(rmse_all,3);
rmse_5s_all = round(rmse_5s_all,3);

fprintf('\b\b\b\bC3 - AVG RMSE >5s: (%.3f | %.3f | %.3f)\n', rmse_5s_all(end-1,1:3))
fprintf('C7 - AVG RMSE >5s: (%.3f | %.3f | %.3f)\n', rmse_5s_all(end-1,4:6))

% Add stdev
rmse_all(end,:) = std(rmse_all(1:end-2,:),0,1);
rmse_5s_all(end, :) = std(rmse_5s_all(1:end-2,:),0,1);
rmse_all = round(rmse_all,3);
rmse_5s_all = round(rmse_5s_all,3);

rownames = strings(test_n, 1);
for vertebra_n = 1:test_n
    rownames(vertebra_n) = string(vertebra_n);
end
rownames(end+1) = "AVG";
rownames(end+1) = "STD";

if save_fig == 1
    rmse_tbl = table(rmse_all(:,1),rmse_all(:,2),rmse_all(:,3),rmse_all(:,4),rmse_all(:,5),rmse_all(:,6),...
        'VariableNames', {'C3 X','C3 Y','C3 Z','C7 X','C7 Y','C7 Z'},'RowNames',rownames);
    writetable(rmse_tbl, append(folder, 'rmse.csv'),'WriteRowNames', true)
    
    rmse_5s_tbl = table(rmse_5s_all(:,1),rmse_5s_all(:,2),rmse_5s_all(:,3),rmse_5s_all(:,4),rmse_5s_all(:,5),rmse_5s_all(:,6),...
        'VariableNames', {'C3 X','C3 Y','C3 Z','C7 X','C7 Y','C7 Z'},'RowNames',rownames);
    writetable(rmse_5s_tbl, append(folder, 'rmse_5s.csv'),'WriteRowNames', true)
end

