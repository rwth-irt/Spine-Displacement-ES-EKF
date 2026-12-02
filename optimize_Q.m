%% Load rosbag and calibrate once - loading via Simulink blog is slow
% Do not tune on test data
folder = 'Data\20261127\';
vertebrae = ["C3"; "C7"];
vertebra_n = 2;
vertebra = vertebrae(vertebra_n);
test_n = 'cal';
imu_file = append(folder,vertebra,"_",string(test_n),'.txt');
tracking_file = append(folder,string(test_n),'.csv');

% Load optical marker (gt), IMU acceleration (acc), and gyroscope (gyro) time series
[gt_bag, acc_bag, gyro_bag] = load_data(imu_file, tracking_file, vertebra);
[gt_ts, acc_ts, gyro_ts, w_track, w_imu] = align_signals_w(gt_bag, acc_bag, gyro_bag);

% match gyroscope to marker motion for calibrating IMU & markers
q_marker2imu = calibrate_marker(w_track, w_imu);

% 'patternsearch' leads to good results quickly - good default
% 'particleswarm' maybe a bit slower for similar results to 'patternsearch'
% 'fmincon' is not a global optimizer, but it is the fastest
% 'ga' is the slowest and least reliable
optimizer = 'patternsearch';
% Enable parallelization for faster optimization
use_parallel = true;
 
%% Optimize Q
% You can change it to the second IMU using acc2_ts, gt2_ts, gyro2_ts
[Q_bias_x, Q_bias_y, Q_bias_z, Q_theta_x, Q_theta_y, Q_theta_z, V_mag] = optimize_q(acc_ts, gt_ts, gyro_ts, vertebra_n, q_marker2imu, optimizer, use_parallel);

% save results, ascii for git compatibility (and no Matlab license readers)
tbl = table(Q_bias_x, Q_bias_y, Q_bias_z, ...
    Q_theta_x, Q_theta_y, Q_theta_z, ...
    V_mag, ...
    'VariableNames', {'Q_bias_x', 'Q_bias_y', 'Q_bias_z', ...
    'Q_theta_x', 'Q_theta_y', 'Q_theta_z', ...
    'V_mag'});
writetable(tbl, append('params_',optimizer,"_",vertebra,".csv"))

%% Functions
function [Q_bias_x, Q_bias_y, Q_bias_z, Q_theta_x, Q_theta_y, Q_theta_z, V_mag] = optimize_q(acc_ts, gt_ts, gyro_ts, vertebra_n, q_marker, optimizer, use_parallel)
% `optimize_q` Optimizes the bias and theta cost functions in log10 space.
%
% (same argument/return documentation as before; returned values are in
% linear units. Internally, the optimizer works on log10 of each parameter.)
arguments
    acc_ts
    gt_ts
    gyro_ts
    vertebra_n
    q_marker
    optimizer = 'patternsearch'
    use_parallel = true
end

% Optimization variables are log10 of the actual parameters.
lQ_theta_x_opt = optimvar('lQ_theta_x',1,'LowerBound',log10(1e-14),'UpperBound',log10(1e-9));
lQ_theta_y_opt = optimvar('lQ_theta_y',1,'LowerBound',log10(1e-14),'UpperBound',log10(1e-9));
lQ_theta_z_opt = optimvar('lQ_theta_z',1,'LowerBound',log10(1e-14),'UpperBound',log10(1e-9));
lQ_bias_x_opt  = optimvar('lQ_bias_x',1,'LowerBound',log10(1e-20),'UpperBound',log10(1e-9));
lQ_bias_y_opt  = optimvar('lQ_bias_y',1,'LowerBound',log10(1e-20),'UpperBound',log10(1e-9));
lQ_bias_z_opt  = optimvar('lQ_bias_z',1,'LowerBound',log10(1e-20),'UpperBound',log10(1e-9));
lV_mag_opt     = optimvar('lV_mag',1,'LowerBound',log10(1e-12),'UpperBound',log10(1e-1));

% The wrapper converts back to linear space before calling the simulation,
% so simulation_costs is unchanged.
obj = fcn2optimexpr(@(lQbx, lQby, lQbz, lQtx, lQty, lQtz, lVmag) ...
    simulation_costs(acc_ts, gyro_ts, gt_ts, vertebra_n, q_marker, ...
        10.^lQbx, 10.^lQby, 10.^lQbz, 10.^lQtx, 10.^lQty, 10.^lQtz, 10.^lVmag), ...
    lQ_bias_x_opt, lQ_bias_y_opt, lQ_bias_z_opt, ...
    lQ_theta_x_opt, lQ_theta_y_opt, lQ_theta_z_opt, lV_mag_opt);
prob = optimproblem('Objective',obj);
show(prob)

% Initial guess
x0.lQ_bias_x  = log10(1e-18);
x0.lQ_bias_y  = log10(1e-18);
x0.lQ_bias_z  = log10(1e-18);
x0.lQ_theta_x = log10(2e-11);
x0.lQ_theta_y = log10(2e-11);
x0.lQ_theta_z = log10(2e-13);
x0.lV_mag     = log10(1e-6);

% Optimize!
switch optimizer
    case 'fmincon'
        opts=optimoptions('fmincon','Display','iter','UseParallel',use_parallel,'PlotFcn',@optimplot);
        [sol, ~, ~] = solve(prob,x0,'Solver','fmincon','Options',opts);
    case 'patternsearch'
        % opts=optimoptions('patternsearch','Display','iter','UseParallel',use_parallel,'PlotFcn',{@psplotbestf; @psplotbestx},'FunctionTolerance',1e-3,'MeshTolerance',1e-5);
        opts = optimoptions('patternsearch', ...
                            'PollMethod','GSSPositiveBasis2N', ...  % or 'MADSPositiveBasis2N'
                            'UseCompletePoll',true, ...
                            'SearchFcn','searchlhs', ...            % Latin hypercube global search step
                            'MeshTolerance',1e-3,'StepTolerance',1e-3,'FunctionTolerance',1e-3, ...
                            'MaxIterations',2000,'MaxFunctionEvaluations',20000, ...
                            'UseParallel',use_parallel, ...
                            'PlotFcn',{@psplotbestf; @psplotbestx}, ...
                            'Display','iter');
        [sol, ~, ~] = solve(prob,x0,'Solver','patternsearch','Options',opts);
    case 'particleswarm'
        opts=optimoptions('particleswarm','Display','iter','UseParallel',use_parallel,'PlotFcn',@pswplotbestf,'MaxStallIterations',20,'HybridFcn','patternsearch','FunctionTolerance',1e-4);
        [sol, ~, ~] = solve(prob,x0,'Solver','particleswarm','Options',opts);
    case 'ga'
        opts=optimoptions('ga','Display','iter','UseParallel',use_parallel,'PlotFcn',{'gaplotbestf', 'gaplotbestindiv'},'MaxStallGenerations',10,'FunctionTolerance',1e-4);
        [sol, ~, ~] = solve(prob,x0,'Solver','ga','Options',opts);
end

% Convert back to linear units for the caller
Q_bias_x  = 10^sol.lQ_bias_x;
Q_bias_y  = 10^sol.lQ_bias_y;
Q_bias_z  = 10^sol.lQ_bias_z;
Q_theta_x = 10^sol.lQ_theta_x;
Q_theta_y = 10^sol.lQ_theta_y;
Q_theta_z = 10^sol.lQ_theta_z;
V_mag     = 10^sol.lV_mag;
end

% function [Q_bias_x, Q_bias_y, Q_bias_z, Q_theta_x, Q_theta_y, Q_theta_z, V_mag] = optimize_q(acc_ts, gt_ts, gyro_ts, q_marker, optimizer, use_parallel)
% % `optimize_q` Optimizes the bias and theta cost functions.
% %
% % This function takes the following arguments:
% % - `acc_ts`: The acceleration time series.
% % - `gt_ts`: The ground truth time series.
% % - `gyro_ts`: The gyroscope time series.
% % - `q_marker`: The quaternion transformation from the IMU to the marker target.
% % - `optimizer`: The optimization algorithm to use. Supported values are
% %   'fmincon', 'ga', 'patternsearch', and 'particleswarm'. Defaults to 'patternsearch'.
% % - `use_parallel`: Enable parallelization of the optimization. Defaults to `false`
% %
% % The function returns the following variables:
% % - `Q_bias_x`, `Q_bias_y`, `Q_bias_z`: The optimized quaternion bias cost functions.
% % - `Q_theta_x`, `Q_theta_y`, `Q_theta_z`: The optimized quaternion theta cost functions.
% % - `V_mag`: Variance of the magnetometer measurment noise.
% arguments
%     acc_ts
%     gt_ts
%     gyro_ts
%     q_marker
%     optimizer = 'patternsearch'
%     use_parallel = true
% end
% 
% % optimize for x, y, and z independently
% Q_theta_x_opt = optimvar('Q_theta_x',1,'LowerBound',1e-14,'UpperBound',1e-9);
% Q_theta_y_opt = optimvar('Q_theta_y',1,'LowerBound',1e-14,'UpperBound',1e-9);
% Q_theta_z_opt = optimvar('Q_theta_z',1,'LowerBound',1e-14,'UpperBound',1e-9);
% Q_bias_x_opt = optimvar('Q_bias_x',1,'LowerBound',1e-14,'UpperBound',1e-10);
% Q_bias_y_opt = optimvar('Q_bias_y',1,'LowerBound',1e-14,'UpperBound',1e-10);
% Q_bias_z_opt = optimvar('Q_bias_z',1,'LowerBound',1e-14,'UpperBound',1e-10);
% V_mag_opt = optimvar('V_mag',1,'LowerBound',1e-6,'UpperBound',1e-3);
% obj = fcn2optimexpr(@(Qbx, Qby, Qbz, Qtx, Qty, Qtz, Vmag) ...
%     simulation_costs(acc_ts, gyro_ts, gt_ts, q_marker, Qbx, Qby, Qbz, Qtx, Qty,  Qtz, Vmag),...
%     Q_bias_x_opt, Q_bias_y_opt,  Q_bias_z_opt,  Q_theta_x_opt, Q_theta_y_opt, Q_theta_z_opt, V_mag_opt);
% prob = optimproblem('Objective',obj);
% show(prob)
% % x0.Q_bias_xy =  5.703589320182802e-10;
% % x0.Q_bias_z = 2.932384780049325e-07;
% % x0.Q_theta_xy = 6.104189902544044e-11;
% % x0.Q_theta_z = 2.834238111973012e-12;
% % x0.V_mag = 1.535510480404060e-08;
% x0.Q_bias_x = 1e-12;
% x0.Q_bias_y = 1e-12;
% x0.Q_bias_z = 1e-12;
% x0.Q_theta_x = 1e-11;
% x0.Q_theta_y = 1e-11;
% x0.Q_theta_z = 1e-11;
% x0.V_mag = 1e-4;
% 
% % Optimize!
% switch optimizer
%     case 'fmincon'
%         opts=optimoptions('fmincon','Display','iter','UseParallel',use_parallel,'PlotFcn',@optimplot);
%         [sol, ~, ~] = solve(prob,x0,'Solver','fmincon','Options',opts);
%     case 'patternsearch'
%         opts=optimoptions('patternsearch','Display','iter','UseParallel',use_parallel,'PlotFcn',{@psplotbestf; @psplotbestx},'FunctionTolerance',5e-2,'MeshTolerance',5e-2);
%         [sol, ~, ~] = solve(prob,x0,'Solver','patternsearch','Options',opts);
%     case 'particleswarm'
%         opts=optimoptions('particleswarm','Display','iter','UseParallel',use_parallel,'PlotFcn',@pswplotbestf,'MaxStallIterations',20,'FunctionTolerance',1e-4);
%         [sol, ~, ~] = solve(prob,x0,'Solver','particleswarm','Options',opts);
%     case 'ga'
%         opts=optimoptions('ga','Display','iter','UseParallel',use_parallel,'PlotFcn',{'gaplotbestf', 'gaplotbestindiv'},'MaxStallGenerations',10,'FunctionTolerance',1e-4);
%         [sol, ~, ~] = solve(prob,x0,'Solver','ga','Options',opts);
% end
% Q_bias_x = sol.Q_bias_x;
% Q_bias_y = sol.Q_bias_y;
% Q_bias_z = sol.Q_bias_z;
% Q_theta_x = sol.Q_theta_x;
% Q_theta_y = sol.Q_theta_y;
% Q_theta_z = sol.Q_theta_z;
% V_mag = sol.V_mag;
% end

