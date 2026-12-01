function q = align_trajectories(q1,q2)
% align_trajectories Aligns quaternions in q2 to q1 using the mean rotation assuming convergence after 10% of the time
% outputs q so that q1 = q * q2

%% Mean rotation
q_i = q1(ceil(length(q1)/10):end) .* conj(q2(ceil(length(q1)/10):end));
q = meanrot(q_i);
% q = q_i(300);

%% Optimization based - does not work well inside another parallelized optimization loop and is slow
% rng default % For reproducibility
% % Setup optimization problem
% qopt = optimvar('qopt', 1, 4); %,'LowerBound',0,'UpperBound',1);
% obj = fcn2optimexpr(@align_costs, qopt, q1, q2);
% prob = optimproblem('Objective', obj);
% % rotations = unit quaternion
% prob.Constraints.unitquat = norm(qopt) == 1;

% % Solve using identity quaternions as initial value
% q0.qopt = [1, 0, 0, 0];
% opts = optimoptions(@fmincon, 'Display', 'none');
% [sol, costs] = solve(prob, q0, 'Solver', 'fmincon', 'Options', opts);

% % Rotation is unit quaternion - not enforced in optimization constraints
% q = normalize(quaternion(sol.qopt));

end

