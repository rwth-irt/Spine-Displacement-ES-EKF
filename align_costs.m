function [costs] = align_costs(q,q1,q2)
% align_cost Calculates the quadratic sum of quaternion distances.
%   transforms elements of q2 using q and compares them to q1 = dist(q1, q*q2)
q2_aligned = normalize(quaternion(q)) * normalize(quaternion(q2));
costs = sum(dist(normalize(quaternion(q1)), normalize(q2_aligned)).^2);

% Only optimizing roll and pitch does not improve results
% q1_eul_rad = quat2eul(q1,"ZYX");
% q2_eul_rad = quat2eul(q2_aligned, "ZYX");
% mse_zyx = mean((q1_eul_rad - q2_eul_rad).^2);
% costs = mse_zyx(2) + mse_zyx(3);
end
