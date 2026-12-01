# Error State Extended Kalman Filter (ES-EKF) implementation for the orientation estimation of vertebrae
Matlab code to reproduce the results of the publication *Inertial Sensor-Based Estimation of Vertebral Orientation Changes for Image-Guided Spinal Surgery*.

# Important Files
* `visualize_errors.m`: Skript to produce the results (plots) of the paper
* `eskf_impl.m`: Implementation of the error state extended Kalman filter in a plain text file. The function is wrapped in Simulink `global_eskf_ws.slx` which serves as the integrator.
* `optimize_Q.m`: Script to tune the process noise covariance matrix `Q` of the ES-EKF.
* `align_trajectories.m`: Function to align the frames of the IMU and the ground truth for the given trajectories.
* `calibrate_marker.m`: Script to align the rigid frames of the IMU and the markers.
* `calibrate_imu_noise_bias.m`: Script to measure IMU noise and bias from static measurements.

## Matlab Toolboxes
* Simulink (integrator)
* Global Optimization Toolbox (optimization of covariance matrices)
* Optimization Toolbox (fmincon)
* Robotics System Toolbox (quaternions)
* ROS Toolbox (loading of ROS bags)

## One time setup for custom ROS messages
* In the ROS Toolbox Preferences, select the installed Python 3.9.X executable (notes below)
* Generate the messages in Matlab: `rosgenmsg('ros')`
* Follow the instructions in the Matlab command pane or their [website](https://www.mathworks.com/help/ros/ug/create-custom-messages-from-ros-package.html)

### Installation Python 3.9
* Python 3.9 is required in Matlab to generate the custom messages.
* Download python from the [website](https://www.python.org/downloads/)
* For Linux the source is recommended without installing it system-wide. Otherwise, you might brick your system installation.
