% Prepare the CAD model of the Fanuc LR Mate 200iD/7H
%
% Input:
% RS
%   Instance of the robot class, initialized for the robot
% Name
%   Name of the robot model following the scheme "SxRRRyy"
% RobName
%   Name of the robot parameters. The CAD model refers to the parameter
%   set with the same name
%
% Output:
% RS
%   Robot class with initialized paths to the CAD model
%
% See also: serroblib_create_robot_class.m
% Source of the CAD model: https://github.com/ros-industrial/fanuc (license: BSD)
% fanuc_lrmate200id_support/urdf/lrmate200id7h_macro.xacro. The 7H is the
% 5-axis variant of the LR Mate 200iD. In the URDF, the meshes of link_3 and
% link_4 of the 6-axis robot are combined to body 3.
% The kinematic parameters of the parameter set S5RRRRR1_FANUC2 were
% determined from the joint origins of the URDF (a4 = sqrt(335^2+35^2) mm,
% angle offset beta = atan(35/335) in the reference angles of q3 and q4).
% Relation of the joint angles (URDF -> MDH):
% q1 = q1_urdf, q2 = q2_urdf - pi/2, q3 = -q3_urdf + pi/2 - beta,
% q4 = -q4_urdf - pi/2 + beta, q5 = q5_urdf.

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2026-11
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

function RS = S5RRRRR1_FANUC2_init_CAD(RS, Name, RobName)
N = RS.NJ;
% Path to this folder (where the CAD files are located)
repopath = fileparts(which('serroblib_path_init.m'));
CAD_basepath = fullfile(repopath, sprintf('mdl_%ddof', N), Name, sprintf('CAD_%s',RobName));
CAD_filenames = {'base_link.stl', 'link_1.stl', 'link_2.stl', 'link_3.stl', ...
  'link_4.stl', 'link_5.stl', 'link_6.stl'};
% Fixed commit (last change of the meshes) to keep the model reproducible
CAD_urlpath = ['https://raw.githubusercontent.com/ros-industrial/fanuc/', ...
  '70f545c103d755d31e24f697bea38b9b32ebcebb/fanuc_lrmate200id_support/meshes/lrmate200id/visual/'];

% Download the CAD files. The files shall not be checked into this repo to
% avoid license problems
for i = 1:length(CAD_filenames)
  if ~exist(fullfile(CAD_basepath, CAD_filenames{i}), 'file')
    try  % try to download the file if it is missing
      websave(fullfile(CAD_basepath, CAD_filenames{i}), ...
              [CAD_urlpath,  CAD_filenames{i}]); % URL to file on GitHub
      fprintf('Downloaded file %s from GitHub\n', CAD_filenames{i});
    catch
      warning('Error downloading the file: %s', CAD_filenames{i});
      CAD_filenames{i} = '';
    end
  end
end

% Transformation from the MDH frames to the URDF frames (= frames of the STL
% files). Determined by comparing the forward kinematics of the MDH model and
% the URDF (constant over 50 random joint angles with deviation < 2e-15).
beta = atan2(0.035, 0.335);
T_mdh_urdf = NaN(4,4,6);
T_mdh_urdf(:,:,1) = eye(4); % base
T_mdh_urdf(:,:,2) = eye(4); % body 1
T_mdh_urdf(:,:,3) = [0 0 1 0; 1 0 0 0; 0 1 0 0; 0 0 0 1]; % body 2
T_mdh_urdf(:,:,4) = [cos(beta) 0 sin(beta) 0; sin(beta) 0 -cos(beta) 0; 0 1 0 0; 0 0 0 1]; % body 3
T_mdh_urdf(:,:,5) = [0 0 1 0; 1 0 0 0; 0 1 0 0; 0 0 0 1]; % body 4
T_mdh_urdf(:,:,6) = [0 0 1 0; 0 1 0 0; -1 0 0 0; 0 0 0 1]; % body 5 (flange)

% Assignment of the STL files to the bodies (7H: link_3 and link_4 belong to
% body 3, link_4 is shifted by 35 mm there in the URDF). Colors as in the URDF
yellow = [0.96 0.76 0.0]; gray = 0.28*[1 1 1]; black = 0.15*[1 1 1];
I_body = [0 1 2 3 3 4 5];
T_visual = repmat(eye(4), 1, 1, 7);
T_visual(:,:,5) = transl([0;0;0.035]);
colors = {gray, yellow, yellow, yellow, yellow, yellow, black};
for i = 1:length(CAD_filenames)
  if isempty(CAD_filenames{i})
    continue
  end
  T_mdh_CAD = T_mdh_urdf(:,:,I_body(i)+1)*T_visual(:,:,i);
  RS.CAD_add(fullfile(CAD_basepath, CAD_filenames{i}), I_body(i), T_mdh_CAD, 1, colors{i});
end
