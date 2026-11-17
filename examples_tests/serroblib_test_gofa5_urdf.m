% Test of the ABB GoFa 5 entry S6RRRRRR10_ABB1 in serrob_mdlbib (models.csv):
% forward kinematics of the SerRob class vs. the ROS-Industrial URDF
% (github.com/ros-industrial/abb, abb_crb15000_support/urdf/
% crb15000_5_95_macro.xacro, branch noetic-devel, commit ed89b96).
% The URDF agrees with the DH table in Refalo, Bonev, Gosselin, ICRA 2026
% (Table I), from which the parameters were taken.
% Joint angles q_abb as in the ABB controller; database coordinates
% q_db = SIGN.*q_abb + QDB0 (QDB0 = column "just" of models.csv).
% Axes 2, 3 and 6 are flipped (VZ = -1) so that all alpha are 0 or 90 deg.
% The EE frame of the class is ABB's tool0 rotated by 180 deg (same origin).

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2026-11
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

clear; clc;
set(groot, 'DefaultFigureVisible', 'off');
[RS, PS] = serroblib_create_robot_class('S6RRRRRR10', 'S6RRRRRR10_ABB1');
fprintf('%s: %s\n', RS.mdlname, RS.descr);
disp(table((1:6)', PS.alpha*180/pi, 1e3*PS.a, 1e3*PS.d, PS.qmin*180/pi, PS.qmax*180/pi, ...
  PS.vmax*180/pi, PS.qref*180/pi, 'VariableNames', ...
  {'i', 'alpha_deg', 'a_mm', 'd_mm', 'qmin_deg', 'qmax_deg', 'vmax_degs', 'qref_deg'}));

SIGN = [1; -1; -1; 1; 1; -1];
QDB0 = [0; 90; 0; 0; 0; -180]*pi/180;
% URDF chain: joint origins (m) and axes
O = [0 0 0.265; 0 0 0; 0 0 0.444; 0 0 0.110; 0.470 0 0; 0.101 0 0.080];
A = [0 0 1; 0 1 0; 0 1 0; 1 0 0; 0 1 0; 1 0 0];
fk_urdf = @(q) urdf_fk(q, O, A);

% constant transformation URDF link_6 -> last body frame of the class, from q_abb = 0
T0 = RS.fkineEE(QDB0);
E = fk_urdf(zeros(6,1)) \ T0;
fprintf('URDF link_6 -> MDH frame 6 (from q = 0):\n'); disp(round(E, 12));
% random joint angles
rng(0);
err = 0;
for k = 1:1000
  q_abb = (2*rand(6,1)-1)*pi;
  T_cls = RS.fkineEE(SIGN.*q_abb + QDB0);
  T_ref = fk_urdf(q_abb) * E;
  err = max(err, max(max(abs(T_cls - T_ref))));
end
fprintf('max. deviation class vs. URDF over 1000 random poses: %.2e (m, -)\n', err);
fprintf('flange at q_abb = 0: [%.1f %.1f %.1f] mm (URDF: [571 0 899])\n', 1e3*T0(1:3,4));
assert(err < 1e-10, 'GoFa: forward kinematics does not match the URDF');
assert(all(abs(E(1:3,4)) < 1e-12), 'GoFa: EE origin differs from the URDF flange');

% numerical IK as a function check (no closed-form IK for the GoFa)
q_abb = [30; 20; -40; 50; 60; -70]*pi/180;
T_soll = RS.fkineEE(SIGN.*q_abb + QDB0);
[q_ik, Phi] = RS.invkin2(T_soll(1:3,:), RS.qref + 0.2*ones(6,1));
fprintf('numerical IK: |Phi| = %.1e, |T(q_ik) - T_soll| = %.1e\n', max(abs(Phi)), ...
  max(max(abs(RS.fkineEE(q_ik) - T_soll))));
fprintf('Test passed.\n');

function T = urdf_fk(q, O, A)
T = eye(4);
for i = 1:6
  T = T * [eye(3), O(i,:)'; 0 0 0 1] * [axang2r(A(i,:), q(i)), zeros(3,1); 0 0 0 1];
end
end

function R = axang2r(u, phi)
% rotation about a coordinate axis u (unit vector) by phi (Rodrigues)
K = [0 -u(3) u(2); u(3) 0 -u(1); -u(2) u(1) 0];
R = eye(3) + sin(phi)*K + (1-cos(phi))*K*K;
end
