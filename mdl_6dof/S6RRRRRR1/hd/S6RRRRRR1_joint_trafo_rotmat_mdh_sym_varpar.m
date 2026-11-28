% Calculate homogenous joint transformation matrices for
% S6RRRRRR1
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [6x1]
%   Generalized joint coordinates (joint angles)
% pkin [18x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[a1,a2,a3,a4,a5,a6,alpha1,alpha2,alpha3,alpha4,alpha5,alpha6,d1,d2,d3,d4,d5,d6]';
% 
% Output:
% T_mdh [4x4x6]
%   homogenous transformation matrices for joint transformation (MDH)
%   Transformation matrices from one joint to the next (not: from base to joints)
% T_stack [(6+1)*3 x 4]
%   stacked matrices from T_mdh into one 2D array, last row left out.
%   Last row only contains [0 0 0 1].

% Quelle: HybrDyn-Toolbox
% Datum: 2026-11-28 12:19
% Revision: 05cfe754a3b58d1958e6f60508538bf5b2996c81 (2026-06-21)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function [T_mdh, T_stack] = S6RRRRRR1_joint_trafo_rotmat_mdh_sym_varpar(qJ, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(6,1),zeros(18,1)}
assert(isreal(qJ) && all(size(qJ) == [6 1]), ...
  'S6RRRRRR1_joint_trafo_rotmat_mdh_sym_varpar: qJ has to be [6x1] (double)');
assert(isreal(pkin) && all(size(pkin) == [18 1]), ...
  'S6RRRRRR1_joint_trafo_rotmat_mdh_sym_varpar: pkin has to be [18x1] (double)');

%% Symbolic Calculation
% From joint_transformation_mdh_rotmat_matlab.m
% OptimizationMode: 2
% StartTime: 2026-11-28 11:39:16
% EndTime: 2026-11-28 11:39:16
% DurationCPUTime: 0.06s
% Computational Cost: add. (18->18), mult. (36->36), div. (0->0), fcn. (84->24), ass. (0->25)
t602 = cos(qJ(1));
t601 = cos(qJ(2));
t600 = cos(qJ(3));
t599 = cos(qJ(4));
t598 = cos(qJ(5));
t597 = cos(qJ(6));
t596 = sin(qJ(1));
t595 = sin(qJ(2));
t594 = sin(qJ(3));
t593 = sin(qJ(4));
t592 = sin(qJ(5));
t591 = sin(qJ(6));
t590 = cos(pkin(7));
t589 = cos(pkin(8));
t588 = cos(pkin(9));
t587 = cos(pkin(10));
t586 = cos(pkin(11));
t585 = cos(pkin(12));
t584 = sin(pkin(7));
t583 = sin(pkin(8));
t582 = sin(pkin(9));
t581 = sin(pkin(10));
t580 = sin(pkin(11));
t579 = sin(pkin(12));
t1 = [t602, -t596, 0, pkin(1); t590 * t596, t590 * t602, -t584, -t584 * pkin(13); t584 * t596, t584 * t602, t590, t590 * pkin(13); t601, -t595, 0, pkin(2); t589 * t595, t589 * t601, -t583, -t583 * pkin(14); t583 * t595, t583 * t601, t589, t589 * pkin(14); t600, -t594, 0, pkin(3); t588 * t594, t588 * t600, -t582, -t582 * pkin(15); t582 * t594, t582 * t600, t588, t588 * pkin(15); t599, -t593, 0, pkin(4); t587 * t593, t587 * t599, -t581, -t581 * pkin(16); t581 * t593, t581 * t599, t587, t587 * pkin(16); t598, -t592, 0, pkin(5); t586 * t592, t586 * t598, -t580, -t580 * pkin(17); t580 * t592, t580 * t598, t586, t586 * pkin(17); t597, -t591, 0, pkin(6); t585 * t591, t585 * t597, -t579, -t579 * pkin(18); t579 * t591, t579 * t597, t585, t585 * pkin(18);];
T_stack = t1;
%% Postprocessing: Reshape Output
% Convert Maple format (2-dimensional tensor) to Matlab format (3-dimensional tensor)
% Fallunterscheidung der Initialisierung für symbolische Eingabe
if isa([qJ; pkin], 'double'), T_mdh = NaN(4,4,6);             % numerisch
else,                         T_mdh = sym('xx', [4,4,6]); end % symbolisch

for i = 1:6
  T_mdh(:,:,i) = [T_stack((i-1)*3+1 : 3*i, :);[0 0 0 1]];
end
