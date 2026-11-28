% Convert vector of kinematic parameters to modified DH parameters of
% S6RRRRRR1
%
% Input:
% pkin [18x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[a1,a2,a3,a4,a5,a6,alpha1,alpha2,alpha3,alpha4,alpha5,alpha6,d1,d2,d3,d4,d5,d6]';
%
% Output: MDH parameter in order of transformation
% beta_mdh [6x1]
%   Rotation around z
% b_mdh [6x1]
%   Translation along z
% alpha_mdh [6x1]
%   Rotation around x
% a_mdh [6x1]
%   Translation along x
% theta_mdh [6x1]
%   Rotation around z
% d_mdh [6x1]
%   Translation along z
% qoffset_mdh [6x1]
%   Offset on joint coordinate q

% Quelle: HybrDyn-Toolbox
% Datum: 2026-11-28 12:19
% Revision: 05cfe754a3b58d1958e6f60508538bf5b2996c81 (2026-06-21)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function [beta_mdh, b_mdh, alpha_mdh, a_mdh, theta_mdh, d_mdh, qoffset_mdh] = S6RRRRRR1_pkin2mdhparam(pkin)

%% Init
%#codegen
%$cgargs {zeros(18,1)}
assert(isreal(pkin) && all(size(pkin) == [18 1]), ...
  'S6RRRRRR1_pkin2mdhparam: Kinematic parameters pkin have to be [18x1] (double)');

%% Zuweisung der Parameter


% Aus parameters_mdh_beta_matlab.m
t1 = [0; 0; 0; 0; 0; 0;];
beta_mdh = t1;

% Aus parameters_mdh_b_matlab.m
t1 = [0; 0; 0; 0; 0; 0;];
b_mdh = t1;

% Aus parameters_mdh_alpha_matlab.m
t1 = [pkin(7); pkin(8); pkin(9); pkin(10); pkin(11); pkin(12);];
alpha_mdh = t1;

% Aus parameters_mdh_a_matlab.m
t1 = [pkin(1); pkin(2); pkin(3); pkin(4); pkin(5); pkin(6);];
a_mdh = t1;

% Aus parameters_mdh_theta_matlab.m
t1 = [0; 0; 0; 0; 0; 0;];
theta_mdh = t1;

% Aus parameters_mdh_d_matlab.m
t1 = [pkin(13); pkin(14); pkin(15); pkin(16); pkin(17); pkin(18);];
d_mdh = t1;

% Aus parameters_mdh_qoffset_matlab.m
t1 = [0; 0; 0; 0; 0; 0;];
qoffset_mdh = t1;
