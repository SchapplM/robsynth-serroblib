% Convert vector of modified DH parameters to kinematic parameter vector for
% S6RRRRRR1
%
% Input:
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
%
% Output:
% pkin [18x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[a1,a2,a3,a4,a5,a6,alpha1,alpha2,alpha3,alpha4,alpha5,alpha6,d1,d2,d3,d4,d5,d6]';

% Quelle: HybrDyn-Toolbox
% Datum: 2026-11-28 12:19
% Revision: 05cfe754a3b58d1958e6f60508538bf5b2996c81 (2026-06-21)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function pkin = S6RRRRRR1_mdhparam2pkin(beta_mdh, b_mdh, alpha_mdh, a_mdh, theta_mdh, d_mdh, qoffset_mdh)

% Aus parameter_kin_from_mdh_matlab.m
t1 = [a_mdh(1); a_mdh(2); a_mdh(3); a_mdh(4); a_mdh(5); a_mdh(6); alpha_mdh(1); alpha_mdh(2); alpha_mdh(3); alpha_mdh(4); alpha_mdh(5); alpha_mdh(6); d_mdh(1); d_mdh(2); d_mdh(3); d_mdh(4); d_mdh(5); d_mdh(6);];
pkin = t1;
