% Direkte kinematik für seriellen Roboter mit EE-Transformation für Kollisionsprüfung
%
% Eingabe:
% q
%   Gelenkwinkel des Roboters
% pkin
%   Kinematik-Parameter
% T_N_E
%   Transformationsmatrix EE-Segment-KS -> EE-KS
% I_EElink
%   Nummer des Segmentes, an dem der EE befestigt ist (0=Basis)
%
% Ausgabe:
% Tc_stack [(6+1+1)*3 x 4]
%   Gestapelte homogene Transformationsmatrizen für q (jew. ohne 0001-Zeile)
%   Letzter Eintrag: Endeffektor

% Quelle: HybrDyn-Toolbox
% Datum: 2026-11-28 12:19
% Revision: 05cfe754a3b58d1958e6f60508538bf5b2996c81 (2026-06-21)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2022-05
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

function Tc_stack = S6RRRRRR1_fkine_coll(q, pkin, T_N_E, I_EElink)

%% Init
%#codegen
%$cgargs {zeros(6,1),zeros(18,1),zeros(4,4),uint8(0)}

%% Berechnung, siehe S6RRRRRR1_constr2.m
Tc_stack = NaN(3*(6+2),4);
[Tc_ges, Tc_stack(1:end-3,:)] = S6RRRRRR1_fkine_fixb_rotmat_mdh_sym_varpar(q, pkin);
T_0_E_q = Tc_ges(:,:,I_EElink+1) * T_N_E;
Tc_stack(end-2:end,:) = T_0_E_q(1:3,:);

