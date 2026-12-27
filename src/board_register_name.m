function [name, maximum] = board_register_name(addr, format)
%BOARD_REGISTER_NAME  Name and largest legal value of a control register.
if nargin >= 2 && strcmp(format, 'rddc')
    % The RDDC simulator allows byte reads and writes at all 256 addresses.
    maximum = 255;
    switch addr
        case 0,  name = 'Radar_Mode';
        case 1,  name = 'Code_index';
        case 2,  name = 'F1_Freq';
        case 3,  name = 'F2_Freq';
        case 5,  name = 'PRF_index';
        case 40, name = 'Operation_Mode';
        case {41, 42, 43, 44, 45, 46, 47, 48}
            names = {'STC_Main', 'STC_J1', 'STC_J2', 'STC_J3', 'Gain_Main', 'Gain_J1', 'Gain_J2', 'Gain_J3'};
            name = names{addr-40};
        case 49, name = 'Ext_Trig';
        case 50, name = 'RPM (simulator)';
        otherwise, name = 'unknown';
    end
    return
end

switch addr
    case 0,  name = 'Radar_Mode';     maximum = 1;    % 0 dual, 1 single
    case 1,  name = 'Code_index';     maximum = 3;
    case 2,  name = 'RF_Frequency';   maximum = 50;   % MHz above 150 MHz
    case 5,  name = 'PRT_index';      maximum = 3;
    case 40, name = 'Operation_Mode'; maximum = 1;    % 0 OPR, 1 Sim
    otherwise, name = 'unknown'; maximum = -1;
end
end
