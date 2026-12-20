function [name, maximum] = board_register_name(addr)
%BOARD_REGISTER_NAME  Name and largest legal value of a TVR board register.
switch addr
    case 0,  name = 'Radar_Mode';     maximum = 1;    % 0 dual, 1 single
    case 1,  name = 'Code_index';     maximum = 3;
    case 2,  name = 'RF_Frequency';   maximum = 50;   % MHz above 150 MHz
    case 5,  name = 'PRT_index';      maximum = 3;
    case 40, name = 'Operation_Mode'; maximum = 1;    % 0 OPR, 1 Sim
    otherwise, name = 'unknown'; maximum = -1;
end
end
