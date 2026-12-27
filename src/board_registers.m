function [regs, format] = board_registers(cfg, sys)
%BOARD_REGISTERS  Initial control registers, indexed by address + 1.
%   RDDC recordings carry no register bank. For replay (empty sys), use
%   the active mode in radar_config without loading the processing chain.
if isempty(sys)
    v = vbdr_setup(cfg, struct(), []);     % RDDC carrier offsets and board settings
else
    v = sys.vbdr;
end
regs = zeros(256, 1);
regs(40+1) = v.operationMode;
if ~isfield(v, 'format') || strcmp(v.format, 'vbdr')
    format = 'vbdr';
    regs(0+1) = v.mode;
    regs(1+1) = v.codeIndex;
    regs(2+1) = v.rfIndex;
    regs(5+1) = v.prtIndex;
    return
end

format = 'rddc';
if isfield(cfg, 'modes'), regs(0+1) = cfg.modes.active; end
% The first enabled phase-coded pulse selects the one-based code. LFM
% and non-staggered PRFs leave their respective index registers at zero.
for pulse = {'short', 'long'}
    wv = cfg.wave.(pulse{1});
    if (~isfield(wv, 'enable') || isempty(wv.enable) || wv.enable) && strcmpi(wv.type, 'phasecode')
        regs(1+1) = selected(wv, 'codeIndex', 'availableCodes');
        break
    end
end
if ~isnan(v.f1), regs(2+1) = v.f1; end
if ~isnan(v.f2), regs(3+1) = v.f2; end
if strcmpi(cfg.prf.mode, 'staggered')
    regs(5+1) = selected(cfg.prf, 'staggerSet', 'availableStaggerSets');
end
regs((41:44)+1) = v.stc;
regs((45:48)+1) = v.gain;
regs(50+1) = mod(round(selected(cfg.ant, 'rpm', 'availableRpm')), 256);
end

function x = selected(s, field, options)
% As in setup_radar, an empty selection uses the first available value.
x = 1;
if isfield(s, field) && ~isempty(s.(field))
    x = s.(field);
elseif isfield(s, options) && ~isempty(s.(options))
    x = s.(options)(1);
end
end
