function v = vbdr_setup(cfg, sys, priMin)
%VBDR_SETUP  Validate TVR sample timing and register values for the active mode.
%   RDDC retains the simulator's independent carrier, gain and STC settings.
v.format = 'rddc';
if isfield(cfg, 'udp') && isfield(cfg.udp, 'format') && ~isempty(cfg.udp.format)
    v.format = lower(cfg.udp.format);
end
if ~ischar(v.format) || ~any(strcmp(v.format, {'rddc', 'vbdr'}))
    error('cfg.udp.format must be ''rddc'' or ''vbdr''.');
end
isVbdr = strcmp(v.format, 'vbdr');

if isVbdr
    v = udp_vbdr_layout(sys.mode.active);
    v.format = 'vbdr';
    if ~isequal(sys.chDbf, 1) || ~isempty(sys.chSlc)
        error('TVR VBDR carries one IQ channel: cfg.rx.nChannelsUsedDbf must be 1 or [], with no SLC elements.');
    end
    if ~isequal(sys.pulseOn, [v.mode == 0, true]) || sys.nDdc ~= v.nDdc || ...
            sys.fsOut ~= v.ddcFs_Hz || sys.fs ~= v.spectrumFs_Hz || abs(sys.ddcT0_s - v.ddcT0_s) > 0.5/sys.fs + 1e-12
        error('TVR VBDR mode %d requires %d IQ samples at 2 MHz, ddcT0_s = %.2f us and a 120 MHz ADC.', ...
              v.mode, v.nDdc, v.ddcT0_s*1e6);
    end
    tx = [sys.wave.short.tTx_s sys.wave.long.tTx_s];
    if any(abs(tx(sys.pulseOn) - (v.zeroDelayIdx - v.zeroDelayIdx(1))/sys.fsOut) > 1e-12)
        error('TVR VBDR transmit times must match the zero-delay indices of mode %d.', v.mode);
    end
    if priMin < v.noiseEnd_s - 1e-12
        error('TVR VBDR mode %d needs a PRI covering the noise gate through %.0f us.', v.mode, 1e6*v.noiseEnd_s);
    end
    port = field_or(field_or(cfg.udp, 'vbdr', struct()), 'port', 7121);
    if ~isscalar(port) || ~isreal(port) || port ~= round(port) || port < 1 || port > 65535
        error('cfg.udp.vbdr.port must be a UDP port in 1 ... 65535.');
    end
    v.port = port;
    codes = [sys.wave.short.codeIndex sys.wave.long.codeIndex];
    codes = codes(sys.pulseOn & codes > 0);
    if any(codes > 4) || numel(unique(codes)) > 1
        error('TVR VBDR needs one shared codeIndex, a phase-code pair in 1 ... 4.');
    end
    v.codeIndex = max([1 codes]) - 1;
    v.prtIndex = max(0, sys.staggerSet - 1);
    if v.prtIndex > 3
        error('TVR VBDR needs a staggerSet in 1 ... 4.');
    end
end

% carriers (F1 = short pulse, F2 = long pulse)
v.fcMin_Hz = field_or(cfg, 'fcMin_Hz', 150e6);
v.fcMax_Hz = field_or(cfg, 'fcMax_Hz', 200e6);
if ~isscalar(v.fcMin_Hz) || ~isscalar(v.fcMax_Hz) || ~(v.fcMin_Hz > 0) || ~(v.fcMax_Hz >= v.fcMin_Hz) || ...
        mod(v.fcMin_Hz, 1e6) ~= 0 || mod(v.fcMax_Hz, 1e6) ~= 0 || v.fcMax_Hz - v.fcMin_Hz > 255e6
    error(['cfg.fcMin_Hz and cfg.fcMax_Hz must be whole MHz, fcMin_Hz <= fcMax_Hz <= fcMin_Hz + 255 MHz ', ...
           '(the F1 / F2 registers hold carrier - fcMin in MHz, one byte).']);
end
names = {'short', 'long'};
f = [NaN NaN];
for i = 1:2
    wv = cfg.wave.(names{i});
    if isfield(wv, 'enable') && ~wv.enable, continue; end
    fc = cfg.fc;
    if isfield(wv, 'fc_Hz') && ~isempty(wv.fc_Hz), fc = wv.fc_Hz; end
    ok = mod(fc, 1e6) == 0 && fc >= v.fcMin_Hz && fc <= v.fcMax_Hz;
    if isVbdr && (~ok || fc < 150e6 || fc > 200e6)
        error('TVR VBDR carrier cfg.wave.%s.fc_Hz must be a whole MHz in the configured range within 150 ... 200 MHz.', names{i});
    end
    if ok
        f(i) = (fc - v.fcMin_Hz) / 1e6;
    end
end
if isVbdr
    if sys.pulseOn(1) && f(1) ~= f(2)
        error('TVR VBDR uses one RF index. Both carriers must be equal.');
    end
    v.rfIndex = (sys.wave.long.fc_Hz - 150e6) / 1e6;
end
v.f1 = f(1);
v.f2 = f(2);

% board settings of the mode and the operation mode
b = struct();
if isfield(cfg, 'board'), b = cfg.board; end
v.stcOptions  = options(b, 'stcOptions',  'cfg.board.stcOptions');
v.stc         = values(b, 'stc', v.stcOptions, 'cfg.board.stc', 'stcOptions');
v.gainOptions = options(b, 'gainOptions', 'cfg.board.gainOptions');
v.gain        = values(b, 'gain', v.gainOptions, 'cfg.board.gain', 'gainOptions');
v.nOperationModes = field_or(b, 'nOperationModes', 1);
v.operationMode   = field_or(b, 'operationMode', 1);
if ~isscalar(v.nOperationModes) || v.nOperationModes ~= round(v.nOperationModes) || v.nOperationModes < 1 || ...
        v.nOperationModes > 255
    error('cfg.board.nOperationModes must be a whole number 1 ... 255.');
end
if isVbdr
    if ~isscalar(v.operationMode) || ~ismember(v.operationMode, [0 1])
        error('TVR cfg.board.operationMode must be 0 (operational) or 1 (simulation).');
    end
elseif ~isscalar(v.operationMode) || v.operationMode ~= round(v.operationMode) || ...
        v.operationMode < 1 || v.operationMode > v.nOperationModes
    error('cfg.board.operationMode must be a whole number 1 ... cfg.board.nOperationModes = %d.', v.nOperationModes);
end
end

function x = field_or(s, f, def)
x = def;
if isfield(s, f) && ~isempty(s.(f)), x = s.(f); end
end

function n = options(b, f, path)
n = [4 4 4 4];
if isfield(b, f) && ~isempty(b.(f)), n = b.(f); end
if ~isnumeric(n) || numel(n) ~= 4 || any(n ~= round(n)) || any(n < 1) || any(n > 255)
    error('%s must hold 4 whole numbers 1 ... 255 (options of Main, J1, J2, J3).', path);
end
n = reshape(double(n), 1, 4);
end

function x = values(b, f, n, path, listName)
x = [1 1 1 1];
if isfield(b, f) && ~isempty(b.(f)), x = b.(f); end
if ~isnumeric(x) || numel(x) ~= 4 || any(x ~= round(x)) || any(x < 1) || any(reshape(x, 1, 4) > n)
    error('%s must hold 4 whole numbers 1 ... cfg.board.%s (Main, J1, J2, J3).', path, listName);
end
x = reshape(double(x), 1, 4);
end
