function packets = udp_make_vbdr(hdr, I, Q, vbdr)
%UDP_MAKE_VBDR  One TVR frame, two little-endian UDP datagrams.
%   The first carries interleaved I/Q of element 1. The second carries
%   hdr.spectrum, the signed real IF samples from the spectrum gate followed
%   by the noise gate (zero for IQ-only recordings).
%   Each has 8 uint16 metadata words, 32 system words, then int16 samples.
v = udp_vbdr_layout(vbdr.mode);
if ~isnumeric(I) || ~isnumeric(Q) || ~ismatrix(I) || ~isreal(I) || ~isreal(Q) || ...
        ~isequal(size(I), size(Q)) || isempty(I) || size(I, 1) ~= v.nDdc
    error('udp_make_vbdr: TVR mode %d requires %d I/Q samples per channel.', v.mode, v.nDdc);
end
% The FIR centre is rounded to the closest 120 MHz ADC sample.
if (isfield(hdr, 'ddcFs_Hz') && (~real_scalar(hdr.ddcFs_Hz) || hdr.ddcFs_Hz ~= v.ddcFs_Hz)) || ...
        (isfield(hdr, 'ddcT0_s') && (~real_scalar(hdr.ddcT0_s) || ...
         abs(double(hdr.ddcT0_s) - v.ddcT0_s) > 0.5/v.spectrumFs_Hz + 1e-12))
    error('udp_make_vbdr: TVR mode %d requires 2 MHz DDC starting at %.2f us.', v.mode, v.ddcT0_s*1e6);
end
if isfield(hdr, 'spectrum') && ~isempty(hdr.spectrum)
    if ~isnumeric(hdr.spectrum) || ~isreal(hdr.spectrum) || ~isvector(hdr.spectrum) || ...
            numel(hdr.spectrum) ~= v.nSpectrum
        error('udp_make_vbdr: TVR mode %d requires %d real IF samples.', v.mode, v.nSpectrum);
    end
    spectrum = int16(hdr.spectrum(:).');
else
    spectrum = zeros(1, v.nSpectrum, 'int16');
end
code = vbdr.codeIndex;
rf = vbdr.rfIndex;
if ~valid_counter(code, 3) || ~valid_counter(rf, 50)
    error('udp_make_vbdr: invalid TVR code index (0..3) or RF index (0..50).');
end
if isfield(vbdr, 'prtIndex') && ~valid_counter(vbdr.prtIndex, 3)
    error('udp_make_vbdr: invalid TVR PRT index (0..3).');
end
if ~real_scalar(hdr.antennaAz_deg)
    error('udp_make_vbdr: expected a finite antenna azimuth.');
end
if ~valid_counter(hdr.pulseNumber, inf)
    error('udp_make_vbdr: expected a nonnegative integer frame number.');
end
% Reduce integer counters before converting to double to retain all 32 low
% bits even when the source counter is a uint64 larger than flintmax.
if isinteger(hdr.pulseNumber)
    frame = double(bitand(uint64(hdr.pulseNumber), uint64(2^32-1)));
else
    frame = mod(double(hdr.pulseNumber), 2^32);
end
if isfield(hdr, 'prevPri_s') && ~isempty(hdr.prevPri_s)
    prevPri = hdr.prevPri_s;
else
    prevPri = hdr.pri_s;
end
if ~real_scalar(prevPri) || prevPri < 0 || round(double(prevPri)*1e6) > 65535
    error('udp_make_vbdr: previous PRT must round to 0..65535 microseconds.');
end
par = zeros(1, 32, 'uint16');
par(1) = mod(frame, 65536);                            % simulated PRF number
if isfield(hdr, 'prfNumber')                          % preserve the board's own counter on replay
    prf = hdr.prfNumber;
    if ~valid_counter(prf, 65535)
        error('udp_make_vbdr: invalid TVR PRF number (0..65535).');
    end
    par(1) = prf;
end
par(2) = mod(round(mod(double(hdr.antennaAz_deg), 360) * 65536 / 360), 65536);
par(4) = hex2dec('5555');
par(5) = round(double(prevPri) * 1e6);                        % previous PRT in us
par(9) = code;
par(10) = rf;

iq = int16([I(:, 1).'; Q(:, 1).']);
data = {iq(:).', spectrum};
counts = [v.nDdc, v.nSpectrum];
packets = cell(1, 2);
for j = 1:2
    meta = uint16([mod(frame, 65536), floor(frame/65536), 0, 0, 1, j-1, counts(j), v.packetBytes(j)]);
    words = [meta, par, typecast(data{j}, 'uint16')];
    % Emit low byte first, independent of the host byte order.
    packets{j} = reshape(uint8([bitand(words, 255); bitshift(words, -8)]), 1, []);
end
end

function yes = real_scalar(x)
yes = isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x);
end

function yes = valid_counter(x, maximum)
yes = real_scalar(x) && x >= 0 && x <= maximum && x == fix(x);
end
