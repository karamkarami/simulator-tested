function v = udp_vbdr_layout(mode)
%UDP_VBDR_LAYOUT  Fixed TVR frame sizes, board indices and IQ sample positions.
if ~isnumeric(mode) || ~isscalar(mode) || ~isreal(mode) || ~any(mode == [0 1])
    error('TVR VBDR requires mode 0 (dual pulse) or 1 (single pulse).');
end
v.mode = double(mode);
v.nPackets = 2;
v.spectrumFs_Hz = 120e6;
if mode == 0
    v.nDdc = 1812;
    v.zeroDelayIdx = [127 487];
    v.nSpectrum = 1200;
    v.spectrumStart_s = 1000e-6;
else
    v.nDdc = 2144;
    v.zeroDelayIdx = 87;
    v.nSpectrum = 600;
    v.spectrumStart_s = 1100e-6;
end
v.ddcFs_Hz = 2e6;
% The board numbers the first transmitted cell 127 (dual) or 87 (single).
% Its index bias cancels when converting to one-based payload positions.
v.zeroDelaySample = v.zeroDelayIdx - v.zeroDelayIdx(1) + 1;
v.ddcT0_s = 0.5 / v.ddcFs_Hz;  % centre of the first cell after the trigger
v.spectrumEnd_s = v.spectrumStart_s + 50e-6;
v.noiseEnd_s = v.spectrumEnd_s + 25e-6;
v.packetBytes = 80 + [4*v.nDdc, 2*v.nSpectrum];
end
