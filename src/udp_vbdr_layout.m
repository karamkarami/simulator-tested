function v = udp_vbdr_layout(mode)
%UDP_VBDR_LAYOUT  Fixed TVR frame sizes and gates (indices are 1-based).
if ~isnumeric(mode) || ~isscalar(mode) || ~isreal(mode) || ~any(mode == [0 1])
    error('TVR VBDR requires mode 0 (dual pulse) or 1 (single pulse).');
end
v.mode = double(mode);
v.nPackets = 2;
v.spectrumFs_Hz = 120e6;
if mode == 0
    v.nDdc = 1939;
    v.zeroDelayIdx = [127 487];
    v.spectrumStart_s = 1000e-6;
else
    v.nDdc = 2240;
    v.zeroDelayIdx = 87;
    v.spectrumStart_s = 1128e-6;
end
v.ddcFs_Hz = 2e6;
v.ddcT0_s = (1.5 - v.zeroDelayIdx(1)) / v.ddcFs_Hz;  % centre of first sample
v.spectrumEnd_s = v.spectrumStart_s + 102e-6;
v.noiseEnd_s = v.spectrumEnd_s + 25e-6;
% The second datagram contains both consecutive IF gates in time order.
v.nSpectrumGate = round((v.spectrumEnd_s - v.spectrumStart_s) * v.spectrumFs_Hz);
v.nNoise = round((v.noiseEnd_s - v.spectrumEnd_s) * v.spectrumFs_Hz);
v.nSpectrum = v.nSpectrumGate + v.nNoise;
v.packetBytes = 80 + [4*v.nDdc, 2*v.nSpectrum];
end
