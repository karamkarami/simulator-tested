function samples = udp_vbdr_spectrum(sys, targets, t, az)
%UDP_VBDR_SPECTRUM  Real IF capture for the TVR spectrometer (145..205 MHz).
%   The gate follows the baseband record, beyond the modelled clutter range.
%   Capture 102 us of spectrum and 25 us of receiver noise at 120 MHz.
%   The real ADC sees the first element's late echoes, jammers and noise
%   with an independent, fixed LO and no STC. The DDC never sees this gate.
v = sys.vbdr;
sys.fs = v.spectrumFs_Hz;
sys.nCh = 1;
sys.nAdc = v.nSpectrumGate;
sys.rxStart_s = v.spectrumStart_s;
sys.tAdc = (round(sys.rxStart_s*sys.fs) + (0:sys.nAdc-1)') / sys.fs;
sys.cfg.rx.stc.enable = false;
sys.rx.loShift = [];
lo = 145e6;
sys.rx.fLO_Hz = repmat(lo, sys.nAdc, 1);
sys.wave.short.fLO_Hz = lo;
sys.wave.short.fIF_Hz = sys.wave.short.fc_Hz - lo;
sys.wave.long.fLO_Hz = lo;
sys.wave.long.fIF_Hz = sys.wave.long.fc_Hz - lo;
spectrum = adc_sample(generate_rx_signal(sys, targets, t, az, []), sys);
% The noise reference retains the thermal and ADC noise settings.
sys.nAdc = v.nNoise;
sys.rxStart_s = v.spectrumEnd_s;
sys.tAdc = (round(sys.rxStart_s*sys.fs) + (0:sys.nAdc-1)') / sys.fs;
sys.cfg.rx.addLeakage = false;
sys.jammer.n = 0;
noise = adc_sample(generate_rx_signal(sys, [], t, az, []), sys);
samples = int16([spectrum; noise]);
end
