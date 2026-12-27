function export_receiver_config(cfg, fileName)
%EXPORT_RECEIVER_CONFIG  Write the receiver configuration for the C receiver (radar_receiver_<os>/, <os> = windows or linux: receiver_dir.m).
%
%   EXPORT_RECEIVER_CONFIG(cfg, fileName) runs setup_radar(cfg) and writes
%   everything the C receiver needs to process the DDC output that the
%   simulator streams over UDP (DBF matrix, pulse compression filters:
%   matched or, for a phase code, mismatch; range axes, CPI length, MTI
%   weights, Doppler window and noise gains, CFAR method, window, factor and
%   tested range cells, CFAR detector (CA, GO, SO, OS), noise floor of the SNR, plot extraction and tracker
%   settings, clutter filter, peak interpolation). Export again
%   whenever cfg changes, before starting the C receiver. Default file:
%   both radar_receiver_windows/config/radar_config.bin and
%   radar_receiver_linux/config/radar_config.bin.
%
%   Without MATLAB: the C program radar_export_config of the receiver project
%   (CLion run configuration of the same name) reads radar_config.m itself and
%   writes the same file (see the receiver README).
%
%   File format (little-endian): 8 bytes 'RADRXCFG', uint32 version (2),
%   uint32 number of records, then per record: char name[32] (zero padded),
%   uint32 type (0 = real, 1 = complex), uint32 rows, uint32 cols, and
%   rows*cols doubles in column-major order (complex: re, im pairs).

root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'src'));
if nargin < 1, cfg = radar_config(); end
if nargin < 2 || isempty(fileName)
    fileNames = {fullfile(root, 'radar_receiver_windows', 'config', 'radar_config.bin'), ...
                 fullfile(root, 'radar_receiver_linux',  'config', 'radar_config.bin')};
else
    fileNames = {fileName};                         % explicit destination: write only that file
end
[dumpFolder, dumpMaxPris] = udp_dump_folder(cfg);
sys = setup_radar(cfg);

r = {};                                              % {name, value} pairs
r{end+1} = {'nCh', sys.nCh};
r{end+1} = {'nChUsed', sys.nChUsed};                  % DBF elements (cfg.rx.nChannelsUsedDbf) ...
r{end+1} = {'chDbf', sys.chDbf - 1};                  % ... their numbers, 0-based (the columns of W)
r{end+1} = {'nBeams', sys.nBeams};
r{end+1} = {'dbfEnabled', double(sys.dbf.enabled)};
if sys.dbf.enabled
    r{end+1} = {'W', sys.dbf.W};
end
r{end+1} = {'beamU', sys.dbf.beamU};
r{end+1} = {'slcEnabled', double(sys.slc.enable)};   % sidelobe canceller after pulse compression
if sys.slc.enable
    r{end+1} = {'chSlc', sys.slc.ch - 1};             % auxiliary elements, 0-based (cfg.rx.nChannelsUsedSlc)
    r{end+1} = {'slcMethod', sys.slc.method};         % 0 QRD-SMI, 1 QRD-RLS, 2 NLMS
    r{end+1} = {'slcSmiLoading_dB', sys.slc.smiLoading_dB};
    r{end+1} = {'slcRlsLambda', sys.slc.rlsLambda};
    r{end+1} = {'slcRlsDelta_dB', sys.slc.rlsDelta_dB};
    r{end+1} = {'slcNlmsMu', sys.slc.nlmsMu};
    r{end+1} = {'slcNlmsEps', sys.slc.nlmsEps};
    r{end+1} = {'slcNlmsLoading_dB', sys.slc.nlmsLoading_dB};
    r{end+1} = {'slcWeightMemory', sys.slc.weightMemory_pri};   % mean of the weights over PRIs
end
r{end+1} = {'tilt_deg', sys.ant.tilt_deg};
r{end+1} = {'height_m', sys.ant.height_m};
r{end+1} = {'rate_dps', sys.ant.rate_dps};
r{end+1} = {'rpm', sys.ant.rpm};                        % rotation speed of the mode [rev/min] (information)
r{end+1} = {'azBeamwidth_deg', sys.ant.azBeamwidth_deg};
r{end+1} = {'maxRange_m', cfg.rx.maxRange_m};
r{end+1} = {'nDdc', sys.nDdc};
r{end+1} = {'fsOut_Hz', sys.fsOut};
names = {'short', 'long'};
for i = 1:2
    wv = sys.wave.(names{i});
    r{end+1} = {[names{i} '_enable'], double(wv.enable)};     % sub-pulse on (cfg.wave.<pulse>.enable)
    r{end+1} = {[names{i} '_fc_Hz'], wv.fc_Hz};               % its carrier (cfg.wave.<pulse>.fc_Hz)
    r{end+1} = {[names{i} '_lambda_m'], wv.lambda_m};
    if ~wv.enable, continue; end                              % (a sub-pulse that is off: nothing else)
    r{end+1} = {[names{i} '_beamU'], wv.beamU};               % beam directions on its carrier
    r{end+1} = {[names{i} '_rxFirst'], wv.rxIdx(1) - 1};        % receive interval (PRI header), 0-based
    r{end+1} = {[names{i} '_rxCount'], numel(wv.rxIdx)};
    r{end+1} = {[names{i} '_ddcFirst'], wv.ddcIdx(1) - 1};      % pulse compression input, 0-based (its
    r{end+1} = {[names{i} '_ddcCount'], numel(wv.ddcIdx)};      % samples outside the interval are zero)
    if sys.slc.enable                                         % compressed cells referred to the 0-based DDC record
        r{end+1} = {[names{i} '_slcTrainFirst'], wv.rxIdx(1) - 1 + wv.slcTrainIdx(1) - 1};
        r{end+1} = {[names{i} '_slcTrainCount'], numel(wv.slcTrainIdx)};
    end
    r{end+1} = {[names{i} '_nTaps'], numel(wv.mfTaps)};
    r{end+1} = {[names{i} '_nRange'], wv.nRange};
    r{end+1} = {[names{i} '_taps'], complex(wv.mfTaps)};
    r{end+1} = {[names{i} '_range_m'], wv.range_m};
    r{end+1} = {[names{i} '_delay_s'], wv.delay_s};
    r{end+1} = {[names{i} '_testFirst'], wv.testIdx(1) - 1};    % CFAR-tested range cells (0-based)
    r{end+1} = {[names{i} '_testCount'], max(0, wv.testIdx(2) - wv.testIdx(1) + 1)};
    isCode = strcmpi(wv.type, 'phasecode');                   % pulse compression (the taps above are
    r{end+1} = {[names{i} '_waveform'], double(isCode)};      % the matched or the mismatch filter)
    r{end+1} = {[names{i} '_compression'], double(strcmp(wv.compression, 'mismatch'))};
    r{end+1} = {[names{i} '_nChips'], isCode * round(wv.width_s / wv.chip_s)};
    r{end+1} = {[names{i} '_mfShift'], wv.mfShift};
    r{end+1} = {[names{i} '_pulse'], complex(waveform_envelope(wv, ((0:round(wv.width_s*sys.fsOut)-1) + 0.5) / sys.fsOut))};
                                                              % the pulse at the DDC rate (C tests)
end
r{end+1} = {'cpiLength', sys.cpi.length};
r{end+1} = {'nStagger', sys.nStagger};
r{end+1} = {'staggered', double(sys.staggered)};
r{end+1} = {'mtiCoeffs', sys.mtiCoeffs};                  % canceller or FIR filter (cfg.mti.type)
r{end+1} = {'mtiType', double(strcmp(sys.mti.type, 'fir'))};   % 0 canceller, 1 FIR (information)
r{end+1} = {'nRows', sys.cpi.nRows};
r{end+1} = {'rowLen', sys.cpi.rowLen};
r{end+1} = {'nfft', sys.dop.nfft};
r{end+1} = {'dopWindow', sys.dop.window};
r{end+1} = {'noiseGain', reshape(sys.dop.noiseGain, 1, [])};
r{end+1} = {'mtiMaxRange_m', sys.mti.maxRange_m};    % clutter filter only up to this range (Inf = all cells)
r{end+1} = {'noiseGainBypass', reshape(sys.dop.noiseGainBypass, 1, [])};   % noise gain of the unfiltered cells
r{end+1} = {'dopFreq_Hz', sys.dop.f_Hz};
r{end+1} = {'notchBins', sys.dop.notchBins};
if strcmp(sys.dop.method, 'nufft')                    % staggered PRF, cfg.proc.staggerDoppler = 'nufft'
    [K, nOut, nS] = size(sys.dop.nufft.A);
    r{end+1} = {'dopplerMethod', 1};                  % 0 FFT (fixed PRF, de-interleaved rows), 1 NUFFT
    r{end+1} = {'zeroBin', sys.dop.zeroBin - 1};      % bin of zero velocity, 0-based (-1: not on the grid)
    r{end+1} = {'nufftA', complex(reshape(permute(sys.dop.nufft.A, [1 3 2]), K*nS, nOut))};   % row (p-1)*K + j
    r{end+1} = {'nufftBypassGain', sys.dop.nufft.bypassGain};        % [K x nStagger]
end
r{end+1} = {'notchMaxRange_m', sys.cfar.notchMaxRange_m};
r{end+1} = {'medianToMean', sys.dop.medianToMean};
r{end+1} = {'cfarMethod', find(strcmp(sys.cfar.method, {'2d', 'range', 'doppler'})) - 1};   % 0 2-D, 1 range, 2 Doppler
r{end+1} = {'guardRange', sys.cfar.guardRange};      % window of the selected method (0 = none in that dimension)
r{end+1} = {'trainRange', sys.cfar.trainRange};
r{end+1} = {'guardDoppler', sys.cfar.guardDoppler};
r{end+1} = {'trainDoppler', sys.cfar.trainDoppler};
r{end+1} = {'nTrain', sys.cfar.nTrain};
r{end+1} = {'alpha', sys.cfar.alpha};               % threshold factor of the selected detector
r{end+1} = {'alphaMin', sys.cfar.alphaMin};         % lowest factor (cfg.cfar.maxPfa)
r{end+1} = {'cfarType', find(strcmp(sys.cfar.type, {'ca', 'go', 'so', 'os', 'ce'})) - 1};   % 0 CA, 1 GO, 2 SO, 3 OS, 4 CE
r{end+1} = {'cfarNHalf', sys.cfar.nHalf};            % GO, SO: training cells per half window
r{end+1} = {'cfarOsK', sys.cfar.osK};                % OS: rank of the statistic
r{end+1} = {'cfarCeKeep', sys.cfar.ceKeep};          % CE: training cells averaged (the others are censored)
if strcmp(sys.cfar.type, 'ce')                       % CE: distribution of the statistic [log z; log G] (Pfa)
    r{end+1} = {'cfarCeTable', cfar_ce_table(sys.cfar.nTrain, sys.cfar.ceKeep, sys.dop.nLooks)};
end
r{end+1} = {'cfarNoiseScale', sys.cfar.noiseScale};  % noise estimate = statistic / this
r{end+1} = {'nLooks', sys.dop.nLooks};               % Pfa of the threshold
r{end+1} = {'sidelobeMargin_dB', cfg.prune.sidelobeMargin_dB};
r{end+1} = {'snrNoise', double(strcmp(sys.report.snrNoise, 'cfar'))};   % SNR noise: 0 median, 1 CFAR window
r{end+1} = {'dopplerInterp', double(sys.report.dopplerInterp)};          % peak interpolation (peak_interpolation.m)
r{end+1} = {'elevationInterp', double(sys.report.elevationInterp)};
r{end+1} = {'minHits', max(1, ceil(cfg.extract.minExtent_deg / ...
                       (sys.ant.rate_dps * mean(sys.pri) * cfg.proc.updateEvery)))};
r{end+1} = {'maxMiss', cfg.extract.maxMiss};
r{end+1} = {'updateEvery', cfg.proc.updateEvery};
r{end+1} = {'consolePlots', double(cfg.console.plots)};   % print every plot (receiver default)
rdRate = 10;                                         % range-Doppler maps per second of the PPI tab
if isfield(cfg.display, 'rdRate_Hz') && ~isempty(cfg.display.rdRate_Hz), rdRate = cfg.display.rdRate_Hz; end
r{end+1} = {'rdRate_Hz', rdRate};
r{end+1} = {'minExtent_deg', cfg.extract.minExtent_deg};
r{end+1} = {'meanPri_s', mean(sys.pri)};
if isfield(sys, 'mode')                               % radar mode (information): its number
    r{end+1} = {'radarMode', sys.mode.active};
end
% (information) the DDC record (manual: cfg.rx.manualDdc, nDdc, ddcT0_s), the code / mismatch pair of
% every sub-pulse (0: no phase code) and the (T, w) pair of the staggered PRF (0: not staggered)
r{end+1} = {'ddcRecord', [double(sys.ddcRecord.manual), sys.ddcT0_s]};
r{end+1} = {'codeIndex', [sys.wave.short.codeIndex, sys.wave.long.codeIndex]};
r{end+1} = {'staggerSet', sys.staggerSet};
r{end+1} = {'priSequence_s', reshape(sys.pri, 1, [])};   % the PRIs of the stagger (fixed PRF: one)
r{end+1} = {'udpFormat', double(strcmp(sys.vbdr.format, 'vbdr'))};   % the DDC stream: 0 'rddc', 1 'vbdr'
if ~isempty(dumpFolder)                              % optional UTF-8 byte row, absent when disabled
    r{end+1} = {'udpDumpFolder', double(unicode2native(dumpFolder, 'UTF-8'))};
end
if dumpMaxPris >= 0                                  % absent for unlimited or disabled captures
    r{end+1} = {'udpDumpMaxPris', dumpMaxPris};
end
% Scan-to-scan PRF: the slow-time settings above are those of PRF 1; one set per PRF of the
% scans (prefix s2s<j>_). The receiver selects set j with the stagger index of the PRI header
% (= the number of the PRF of the scan) and restarts the CPIs when it changes.
r{end+1} = {'scan2scan', double(sys.scan2scan)};
if sys.scan2scan
    r{end+1} = {'prfScan_Hz', sys.prfScan_Hz};
    for j = 1:numel(sys.prfProfiles)
        sj = select_prf_profile(sys, j);
        pre = sprintf('s2s%d_', j);
        r{end+1} = {[pre 'pri_s'], sj.pri}; %#ok<AGROW>
        r{end+1} = {[pre 'cpiLength'], sj.cpi.length}; %#ok<AGROW>
        r{end+1} = {[pre 'rowLen'], sj.cpi.rowLen}; %#ok<AGROW>
        r{end+1} = {[pre 'nfft'], sj.dop.nfft}; %#ok<AGROW>
        r{end+1} = {[pre 'dopWindow'], sj.dop.window}; %#ok<AGROW>
        r{end+1} = {[pre 'noiseGain'], reshape(sj.dop.noiseGain, 1, [])}; %#ok<AGROW>
        r{end+1} = {[pre 'noiseGainBypass'], reshape(sj.dop.noiseGainBypass, 1, [])}; %#ok<AGROW>
        r{end+1} = {[pre 'dopFreq_Hz'], sj.dop.f_Hz}; %#ok<AGROW>
        r{end+1} = {[pre 'notchBins'], sj.dop.notchBins}; %#ok<AGROW>
        r{end+1} = {[pre 'minHits'], max(1, ceil(cfg.extract.minExtent_deg / ...
                    (sys.ant.rate_dps * sj.pri * cfg.proc.updateEvery)))}; %#ok<AGROW>
        r{end+1} = {[pre 'trackVrSpan'], sj.track.vrSpan}; %#ok<AGROW>
        r{end+1} = {[pre 'trackVrSpanPulse'], [sj.track.vrSpanPulse.short, sj.track.vrSpanPulse.long]}; %#ok<AGROW>
    end
end
tk = sys.track;                                      % tracker (track_setup.m): EKF or PMBM
r{end+1} = {'trackEnable', double(tk.enable)};
r{end+1} = {'trackDim', tk.dim};
r{end+1} = {'trackSigma', [sqrt(diag(tk.R)).', zeros(1, 3 - tk.dim)]};   % range [m], az, el [rad]
r{end+1} = {'trackModel', double(strcmp(tk.model, 'ca'))};                 % 0 constant velocity, 1 constant acceleration
r{end+1} = {'trackQ', [tk.q, zeros(1, 3 - tk.dim)]};                      % per axis [m^2/s^3] (CV), [m^2/s^5] (CA)
r{end+1} = {'trackSigmaV0', tk.sigmaV0};
r{end+1} = {'trackSigmaA0', tk.sigmaA0};
r{end+1} = {'trackBatchGap_s', tk.batchGap_s};                            % GNN batch
r{end+1} = {'trackBatchMax_s', tk.batchMax_s};
r{end+1} = {'trackGate', tk.gate};
r{end+1} = {'trackUseVr', double(tk.useVr)};                              % radial velocity measurement
r{end+1} = {'trackVrUnambiguous', double(tk.vrUnambiguous)};
r{end+1} = {'trackSigmaVr', sqrt(tk.Rvr)};
r{end+1} = {'trackVrSpan', tk.vrSpan};
r{end+1} = {'trackVrSpanPulse', [tk.vrSpanPulse.short, tk.vrSpanPulse.long]};   % on the carrier of each sub-pulse
r{end+1} = {'trackGateVr', tk.gateVr};
r{end+1} = {'trackConfirmHits', tk.confirmHits};
r{end+1} = {'trackMaxMissTentative', tk.maxMissTentative};
r{end+1} = {'trackMaxMiss', tk.maxMiss};
r{end+1} = {'trackMinSpeed', tk.minSpeed_mps};                          % delete slower tracks [m/s] (0 = off)
r{end+1} = {'scanTime_s', tk.scanTime_s};
r{end+1} = {'trackMethod', find(strcmp(tk.method, {'ekf', 'pmbm', 'tomht'})) - 1};   % 0 EKF (tracker_ekf.c), 1 PMBM
                                                                         % (tracker_pmbm.c), 2 TOMHT (tracker_tomht.c)
r{end+1} = {'trackAz0_deg', tk.az0_deg};                                 % antenna azimuth at t = 0 (PMBM looks)
if any(strcmp(tk.method, {'pmbm', 'tomht'}))                            % PMBM / TOMHT with IMM-UKF (track_setup.m)
    m = tk.pmbm;
    r{end+1} = {'pmbmPd', m.pd};
    r{end+1} = {'pmbmPs', m.ps};
    r{end+1} = {'pmbmLogLambda', [m.logLambdaC, m.logLambdaU, m.logVrDensity]};   % false plots, undetected targets, 1/vrSpan
    r{end+1} = {'pmbmMaxHyp', m.maxHyp};
    r{end+1} = {'pmbmPrune', [m.logHypPrune, m.rPrune, m.rConfirm, m.rDelete]};
    r{end+1} = {'pmbmModels', cellfun(@(x) find(strcmp(x, {'cv', 'ca', 'ct'})) - 1, m.models)};   % 0 CV, 1 CA, 2 CT
    r{end+1} = {'pmbmMu0', m.mu0};
    r{end+1} = {'pmbmSwitchLambda', m.switchLambda};
    r{end+1} = {'pmbmQCv', [m.qCv, zeros(1, 3 - tk.dim)]};
    r{end+1} = {'pmbmQCa', [m.qCa, zeros(1, 3 - tk.dim)]};
    r{end+1} = {'pmbmQCt', [m.qCt, zeros(1, 3 - tk.dim)]};
    r{end+1} = {'pmbmTurn', [m.qTurn, m.sigmaTurn0, m.sigmaClimb0]};
    r{end+1} = {'pmbmUnused', [m.varUnusedA, m.varUnusedW]};
    r{end+1} = {'pmbmUkf', [m.ukfScale, m.Wm(1), m.Wc(1), m.Wm(2)]};      % scale, weights of the centre and the others
    r{end+1} = {'pmbmTiming', [m.latency_s, m.maintStep_s]};
end
if strcmp(tk.method, 'tomht')                                            % TOMHT: its hypothesis management
    q = tk.tomht;
    r{end+1} = {'tomhtParams', [q.pd, q.maxHyp, q.kBest, q.logHypPrune, q.nScan, q.confirmScore, q.deleteScore, q.pDelete]};
end

for kFile = 1:numel(fileNames)
    fileName = fileNames{kFile};
    folder = fileparts(fileName);
    if ~isempty(folder) && ~exist(folder, 'dir'), mkdir(folder); end
    fid = fopen(fileName, 'w', 'ieee-le');
    if fid < 0, error('Cannot write %s', fileName); end
    cleanFile = onCleanup(@() fclose(fid));
    fwrite(fid, 'RADRXCFG', 'char');
    fwrite(fid, [2 numel(r)], 'uint32');
    for i = 1:numel(r)
        name = r{i}{1};
        isCplx = ~isreal(r{i}{2});                 % before double(): it drops the complex flag of a
        value = double(r{i}{2});                   % value without imaginary part (real phase code)
        nameBytes = zeros(1, 32);
        nameBytes(1:numel(name)) = double(name);
        fwrite(fid, nameBytes, 'uint8');
        fwrite(fid, [isCplx, size(value, 1), size(value, 2)], 'uint32');
        if ~isCplx
            fwrite(fid, value(:), 'double');
        else
            fwrite(fid, [real(value(:)).'; imag(value(:)).'], 'double');
        end
    end
    clear cleanFile;                              % close before reporting / next destination
    fprintf('Receiver configuration (%d records, %s PRF) written to %s\n', numel(r), cfg.prf.mode, fileName);
end
end
