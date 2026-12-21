function results = run_radar_sim(cfg)
%RUN_RADAR_SIM  Simulation of a rotating VHF (170 MHz) search radar with elevation DBF.
%
%   results = RUN_RADAR_SIM()    runs the simulation with radar_config().
%   results = RUN_RADAR_SIM(cfg) runs it with a modified configuration.
%
%   Processing chain of every PRI (a short and then a long sub-pulse):
%     1. Signal generation : radar equation per target (Swerling 1), clutter, Tx
%                            leakage and thermal noise on the 30 MHz IF, receiver
%                            gain, 48 elements, fs = 120 MHz, 16-bit ADC (12.7 ENOB)
%     2. Recording         : raw ADC data of every PRI -> <rawFolder>/pulse_<n>.mat
%                            (optional, cfg.io.saveRaw)
%     3. DDC               : I/Q mixer (cos / -sin 30 MHz), two fixed-point filter
%                            stages with decimation 10 and 6 (valid convolutions),
%                            signed 16-bit I/Q output (optional recording to
%                            <ddcFolder>/ddc_<n>.mat, cfg.io.saveDdc, and UDP streaming)
%                            TVR also sends and records the real IF gate in hdr.spectrum.
%     4. DBF               : 48 elements -> 21 elevation beams (off for 1 element)
%     5. Pulse compression : per beam and auxiliary element, then optional SLC
%     6. CPI buffers       : circular buffers holding the pulses of one CPI (the
%                            time a target stays in the 3 dB azimuth beam)
%     7. MTI + Doppler     : 3-pulse canceller + FFT over the CPI (fixed PRF), or
%                            stagger MTI + de-interleaving + FFT + NCI (staggered PRF)
%     8. CFAR              : on every range-Doppler map (2-D, 1-D range or 1-D
%                            Doppler window, cfg.cfar.method)
%     9. Pruning           : local peaks only; interpolation of the peaks in Doppler
%                            and elevation (cfg.report.dopplerInterp / elevationInterp);
%                            azimuth peak picking (plots)
%    10. Tracking          : EKF on the plots, 2-D or 3-D, constant velocity or
%                            constant acceleration, GNN association (optional, cfg.track),
%                            or (cfg.track.method = 'pmbm') the PMBM multi-target tracker
%                            with IMM-UKF state estimation (CV, CA, coordinated turn)
%    11. PPI display       : updated while the radar is running: plots and/or the
%                            CFAR detections before the extractor, or the raw video
%                            (DDC output averaged over the elements), tracks, mean
%                            processing time of every block (also of the display
%                            and of the console output); the CFAR threshold can
%                            be changed in the PPI panel
%
%   results.plots holds the extracted plots (time, azimuth, range, elevation,
%   ambiguous radial velocity, SNR, pulse type). results.tracker holds the
%   tracks at the end and the log of all track updates (track_update.m).
%   results.timing_us is the mean time per PRI of DBF, pulse compression, MTI,
%   Doppler, detection (CFAR + pruning), peak interpolation, plot extractor,
%   tracking, console output (progress lines) and display (PPI updates and the
%   video of the PPI) [us]. When enabled, SLC time is appended as entry 11.
%   results.priTime_s is the time of every simulated PRI (simulation,
%   processing, display): with cfg.udp.enable the DDC output of
%   one PRI is sent per loop, so this is also the period of the UDP stream.
%   results.adcClipped holds the fraction of the ADC samples of the receive
%   intervals at full scale (mean over the PRIs and worst PRI, adc_overload.m);
%   above cfg.adc.overloadWarn a warning tells to reduce cfg.rx.gain_dB.

if nargin < 1, cfg = radar_config(); end
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'src'));
rng(cfg.sim.seed);
tStart = tic;

%% Setup
sys   = setup_radar(cfg);
sched = pulse_schedule(sys);
targets = draw_target_rcs(cfg.targets, max(sched.scan) + 1, cfg.sim.swerling);   % RCS of every antenna pass
names = {'short', 'long'};
if cfg.console.enable
    print_summary(sys, sched);
    results.budget = print_snr_budget(sys, cfg.targets);
end

clut = [];
if cfg.clutter.enable
    clut = clutter_init(sys);
end
if cfg.io.saveRaw && ~exist(cfg.io.rawFolder, 'dir')
    mkdir(cfg.io.rawFolder);
end
if cfg.io.saveDdc && ~exist(cfg.io.ddcFolder, 'dir')
    mkdir(cfg.io.ddcFolder);
end
saveMf  = isfield(cfg.io, 'saveMf') && cfg.io.saveMf;          % matched filter / Doppler outputs per PRI
saveDop = isfield(cfg.io, 'saveDoppler') && cfg.io.saveDoppler;
if saveMf && ~exist(cfg.io.mfFolder, 'dir'), mkdir(cfg.io.mfFolder); end
if saveDop && ~exist(cfg.io.dopplerFolder, 'dir'), mkdir(cfg.io.dopplerFolder); end
if ~exist(cfg.io.outFolder, 'dir')
    mkdir(cfg.io.outFolder);
end
udp = [];
if cfg.udp.enable
    udp = udp_sender_open(cfg.udp, sys.vbdr);
    closeUdp = onCleanup(@() udp_sender_close(udp));   %#ok<NASGU> closes it at the end, also after an error
end
board = [];                                             % VBDR: the simulator answers the board commands
if cfg.udp.enable && strcmp(sys.vbdr.format, 'vbdr')
    board = board_sim_open(cfg, sys, cfg.console.enable);
    closeBoard = onCleanup(@() board_sim_close(board)); %#ok<NASGU>
end
ppi = [];
detLog = [];
showPpi = cfg.display.enable;
if showPpi && exist('OCTAVE_VERSION', 'builtin') && isempty(available_graphics_toolkits())
    warning('run_radar_sim: no graphics toolkit (e.g. octave-cli): the PPI display is switched off.');
    showPpi = false;
end
want = struct('raw', '', 'beam', 1, 'rd', false);   % what the PPI shows: raw data map, range-Doppler map
if showPpi
    ppi = ppi_init(sys);
    detLog = detection_log_init(cfg.display.maxDetections);   % CFAR detections for the PPI
    [~, want] = ppi_update(ppi, sys, 0, 0, 1, []);
    ppi.video = ppi_video_reset(ppi.video, want.raw, want.beam);
end
rdSlice = {[], []};  rdDets = {zeros(0, 3), zeros(0, 3)};   % range-Doppler map of the selected beam
rdRate = 10;  rdLast = -inf;                                % maps per second (cfg.display.rdRate_Hz)
if isfield(cfg.display, 'rdRate_Hz') && ~isempty(cfg.display.rdRate_Hz) && cfg.display.rdRate_Hz > 0
    rdRate = cfg.display.rdRate_Hz;
end

for i = 1:2
    p = names{i};
    buf.(p) = cpi_buffer_init(sys.nBeams, sys.wave.(p).nRange, sys.cpi.length);
    ext.(p) = plot_extractor_init(sys.dop.nfft);
end
plots = [];
tracker = track_init(sys.track);
slcState = struct('short', [], 'long', []);   % sidelobe canceller: weights / QRD state per sub-pulse
blockUs = zeros(1, 10 + sys.slc.enable);   % preserve indices 1:10, optional SLC in 11
nProcessed = 0;
wasActive = false;
% Plot extraction options: minimum azimuth extent -> minimum number of CPI detections
extractOpt = cfg.extract;
extractOpt.minHits = extract_min_hits(sys);
extractOpt.flush = false;
flushOpt = extractOpt;
flushOpt.flush = true;

clipSum = 0;  clipMax = 0;  clipWarned = false;     % ADC overload (adc_overload.m)
timingPrev = struct('us', blockUs, 'n', 0);            % block times at the previous display update
priTime = nan(1, sched.nPulses);                    % time of every simulated PRI (= the UDP send period)

tLast = 0;                                          % time of the newest processed PRI

%% Pulse loop
for k = 1:sched.nPulses
    t  = sched.time_s(k);
    az = sched.az_deg(k);

    % Scan-to-scan PRF: a scan with another PRF closes the open plots (to the tracker, with the
    % Doppler axis of their scan) and restarts the CPI buffers with the settings of the new PRF
    if sys.scan2scan && sched.prfIdx(k) ~= sys.prfProfile
        swPlots = [];
        for i = 1:2
            [ext.(names{i}), newPlots] = plot_extractor(ext.(names{i}), [], flushOpt);
            plots = [plots, newPlots]; %#ok<AGROW>
            swPlots = [swPlots, newPlots]; %#ok<AGROW>
        end
        if sys.track.enable && ~isempty(swPlots)
            tracker = track_update(tracker, swPlots, tLast);
        end
        sys = select_prf_profile(sys, sched.prfIdx(k));
        tracker.p.vrSpanPulse = sys.track.vrSpanPulse;
        tracker.p.vrSpan = sys.track.vrSpan;
        for i = 1:2
            buf.(names{i}) = cpi_buffer_init(sys.nBeams, sys.wave.(names{i}).nRange, sys.cpi.length);
            ext.(names{i}) = plot_extractor_init(sys.dop.nfft);
        end
        extractOpt.minHits = extract_min_hits(sys);
        flushOpt.minHits = extractOpt.minHits;
        rdSlice = {[], []};  rdDets = {zeros(0, 3), zeros(0, 3)};
        if cfg.console.enable
            fprintf('  scan %d: PRF %.1f Hz (scan-to-scan PRF %d of %d), CPI %d pulses, FFT %d\n', sched.scan(k), ...
                    1/sys.pri, sys.prfProfile, numel(sys.prfProfiles), sys.cpi.length, sys.dop.nfft);
        end
    end

    % Skipped sector: restart the CPI buffers and close the open plots
    if ~sched.active(k)
        if wasActive
            gapPlots = [];
            for i = 1:2
                p = names{i};
                buf.(p) = cpi_buffer_init(sys.nBeams, sys.wave.(p).nRange, sys.cpi.length);
                [ext.(p), newPlots] = plot_extractor(ext.(p), [], flushOpt);
                plots = [plots, newPlots]; %#ok<AGROW>
                gapPlots = [gapPlots, newPlots]; %#ok<AGROW>
            end
            if sys.track.enable                     % at the last PRI before the gap (as the C receiver)
                tracker = track_update(tracker, gapPlots, sched.time_s(k-1), true);
            end
        end
        wasActive = false;
        continue
    end
    wasActive = true;
    tPri = tic;

    % 1) Received signal of all elements and ADC
    clutterIf = [];
    if ~isempty(clut)
        clutterIf = clutter_signal(clut, sys, az, t);
    end
    adcData = adc_sample(generate_rx_signal(sys, targets, t, az, clutterIf), sys);
    clip = adc_overload(adcData, sys);
    clipSum = clipSum + clip;  clipMax = max(clipMax, clip);
    if clip > cfg.adc.overloadWarn && ~clipWarned
        warning(['ADC overload: %.1f%% of the receive samples of PRI %d (az %.1f deg) are at full scale; ', ...
                 'clipped clutter and targets give false plots. Reduce cfg.rx.gain_dB (%g dB at %g MHz) ', ...
                 'or %s.'], 100*clip, k, az, cfg.rx.gain_dB, cfg.fc/1e6, stc_advice(cfg));
        clipWarned = true;
    end

    % 2) Raw data recording
    hdr = pulse_header(sys, sched, k);
    if strcmp(sys.vbdr.format, 'vbdr')
        hdr.spectrum = udp_vbdr_spectrum(sys, targets, t, az);
    end
    if cfg.io.saveRaw
        save_pulse_file(cfg.io.rawFolder, cfg.io.matFormat, hdr, adcData);
    end

    % 3) DDC of the whole record (both sub-pulses), recording and streaming of its output
    [I, Q] = ddc(adcData, sys);                         % signed 16 bit [nDdc x nElements]
    if cfg.io.saveDdc
        save_ddc_file(cfg.io.ddcFolder, cfg.io.matFormat, hdr, I, Q);
    end
    if ~isempty(udp)
        udp = udp_send_pulse(udp, hdr, I, Q);
        board = board_sim_poll(board);                  % commands of the receiver (printed, answered)
    end
    if strcmp(want.raw, 'video')                        % video of the PPI (display time)
        tb = tic;
        ppi.video = ppi_video_add(ppi.video, I(:, sys.chDbf), Q(:, sys.chDbf), az, t);   % the DBF elements
        blockUs(10) = blockUs(10) + 1e6*toc(tb);
    end
    prof = {[], []};                                    % DBF / MF / SLC output of the selected beam (PPI)
    mfOut = struct('short', [], 'long', []);            % recordings of this PRI (cfg.io.saveMf / saveDoppler)
    dopOut = struct('short', [], 'long', []);
    bb = complex(single(I(:, sys.chDbf)), single(Q(:, sys.chDbf)));   % the DBF elements (cfg.rx.nChannelsUsedDbf)
    if sys.slc.enable                                   % the auxiliary elements of the SLC
        bbAux = complex(single(I(:, sys.slc.ch)), single(Q(:, sys.slc.ch)));
    end

    % 4-9) Processing chain, separately for the short and the long sub-pulse
    priPlots = [];
    for i = 1:2
        p  = names{i};
        wv = sys.wave.(p);
        if ~wv.enable, continue; end                    % sub-pulse switched off (cfg.wave.<pulse>.enable)
        seg = ddc_segment(bb, wv);                      % DDC samples of this sub-pulse
        tb = tic;
        if sys.dbf.enabled
            bm = digital_beamforming(seg, sys.dbf.W);   % [nBeams x nSamples]
        else
            bm = seg.';                                 % single element: no beamforming
        end
        blockUs(1) = blockUs(1) + 1e6*toc(tb);
        if strcmp(want.raw, 'dbf'), prof{i} = bm(min(want.beam, size(bm, 1)), :); end
        tb = tic;
        rp = matched_filter(bm, wv);                    % [nBeams x nRange]
        if sys.slc.enable
            aux = matched_filter(ddc_segment(bbAux, wv).', wv);   % identical taps and range alignment
        end
        blockUs(2) = blockUs(2) + 1e6*toc(tb);
        if strcmp(want.raw, 'mf'), prof{i} = rp(min(want.beam, size(rp, 1)), :); end
        if saveMf, mfOut.(p) = rp; end
        if k == cfg.display.rangeProfilePulse
            plot_range_profile(rp, wv, cfg.display.rangeProfileAxis);
        end
        if sys.slc.enable
            tb = tic;
            train = wv.slcTrainIdx;
            [rp, slcState.(p)] = sidelobe_canceller(slcState.(p), rp, aux, rp(:, train), aux(:, train), sys.slc);
            blockUs(11) = blockUs(11) + 1e6*toc(tb);
            if strcmp(want.raw, 'slc'), prof{i} = rp(min(want.beam, size(rp, 1)), :); end
        end

        tb = tic;                                       % CPI buffer and clutter filter
        buf.(p) = cpi_buffer_push(buf.(p), rp, sched.staggerIdx(k), az, t);
        if buf.(p).count == sys.cpi.length && mod(buf.(p).nPushed, cfg.proc.updateEvery) == 0
            [cpi, info] = cpi_buffer_read(buf.(p));
            y  = mti_filter(cpi, sys.mtiCoeffs, info.staggerIdx, wv.mtiCells, sys.mtiBypass);
            blockUs(3) = blockUs(3) + 1e6*toc(tb);
            tb = tic;
            rd = doppler_process(y, sys, wv.mtiCells, info.staggerIdx);  % [nBeams x nRange x nfft]
            blockUs(4) = blockUs(4) + 1e6*toc(tb);
            if saveDop, dopOut.(p) = single(rd); end
            tb = tic;
            [isDet, noise] = cfar_detect(rd, sys, wv);
            dets = prune_peaks(isDet, rd, noise, sys, wv);
            reports = detection_reports(dets, rd, sys, wv, info, false);
            blockUs(5) = blockUs(5) + 1e6*toc(tb);
            tb = tic;                                   % Doppler and elevation of the peaks
            reports = peak_interpolation(reports, rd, sys);
            blockUs(6) = blockUs(6) + 1e6*toc(tb);
            if want.rd                                  % range-Doppler tab: the selected beam (display time)
                tb = tic;
                b = min(want.beam, size(rd, 1));
                rdSlice{i} = reshape(rd(b, :, :), size(rd, 2), size(rd, 3));
                mine = [reports.beam] == b;
                rdDets{i} = [[reports(mine).range_m].', [reports(mine).dIdx].', [reports(mine).power].'];
                blockUs(10) = blockUs(10) + 1e6*toc(tb);
            end
            if ~isempty(detLog)                         % (for the PPI: counted as display time)
                tb = tic;
                detLog = detection_log_add(detLog, reports);
                blockUs(10) = blockUs(10) + 1e6*toc(tb);
            end
            tb = tic;
            [ext.(p), newPlots] = plot_extractor(ext.(p), reports, extractOpt);
            blockUs(7) = blockUs(7) + 1e6*toc(tb);
            plots = [plots, newPlots]; %#ok<AGROW>
            priPlots = [priPlots, newPlots]; %#ok<AGROW>
        else
            blockUs(3) = blockUs(3) + 1e6*toc(tb);
        end
    end
    if saveMf                                           % recordings of the block outputs
        mfOut.shortRange_m = sys.wave.short.range_m;  mfOut.longRange_m = sys.wave.long.range_m;
        save_block_file(cfg.io.mfFolder, 'mf', cfg.io.matFormat, hdr, mfOut);
    end
    if saveDop && (~isempty(dopOut.short) || ~isempty(dopOut.long))
        dopOut.shortRange_m = sys.wave.short.range_m;  dopOut.longRange_m = sys.wave.long.range_m;
        dopOut.f_Hz = sys.dop.f_Hz;  dopOut.v_mps = sys.dop.v_mps;
        dopOut.shortV_mps = -sys.dop.f_Hz * sys.wave.short.lambda_m / 2;
        dopOut.longV_mps  = -sys.dop.f_Hz * sys.wave.long.lambda_m / 2;
        dopOut.azCenter_deg = info.azCenter_deg;  dopOut.tCenter_s = info.tCenter_s;
        save_block_file(cfg.io.dopplerFolder, 'doppler', cfg.io.matFormat, hdr, dopOut);
    end
    if any(strcmp(want.raw, {'dbf', 'mf', 'slc'}))      % DBF / MF / SLC output of the selected beam (display time)
        tb = tic;
        ppi.video = ppi_video_add_row(ppi.video, ppi_profile_row(ppi.video, want.raw, prof), az, t);
        blockUs(10) = blockUs(10) + 1e6*toc(tb);
    end
    if sys.track.enable                                 % 10) tracking (also deletes old tracks)
        tb = tic;
        tracker = track_update(tracker, priPlots, t);
        blockUs(8) = blockUs(8) + 1e6*toc(tb);
    end
    nProcessed = nProcessed + 1;

    % 11) Display
    if ~isempty(ppi) && mod(nProcessed, cfg.display.updateEvery) == 0
        tb = tic;
        % block times: mean over the PRIs since the previous display update (a
        % change, e.g. a lower CFAR threshold, shows at once, not diluted in
        % the mean since the start)
        nInt = nProcessed - timingPrev.n;
        rdMap = [];
        if want.rd && (~isempty(rdSlice{1}) || ~isempty(rdSlice{2})) && t - rdLast >= 1 / rdRate
            rdLast = t;
            rdMap = ppi_rd_map(ppi.video, sys, rdSlice, [rdDets{1}; rdDets{2}], want.beam, t, az);
        end
        old = want;
        [sys, want] = ppi_update(ppi, sys, az, t, sched.scan(k), plots, detLog.M(1:detLog.n, :), ...
                         track_report(tracker), (blockUs - timingPrev.us) / nInt, nInt, ppi.video, rdMap);   % may set a new CFAR threshold
        if ~strcmp(old.raw, want.raw) || old.beam ~= want.beam   % other raw data: a new map
            ppi.video = ppi_video_reset(ppi.video, want.raw, want.beam);
        end
        if old.beam ~= want.beam || ~want.rd
            rdSlice = {[], []};  rdDets = {zeros(0, 3), zeros(0, 3)};
        end
        timingPrev = struct('us', blockUs, 'n', nProcessed);
        blockUs(10) = blockUs(10) + 1e6*toc(tb);
    end
    if cfg.console.enable && mod(nProcessed, 500) == 0
        tb = tic;
        fprintf('  pulse %6d (az %6.1f deg): %d plots so far, %.0f s elapsed\n', k, az, numel(plots), toc(tStart));
        blockUs(9) = blockUs(9) + 1e6*toc(tb);
    end
    priTime(k) = toc(tPri);
    tLast = t;
end

%% Close the remaining plots, associate the last GNN batch
endPlots = [];
for i = 1:2
    p = names{i};
    [ext.(p), newPlots] = plot_extractor(ext.(p), [], flushOpt);
    plots = [plots, newPlots]; %#ok<AGROW>
    endPlots = [endPlots, newPlots]; %#ok<AGROW>
end
lastActive = find(sched.active, 1, 'last');
if sys.track.enable && ~isempty(lastActive)
    tracker = track_update(tracker, endPlots, sched.time_s(lastActive), true);
end
if ~isempty(ppi) && ishandle(ppi.fig)               % (the user may have closed the window)
    ppi_update(ppi, sys, sched.az_deg(end), sched.time_s(end), sched.scan(end), plots, detLog.M(1:detLog.n, :), ...
               track_report(tracker), blockUs / max(nProcessed, 1), [], ppi.video);
    print(ppi.fig, fullfile(cfg.io.outFolder, 'ppi.png'), '-dpng');
end

results.plots      = plots;
results.tracker    = tracker;
results.timing_us  = blockUs / max(nProcessed, 1);
results.sys        = sys;
results.targets    = targets;                       % incl. the RCS of every scan (rcsScan)
results.nProcessed = nProcessed;
results.runTime_s  = toc(tStart);
results.adcClipped = struct('mean', clipSum / max(nProcessed, 1), 'max', clipMax);   % fraction of the receive samples
results.priTime_s  = priTime(sched.active);         % loop time of every simulated PRI (incl. the display)
if cfg.console.enable
    if cfg.console.plots
        print_plots(plots);
    else
        fprintf('\nExtracted plots: %d (list switched off: cfg.console.plots)\n', numel(plots));
    end
    fprintf('ADC samples at full scale in the receive intervals: %.3f%% (mean), %.3f%% (worst PRI)\n', ...
            100*results.adcClipped.mean, 100*results.adcClipped.max);
    if sys.track.enable && cfg.console.plots
        print_tracks(tracker);
    end
    fprintf('Mean processing time per PRI [us]: DBF %.0f, pulse compression %.0f, ', results.timing_us(1:2));
    if sys.slc.enable, fprintf('SLC %.0f, ', results.timing_us(11)); end
    fprintf(['MTI %.0f, Doppler %.0f, ' ...
             'CFAR %s + pruning %.0f, peak interpolation %.0f, extractor %.0f, tracking %.0f, console %.0f, ' ...
             'display %.0f\n'], results.timing_us(3:4), sys.cfar.label, results.timing_us(5:10));
    fprintf('%d PRIs simulated and processed in %.1f s (%.1f ms per PRI)\n', nProcessed, ...
        results.runTime_s, 1e3*results.runTime_s/max(nProcessed, 1));
end
end

function print_summary(sys, sched)
% Short description of the simulated radar.
cfg = sys.cfg;
fprintf('\n=== Rotating search radar simulation ===\n');
if sys.dbf.enabled, dbfText = sprintf('%d beams', sys.nBeams); else, dbfText = 'no beamforming'; end
fprintf('fc = %.2f GHz, Pt = %.0f kW, NF = %.1f dB, %d element(s) -> %s\n', cfg.fc/1e9, ...
    cfg.tx.peakPower_W/1e3, cfg.rx.noiseFigure_dB, sys.nCh, dbfText);
fprintf('DBF elements %s', element_text(sys.chDbf));
if sys.slc.enable
    fprintf(', SLC %s with the auxiliary elements %s', upper(sys.slc.algorithm), element_text(sys.slc.ch));
end
fprintf('\n');
for k = 1:sys.jammer.n
    fprintf(['Jammer %d: az %.1f deg, el %.1f deg, %.1f km, ERP %g W, %.1f MHz at %.2f MHz: %.1f dB above ', ...
             'the noise of an element in the DDC band (antenna toward it)\n'], k, sys.jammer.az_deg(k), ...
        sys.jammer.el_deg(k), sys.jammer.range_m(k)/1e3, cfg.jammer.erp_W(k), sys.jammer.bandwidth_Hz(k)/1e6, ...
        sys.jammer.fc_Hz(k)/1e6, sys.jammer.jnr_dB(k));
end
if isfield(sys, 'mode')
    fprintf('Radar mode %d ''%s'' (modes of this program: %s): short %s, long %s\n', sys.mode.active, ...
        sys.mode.name, num2str(sys.mode.available(:).'), wave_text(sys.wave.short), wave_text(sys.wave.long));
end
if sys.scan2scan
    fprintf('PRF mode: scan2scan, PRF of the scans %s Hz (in turn), %g rpm, azimuth beamwidth %.2f deg\n', ...
        mat2str(round(sys.prfScan_Hz*10)/10), sys.ant.rpm, sys.ant.azBeamwidth_deg);
else
    fprintf('PRF mode: %s, mean PRI = %.0f us, %g rpm, azimuth beamwidth %.2f deg\n', cfg.prf.mode, ...
        mean(sys.pri)*1e6, sys.ant.rpm, sys.ant.azBeamwidth_deg);
end
fprintf('ADC record: %.1f ... %.1f us of the PRI, IF %.0f MHz (%d samples, %.1f MB per PRI)\n', ...
    sys.rxStart_s*1e6, sys.tAdc(end)*1e6, sys.fIF/1e6, sys.nAdc, sys.nAdc*sys.nCh*2/2^20);
recTxt = 'automatic';  if sys.ddcRecord.manual, recTxt = 'manual: cfg.rx.nDdc, cfg.rx.ddcT0_s'; end
fprintf('DDC record (%s): %d samples per PRI, the first at %.3f us\n', recTxt, sys.nDdc, sys.ddcT0_s*1e6);
fprintf(['Receiver gain %.0f dB: thermal noise at the ADC %.1f LSB rms (%.1f dBFS), ADC noise %.1f LSB, ', ...
         'Tx leakage %.0f dBm at the ADC, DDC output noise %.2f LSB rms (I or Q); SNR loss of the ADC noise ', ...
         '%.2f dB, of the 16-bit DDC output %.2f dB\n'], cfg.rx.gain_dB, ...
    sys.adc.sigmaTh, 20*log10(sys.adc.sigmaTh*sqrt(2)/sys.adc.fullScale), sys.adc.sigmaAdc, ...
    10*log10(sys.rx.leakAmp^2/2 * sys.rx.voltGain^2 * 1e3), sys.ddc.noiseLsb, 10*log10(sys.N0eff/sys.N0), ...
    10*log10(sys.N0ddc/sys.N0eff));
if cfg.clutter.enable
    cl = sys.clutter;
    txt = 'uniform land';
    tm = 'uniform';  if isfield(cfg.clutter, 'terrain'), tm = cfg.clutter.terrain; end
    if isfield(cl, 'typeNames') && numel(cl.typeNames) > 1, txt = ['land, ' strjoin(cl.typeNames(2:end), ', ')]; end
    fprintf(['Clutter (%s terrain: %s, up to %.1f km): CNR of land %.1f dB at %.1f km (cfg.clutter.cnr_dB; ', ...
             'matched filter output of one element) -> land sigma0 %.1f dB\n'], tm, txt, ...
            cl.maxRange_m/1e3, cl.cnr_dB, cl.cnrRange_m/1e3, cl.sigma0_dB);
else
    fprintf('Clutter off (cfg.clutter.enable = false)\n');
end
if cfg.rx.stc.enable
    stc = cfg.rx.stc;
    if isfield(stc, 'curveLong') && ~isempty(stc.curveLong), cl = stc.curveLong; else, cl = stc.curve; end
    fprintf('STC on (cfg.rx.stc.enable): short-pulse window %.0f dB at first, 0 dB from %.1f km; long-pulse window %.0f dB, 0 dB from %.1f km\n', ...
        stc.curve(1, 2), stc.curve(end, 1)/1e3, cl(1, 2), cl(end, 1)/1e3);
else
    fprintf('STC off (cfg.rx.stc.enable = false)\n');
end
names = {'short', 'long'};
for i = 1:2
    wv = sys.wave.(names{i});
    if ~wv.enable
        fprintf('%-5s pulse: off (cfg.wave.%s.enable = false)\n', wv.name, wv.name);
        continue
    end
    rw = sys.rxWindow_s.(names{i});
    fprintf(['%-5s pulse: %s %3.0f us at t = %3.0f us on %.3f MHz (LO %.3f MHz), receive gate %.0f ... %.0f us, ', ...
             'range %.2f ... %.2f km (%d cells)\n'], wv.name, wv.type, wv.width_s*1e6, wv.tTx_s*1e6, ...
        wv.fc_Hz/1e6, wv.fLO_Hz/1e6, rw*1e6, wv.range_m([1 end])/1e3, wv.nRange);
end
fprintf('Beam dwell %.2f ms, %s CPI of %d pulses (%.2f ms)\n', ...
    sys.cpi.time_s*1e3, sys.cpi.mode, sys.cpi.length, 1e3*sys.cpi.length*mean(sys.pri));
fprintf('Doppler input %d row(s) x %d samples, FFT %d, bin %.2f m/s, unambiguous +-%.1f m/s\n', ...
    sys.cpi.nRows, sys.cpi.rowLen, sys.dop.nfft, abs(diff(sys.dop.v_mps(1:2))), ...
    sys.lambda/(4*sys.dop.rowPri_s));
fprintf('CFAR %s: Pfa = %.0e, %d training cells%s, %.1f looks, alpha = %.2f (%.1f dB)\n', sys.cfar.label, ...
    sys.cfar.pfa, sys.cfar.nTrain, cfar_detail(sys.cfar), sys.dop.nLooks, sys.cfar.alpha, 10*log10(sys.cfar.alpha));
fprintf('Simulated pulses: %d of %d (%.1f s of radar time)\n', sum(sched.active), sched.nPulses, sched.time_s(end));
end

function n = extract_min_hits(sys)
% Plot extraction: minimum azimuth extent -> minimum number of CPI detections (azimuth step of a
% CPI update: rotation rate x mean PRI x cfg.proc.updateEvery)
cfg = sys.cfg;
n = max(1, ceil(cfg.extract.minExtent_deg / (sys.ant.rate_dps * mean(sys.pri) * cfg.proc.updateEvery)));
end

function print_tracks(tracker)
% List the tracks at the end of the run.
tk = tracker.tracks;
if isfield(tracker, 'T')
    label = sprintf('%d-D %s, IMM-UKF %s, %d global hypotheses', tracker.p.dim, upper(tracker.p.method), ...
                    upper(strjoin(tracker.p.pmbm.models, '/')), size(tracker.G, 1));
else
    label = sprintf('%d-D EKF, %s model, GNN', tracker.p.dim, upper(tracker.p.model));
end
fprintf('\nTracks at the end (%s): %d (%d confirmed), %d track updates\n', label, numel(tk), ...
        sum([tk.confirmed]), size(tracker.log, 1));
fprintf('%5s %4s %9s %8s %8s %8s %8s %8s %5s\n', 'id', 'conf', 'R[km]', 'az[deg]', 'h[m]', 'v[m/s]', 'hdg[deg]', ...
        'vr[m/s]', 'hits');
for i = 1:numel(tk)
    x = tk(i).x;  d = tracker.p.dim;
    z = 0;  if d == 3, z = x(3); end
    v = x(d+1:d+2);
    vr = x(1:d).' * x(d+1:2*d) / norm(x(1:d));      % radial velocity of the track (unambiguous)
    fprintf('%5d %4d %9.3f %8.2f %8.0f %8.1f %8.1f %8.1f %5d\n', tk(i).id, tk(i).confirmed, norm(x(1:d))/1e3, ...
            mod(atan2(x(1), x(2))*180/pi, 360), z + tracker.p.height_m, norm(v), mod(atan2(v(1), v(2))*180/pi, 360), ...
            vr, tk(i).hits);
end
end

function print_plots(plots)
% List the extracted plots.
fprintf('\nExtracted plots: %d\n', numel(plots));
fprintf('%8s %8s %9s %7s %8s %7s %6s %5s\n', 'time[s]', 'az[deg]', 'R[km]', 'el[deg]', 'vr[m/s]', ...
    'SNR[dB]', 'pulse', 'hits');
for i = 1:numel(plots)
    p = plots(i);
    fprintf('%8.3f %8.2f %9.3f %7.2f %8.2f %7.1f %6s %5d\n', p.time_s, p.az_deg, p.range_m/1e3, ...
        p.el_deg, p.vr_mps, p.snr_dB, p.pulse, p.hits);
end
end

function s = wave_text(wv)
% 'lfm', 'phasecode (mismatch)' or 'off'
if ~wv.enable, s = 'off'; return; end
s = wv.type;
if strcmpi(wv.type, 'phasecode'), s = sprintf('%s (%s)', wv.type, wv.compression); end
end

function s = cfar_detail(c)
% Rank of the OS statistic, half windows of GO / SO.
switch c.type
    case 'os',        s = sprintf(' (rank %d)', c.osK);
    case {'go', 'so'}, s = sprintf(' (%d per half)', c.nHalf);
    otherwise,        s = '';
end
end

function t = element_text(ch)
% Element numbers, runs shortened: [1 2 3 4 7] -> '1-4, 7'.
t = '';
i = 1;
while i <= numel(ch)
    j = i;
    while j < numel(ch) && ch(j+1) == ch(j) + 1, j = j + 1; end
    if j > i, p = sprintf('%d-%d', ch(i), ch(j)); else, p = sprintf('%d', ch(i)); end
    if isempty(t), t = p; else, t = [t ', ' p]; end %#ok<AGROW>
    i = j + 1;
end
if isempty(t), t = 'none'; end
end
