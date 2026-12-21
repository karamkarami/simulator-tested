function ok = test_tvr_generation()
%TEST_TVR_GENERATION  The TVR spectrum gate in the MATLAB and C generators.
%   Targets exercise the final F2 range cell and both ends of the IF
%   spectrum gate. Compare the receiver inputs with all noise disabled.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'src'));
gen = fullfile(receiver_dir(), 'build', 'radar_generate_ddc');
if ispc, gen = [gen '.exe']; end
haveC = exist(gen, 'file') ~= 0;
if ~haveC, fprintf('  radar_generate_ddc not built, testing the MATLAB generator only.\n'); end
folder = tempname();
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's')); %#ok<NASGU>
for mode = 0:1
    c = radar_config();
    c.modes.active = mode;
    c = apply_radar_mode(c);
    c.udp.format = 'vbdr';
    c.ant.nElements = 1;
    c.clutter.enable = false;
    c.rx.addThermalNoise = false;
    c.rx.addLeakage = false;
    c.adc.addAdcNoise = false;
    c.jammer.enable = false;
    c.sim.swerling = 0;
    c.sim.sectors_deg = [0 0.01];
    c.console.enable = false;
    c.io.saveRaw = false;
    c.io.ddcFolder = fullfile(folder, sprintf('matlab%d', mode));
    c.wave.long.fc_Hz = 178e6;
    if mode == 0
        c.wave.short.fc_Hz = 178e6;
        c.wave.long.codeIndex = 3;
        c.wave.short.codeIndex = 3;
        delay = (1000 + 1 - 180)*1e-6;
        code = 2;
    else
        delay = (1128 + 1)*1e-6;
        code = 0;
    end
    nSpec = 102 * 120;
    nIF = nSpec + 25 * 120;
    R = c.const.c * delay / 2;
    c.targets = make_target('late', 1e5, R, 0, c.ant.height_m, 0, 0);
    % A second echo would extend into the noise reference. With receiver
    % noise off it must stop at exactly the end of the spectrum gate.
    R2 = c.const.c * (delay + 100e-6) / 2;
    c.targets(2) = make_target('edge', 1e5, R2, 0, c.ant.height_m, 0, 0);
    lastDelay = [667 1000]*1e-6;
    far = c.const.c * lastDelay(mode+1) / 2;
    c.targets(3) = make_target('last', 1e5, far, 0, c.ant.height_m, 0, 0);
    generate_ddc_files(c, 0);
    name = 'ddc_0000001.mat';
    m = load(fullfile(c.io.ddcFolder, name));
    sys = setup_radar(c);
    w = sys.wave.long;
    assert(abs(w.range_m(end) - far) < 1);
    bb = complex(single(m.I), single(m.Q));
    rp = matched_filter(ddc_segment(bb, w).', w);
    [peak, cellIdx] = max(abs(rp));
    assert(peak > 0 && cellIdx == w.nRange);
    x = m.hdr.spectrum;
    assert(isa(x, 'int16') && isequal(size(x), [nIF 1]));
    assert(all(x(1:120) == 0) && any(x(121:123) ~= 0));
    assert(any(x(nSpec-10:nSpec) ~= 0) && all(x(nSpec+1:end) == 0));
    % A 178 MHz echo appears around 33 MHz with the spectrometer's 145 MHz LO.
    spectrum = abs(fft(double(x(1:nSpec))));
    [~, k] = max(spectrum(1:nSpec/2));
    assert(abs((k-1)*120e6/nSpec - 33e6) < 1e6);
    assert(m.hdr.rfIndex == 28 && m.hdr.codeIndex == code);
    if haveC
        cfg = fullfile(folder, 'settings.m');
        targets = fullfile(folder, 'targets.csv');
        out = fullfile(folder, sprintf('c%d', mode));
        write_config_m(c, cfg);
        export_targets_csv(c.targets, targets);
        [status, msg] = system(sprintf(['"%s" --config-m "%s" --targets "%s" --out "%s" ', ...
                                        '--no-raw --threads 1 --max-pulses 1 --quiet'], gen, cfg, targets, out));
        assert(status == 0, '%s', msg);
        b = load(fullfile(out, name));
        assert(isequal(m.hdr.longDdcIdx, b.hdr.longDdcIdx));
        assert(isequal(size(m.I), size(b.I)) && numel(b.I) == sys.nDdc);
        assert(max(abs(double(b.I)-double(m.I))) <= 1 && max(abs(double(b.Q)-double(m.Q))) <= 1);
        y = b.hdr.spectrum;
        assert(isa(y, 'int16') && isequal(size(y), size(x)));
        assert(b.hdr.rfIndex == 28 && b.hdr.codeIndex == code && b.hdr.prtIndex == 0);
        assert(all(y(1:120) == 0) && any(y(121:123) ~= 0));
        assert(any(y(nSpec-10:nSpec) ~= 0) && all(y(nSpec+1:end) == 0));
        % Quantisation at the ADC can move a sample by one LSB.
        assert(max(abs(double(y)-double(x))) <= 1);
    end
    fprintf('  TVR mode %d, F2 peak at last cell %d (%.3f km), %d IF samples, both gate edges passed\n', ...
            mode, cellIdx, w.range_m(end)/1e3, nIF);
end
ok = true;
end
