function ok = test_tvr_generation()
%TEST_TVR_GENERATION  TVR IQ and spectrum timing in the MATLAB and C generators.
%   One target's F2 echo ends exactly at the receive gate boundary.
%   Another arrives 1 us into the IF gate, after 120 silent IF samples.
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
        edgeDelay = (905 - 180 - 58)*1e-6;
        nIF = 1200;
        code = 2;
    else
        delay = (1100 + 1)*1e-6;
        edgeDelay = (1071 - 71)*1e-6;
        nIF = 600;
        code = 0;
    end
    R = c.const.c * delay / 2;
    c.targets = [make_target('late', 1e5, R, 0, c.ant.height_m, 0, 0), ...
                 make_target('edge', 1e5, c.const.c * edgeDelay / 2, 0, c.ant.height_m, 0, 0)];
    sys = setup_radar(c);
    generate_ddc_files(c, 0);
    name = 'ddc_0000001.mat';
    m = load(fullfile(c.io.ddcFolder, name));
    check_last_echo(m, sys, edgeDelay);
    x = m.hdr.spectrum;
    assert(isa(x, 'int16') && isequal(size(x), [nIF 1]));
    assert(all(x(1:120) == 0) && any(x(121:123) ~= 0) && any(x(end-10:end) ~= 0));
    % A 178 MHz echo appears around 33 MHz with the spectrometer's 145 MHz LO.
    spectrum = abs(fft(double(x)));
    [~, k] = max(spectrum(1:nIF/2));
    assert(abs((k-1)*120e6/nIF - 33e6) < 1e6);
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
        check_last_echo(b, sys, edgeDelay);
        y = b.hdr.spectrum;
        assert(isa(y, 'int16') && isequal(size(y), size(x)));
        assert(b.hdr.rfIndex == 28 && b.hdr.codeIndex == code && b.hdr.prtIndex == 0);
        assert(all(y(1:120) == 0) && any(y(121:123) ~= 0));
        % Quantisation at the ADC can move a sample by one LSB.
        assert(max(abs(double(y)-double(x))) <= 1);
    end
    fprintf('  TVR mode %d, last F2 range cell and %d IF samples with onset at +1 us: PASS\n', mode, nIF);
end
ok = true;
end

function check_last_echo(d, sys, edgeDelay)
wv = sys.wave.long;
assert(isequal(size(d.I), [sys.nDdc 1]) && isequal(size(d.Q), size(d.I)));
assert(isequal(d.hdr.longDdcIdx, wv.rxIdx([1 end])));
iq = complex(double(d.I), double(d.Q));
[peak, k] = max(abs(matched_filter(ddc_segment(iq, wv).', wv)));
assert(peak > 0 && k == wv.nRange && abs(wv.delay_s(k) - edgeDelay) <= 0.5/sys.fs + 1e-12);
end
