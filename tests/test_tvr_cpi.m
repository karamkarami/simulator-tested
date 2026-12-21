function ok = test_tvr_cpi()
%TEST_TVR_CPI  Replay the same 129 TVR frames through MATLAB and the C receiver.
% The first two Doppler maps must appear at pulses 128 and 129. Use one
% element with a moving target and an echo in the final complete range cell.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'src'));
rx = fullfile(receiver_dir(), 'build', 'radar_receiver');
if ispc, rx = [rx '.exe']; end
haveC = exist(rx, 'file') ~= 0;
if ~haveC, fprintf('  radar_receiver not built, testing the MATLAB CPI only.\n'); end
folder = tempname();
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's')); %#ok<NASGU>
for mode = 0:1
    cfg = radar_config();
    cfg.modes.active = mode;
    cfg = apply_radar_mode(cfg);
    cfg.ant.nElements = 1;
    cfg.clutter.enable = false;
    cfg.udp.format = 'vbdr';
    cfg.udp.enable = false;
    cfg.display.enable = false;
    cfg.console.enable = false;
    cfg.sim.swerling = 0;
    cfg.sim.sectors_deg = [0 128.5*cfg.prf.pri_s*cfg.ant.rpm*6];
    cfg.io.outFolder = fullfile(folder, sprintf('mode%d', mode));
    cfg.io.saveRaw = false;
    cfg.io.saveDdc = haveC;
    cfg.io.saveDoppler = true;
    cfg.io.ddcFolder = fullfile(cfg.io.outFolder, 'ddc');
    cfg.io.dopplerFolder = fullfile(cfg.io.outFolder, 'doppler');
    lastDelay = [667 1000]*1e-6;
    far = cfg.const.c * lastDelay(mode+1)/2;
    cfg.targets = [make_target('moving', 100, 45e3, 2, 1000, 80, 0), ...
                   make_target('edge', 1e5, far, 2, cfg.ant.height_m, 0, 0)];
    res = run_radar_sim(cfg);
    assert(res.nProcessed == 129);
    maps = dir(fullfile(cfg.io.dopplerFolder, '*.mat'));
    assert(isequal({maps.name}, {'doppler_0000128.mat', 'doppler_0000129.mat'}));
    if haveC
        bin = fullfile(folder, 'config.bin');
        evalc('export_receiver_config(cfg, bin)');
        rec = fullfile(folder, 'tvr.rec');
        record_frames(cfg.io.ddcFolder, rec, res.sys.vbdr);
        cmd = sprintf(['"%s" --config "%s" --replay "%s" --no-board --no-skip --quiet --plots-csv "" ', ...
                       '--threads 1 --log-dir "%s" --log-name receiver --log-blocks doppler 2>&1'], ...
                       rx, bin, rec, cfg.io.outFolder);
        [status, msg] = system(cmd);
        assert(status == 0 && ~isempty(strfind(msg, '129 (2 CPI updates)')), '%s', msg);
        actual = fullfile(cfg.io.outFolder, 'receiver', 'doppler');
        cmaps = dir(fullfile(actual, '*.mat'));
        assert(isequal({maps.name}, {cmaps.name}));
    end
    for j = 1:numel(maps)
        a = load(fullfile(cfg.io.dopplerFolder, maps(j).name));
        assert(size(a.long, 3) == 128 && abs(a.longRange_m(end) - far) < 1);
        assert(isempty(a.short) == (mode == 1));
        if ~haveC, continue; end
        b = load(fullfile(actual, maps(j).name));
        assert(abs(b.hdr.pri_s - cfg.prf.pri_s) < 1e-12 && abs(b.hdr.time_s - a.hdr.time_s) < 1e-9);
        assert(max(abs(a.f_Hz(:) - b.f_Hz(:))) < 1e-6);
        for name = {'short', 'long'}
            p = name{1};
            if isempty(a.(p)), continue; end
            axisName = [p 'Range_m'];
            assert(max(abs(a.(axisName) - b.(axisName))) < 1e-3);
            x = double(a.(p)); y = double(b.(p));
            assert(isequal(size(x), size(y)));
            delta = norm(x(:) - y(:)) / norm(x(:));
            fprintf('  Mode %d, pulse %d, %s Doppler map, relative error %.3g\n', mode, a.hdr.pulseNumber, p, delta);
            assert(delta < 1e-4);
        end
    end
end
ok = true;
end

function record_frames(ddcFolder, rec, layout)
% Invert packet order on alternate frames to exercise mode detection.
fid = fopen(rec, 'wb', 'ieee-le');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
for k = 1:129
    d = load(fullfile(ddcFolder, sprintf('ddc_%07d.mat', k)));
    packets = udp_make_vbdr(d.hdr, d.I, d.Q, layout);
    if mod(k,2), packets = fliplr(packets); end
    for j = 1:2
        fwrite(fid, numel(packets{j}), 'uint32');
        fwrite(fid, packets{j}, 'uint8');
    end
end
end
