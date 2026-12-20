function cfg = lfm_mode_config()
%LFM_MODE_CONFIG  Preserve the 25/150 us dual LFM reference for regression tests.
%   Mode 3 retains the original profile. TVR mode 1 transmits only F2.
cfg = radar_config();
cfg.modes.active = 3;
cfg.modes.available = unique([cfg.modes.available(:).', cfg.modes.active]);
cfg = apply_radar_mode(cfg);
end
