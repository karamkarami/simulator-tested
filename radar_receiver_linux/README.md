# Radar receiver in C (CLion / CMake project, Linux)

The receiver is kept as two CLion projects with the same sources:
`radar_receiver_linux` (this one: Ubuntu with GCC and the Qt of the
distribution, optionally the Ubuntu real-time kernel, see "Linux and real
time") and `../radar_receiver_windows`. Their `src`, `tests`, `tools` and
`config` folders are identical (test `same_sources`), so every change goes
into both; only `CMakeLists.txt` (the default Qt location) and the README
differ.

This program does all the receiver processing of the MATLAB simulator in C.
Its input is the signed 16-bit DDC output of every PRI, which the simulator
(or real hardware using the same packet format) sends over Ethernet/UDP. It
writes the plots to the console and a CSV file. Optionally it also shows them
on a Qt PPI and sends the CFAR detections (or the plots) over a serial port
at 921600 baud.

```
 UDP datagrams (int16 I/Q + header)  -- or a recorded file (--replay)
        |  input thread: reassembly of each PRI (udp_input.c) -> queue of PRIs (input_thread.c)
        v  split in time: short-pulse samples | long-pulse samples
 DBF (21 x 48 matrix, off for 1 element)
 Pulse compression: matched filter, or the mismatch filter of a phase code
         (valid convolution; FFT fast convolution when it is faster)
 Sidelobe canceller (optional, compressed beams and compressed auxiliary elements)
 CPI ring buffer (the pulses of one CPI) -> MTI ring (MTI output of each pulse computed once)
 Doppler (per-bin noise-gain correction)
   fixed PRF      -> windowed FFT
   staggered PRF  -> windowed FFT per stagger row and non-coherent integration, or full-CPI NUFFT
 CFAR (cfar.c): CA, GO, SO, OS or CE detector with the 2-D, 1-D range or 1-D Doppler window
   (tested range interval, shifted range window at the edges)
   -> pruning (local peaks, sidelobe blanking) -> reports -> peak interpolation -> plot extraction
   -> tracking (optional, tracker.c): EKF + GNN (tracker_ekf.c), PMBM + IMM-UKF (tracker_pmbm.c)
      or TOMHT (k-best, N-scan) + IMM-UKF (tracker_tomht.c)
        |                                   |                         |                |
        |                                   +-> serial (detections)   +-> CSV, console, Qt PPI,
        |                                                                 serial (plots) +-> CSV, Qt PPI
```

| Processing block | Source file |
| --- | --- |
| PRI reassembly and input queue | [udp_input.c](src/udp_input.c), [input_thread.c](src/input_thread.c) |
| Channel loading and sub-pulse selection | [subpulse_input.c](src/subpulse_input.c) |
| Digital beamforming | [dbf.c](src/dbf.c) |
| Sidelobe cancellation | [sidelobe_canceller.c](src/sidelobe_canceller.c) |
| Range processing and pulse compression | [range_processing.c](src/range_processing.c) |
| CPI ring buffer | [cpi_buffer.c](src/cpi_buffer.c) |
| Moving target indication (MTI) | [mti.c](src/mti.c) |
| Doppler processing | [doppler.c](src/doppler.c) |
| CFAR detection | [cfar.c](src/cfar.c) |
| Peak pruning and sidelobe blanking | [pruning.c](src/pruning.c) |
| Detection reports | [detection_reports.c](src/detection_reports.c) |
| Doppler and elevation peak interpolation | [peak_interpolation.c](src/peak_interpolation.c) |
| Plot extraction | [extractor.c](src/extractor.c) |
| Tracking | [tracker.c](src/tracker.c), [EKF + GNN](src/tracker_ekf.c), [PMBM](src/tracker_pmbm.c), [TOMHT](src/tracker_tomht.c) |
| Beam profiles and range-Doppler maps | [display_taps.c](src/display_taps.c) |
| Raw DDC video | [video.c](src/video.c) |

[processor.c](src/processor.c) manages receiver state, schedules the blocks
for each PRI and CPI, records block timings and calls the output callbacks.

The algorithms are the same as in the MATLAB simulator (`../src/*.m`, see
`../README.md`). The C receiver reads every number that MATLAB derives
(DBF matrix, pulse compression filters, range axes, CPI length, MTI
weights, Doppler window and noise gains, CFAR detector, window, threshold
factor and tested range cells, extraction and tracker settings) from a
configuration file that `export_receiver_config.m` writes. Both programs
therefore always use the same values.

**Phase codes and mismatch filters** (`cfg.wave.<pulse>.type =
'phasecode'`, `cfg.wave.<pulse>.compression = 'matched' | 'mismatch'`,
codes and filters in `../inputs/phase_code.mat`): the exported taps are the
matched or the mismatch filter at the DDC rate, and the exported range axis
already holds the earlier peak of the longer mismatch filter. The filter may
have any length: the pulse compression input of each sub-pulse
(`<pulse>_ddcFirst`, `<pulse>_ddcCount`) then starts before and ends after
its receive interval (`<pulse>_rxFirst`, `<pulse>_rxCount`), and those samples
are zero, so the range cells are the same as with the matched filter. The
receiver filters with whatever taps the file has (direct or FFT, as for
LFM), so it needs no setting of its own; it prints the waveform and the
filter of each sub-pulse at the start, e.g. `long pulse: phase code of 150
chips, mismatch filter of 320 taps (22.90 ... 80.61 km)`. The file also holds the pulse
itself at the DDC rate (`<pulse>_pulse`), which `test_core` uses as the
echo. `config/radar_config_phasecode.bin` is such a configuration (both
sub-pulses with mismatch filters) for the `core_phasecode` test.

## Build

Requirements: a C11 compiler (GCC, Clang, or MSVC 2019 16.8 or newer), CMake 3.21 or newer,
OpenMP (optional, for multi-threading), Qt 5.12+ or Qt 6 Widgets
(optional, for the PPI) and zlib (optional: compressed `-v7` MAT-files, the
DDC files of `radar_stream_send` and the input files of `radar_export_config`,
are then inflated by zlib; without it a built-in inflate reads them).

**CLion:** *File > Open* the `radar_receiver_linux` folder; CLion loads
`CMakeLists.txt`. Choose the **Release** profile (*Settings > Build,
Execution, Deployment > CMake*, add a Release profile). Without it the code
is not optimised and runs about 10 times slower. Run configurations are
created for `radar_receiver` and the tests. Set the program arguments in the
run configuration, for example `--config ../config/radar_config.bin --ppi`.
If CMake does not find Qt, add `-DCMAKE_PREFIX_PATH=<Qt>/lib/cmake` (for
example `~/Qt/6.7.2/gcc_64/lib/cmake` of the Qt installer) to the CMake
options.

**Command line:**

```sh
cmake -S radar_receiver_linux -B radar_receiver_linux/build -DCMAKE_BUILD_TYPE=Release
cmake --build radar_receiver_linux/build -j
cd radar_receiver_linux/build && ctest --output-on-failure
```

CMake options:

| Option | Default | Meaning |
|---|---|---|
| `RADAR_WITH_QT` | ON | build the PPI (the build continues without Qt when it is not found) |
| `RADAR_OPENMP` | ON | OpenMP threads |
| `RADAR_NATIVE` | ON | optimise for the CPU of the build machine (`-march=native`, MSVC `/arch:AVX2`); switch it off when the program must run on other PCs |
| `RADAR_BUILD_TESTS` | ON | unit tests (`ctest`) |

On Ubuntu the packages of "Linux and real time" are all that is needed;
CMake finds the Qt of the distribution. The serial port is opened as
`/dev/ttyUSB0` and so on (user in the group `dialout`).

## Use with the MATLAB simulator

```matlab
cfg = radar_config;                       % the same cfg for both programs
cfg.udp.enable = true;                    % stream the DDC output
export_receiver_config(cfg);              % -> radar_receiver_linux/config/radar_config.bin
```

```sh
radar_receiver_linux/build/radar_receiver --config radar_receiver_linux/config/radar_config.bin --ppi
```

Then run `run_radar_sim(cfg)` in MATLAB. Export the configuration again
whenever `cfg` changes: the receiver checks that the PRI layout (number of
channels, at least the configured DDC samples, receive intervals) matches and
ignores PRIs that do not. A record may be longer than the configured one (for
example the DDC output of the whole PRI): only the receive windows of the
sub-pulses are taken out of it. The file
has a format version (2); the receiver refuses files of another version and
needs every value that `export_receiver_config.m` writes.

**Pruning:** as in MATLAB (`prune_peaks.m`): local peaks in beam x range x
Doppler; range, elevation and Doppler sidelobes more than
`sidelobeMargin_dB` below a stronger peak are dropped. The local peak test
is done inside the CFAR: a cell is detected when it is above the threshold
*and* the maximum of its 3 x 3 x 3 neighbourhood (the same cells as the
threshold followed by the peak test). In a row of the map with many cells
above the threshold the peak test is one vectorised pass with the maxima of
the neighbouring beams and Doppler bins, in a row with few each cell is
checked, so its time no longer grows with the number of threshold
crossings. The neighbourhood is 3 x 3 (x 3 with DBF) also for the 1-D range
and 1-D Doppler CFAR: a target spreads over neighbouring range cells and
Doppler bins whatever the CFAR window, and a peak test along one dimension
only would keep 3 - 5 cells of every target (one per Doppler bin of its
mainlobe with the range CFAR). Only the peaks more than the margin above the
weakest peak can blank another one; only those are sorted by power, and
each peak is compared with the ones that much stronger (binary search).
When those comparisons would cost more than about 20 passes over the map (a
low CFAR threshold with many strong peaks, e.g. clutter residue),
`blank_dense()` takes the largest peak power of each sidelobe neighbourhood
over the whole map instead (running maxima, van Herk / Gil-Werman along
range): the same result, in a time bounded by the map size.
`tests/test_c_receiver.m` does all of this automatically and compares the
plots of both programs.

## Configuration without MATLAB (`radar_export_config`)

`radar_export_config` (`tools/export_config.c`) writes the receiver
configuration from `radar_config.m` itself, without MATLAB: the same file,
the same records and values as `export_receiver_config.m` (within rounding,
1e-14; the test `export_config` and the comparison below). In CLion it is a
run configuration of its own, **radar_export_config** (CLion makes one for
every program of `CMakeLists.txt`): choose it and press *Run*. Without
arguments it reads `../radar_config.m` of this project and writes
`config/radar_config.bin` of this project, whatever the working directory,
then start `radar_receiver` as usual. Options (*Program arguments* of the run
configuration, or the command line):

| Option | Meaning |
|---|---|
| `--config-m FILE` | the MATLAB configuration (default `../radar_config.m` of the project) |
| `--out FILE` | the receiver configuration (default `config/radar_config.bin` of the project) |
| `--set STATEMENT` | a MATLAB assignment run after the file, as a change of `cfg` before `export_receiver_config(cfg)` in MATLAB; repeatable, e.g. `--set "cfg.prf.mode = 'staggered';" --set "cfg.cfar.method = 'range';"` |
| `--quiet` | print only errors |

```sh
radar_receiver_linux/build/radar_export_config --set "cfg.mti.type = 'fir';" --set "cfg.report.dopplerInterp = true;"
```

How it works: `tools/mfile.c` evaluates `radar_config.m` as MATLAB would, for
what a configuration file uses: the function line, assignments to `cfg`
fields and variables (`root = fileparts(mfilename('fullpath'))`), comments
and `...` lines, numbers, strings, matrices (`[0 40; 1000 40]`, `[1 -2 1]`),
cell arrays, `struct(...)`, `fullfile`, `Inf`, arithmetic, comparisons and
common functions (`sqrt`, `round`, `sind`, `min`, `max`, `linspace`, ...).
A function file next to the calling file or in a folder of `addpath(...)`
is run with its input arguments (the radar mode files
`modes/radar_config_mode_<k>.m` through `apply_radar_mode.m`, with `feval`
and `sprintf`), when it holds only assignments. A function it cannot
evaluate (`target_scenario(cfg)`: the simulated targets, which the receiver
does not need) is left unevaluated; it is an error only if the export needs
that value. `if`/`for` blocks and indexed assignments
(`x(2) = 1`) are refused with the line. Then `tools/export_config.c` does
what `setup_radar.m` does for the export: it reads the input files of
`cfg.files` (antenna pattern, DDC filters of the selected output rate, DBF
matrix, stagger PRIs and MTI weights, phase codes and mismatch filters, the
FIR clutter filter of `cfg.mti.type = 'fir'`), and derives the 3 dB
azimuth beamwidth, the record timing and DDC sample times, the receive
intervals, the pulse compression filters (Taylor-windowed LFM, phase code
with the matched or the mismatch filter and its peak shift from the pulse
after the DDC filters), range axes and the handover, the CFAR-tested cells,
the CPI, the Doppler window, the noise gain and the looks of every Doppler
bin (impulses through the MTI, the window and the DFT; the eigenvalues of
the row covariance), the median/mean of the noise, the CFAR detector of
`cfg.cfar.type` (CA, GO, SO, OS: cells per half window, rank, the factor
from the Pfa by the incomplete beta function or the quadrature of
`cfar_pfa.m`, root finding, the noise scale of the statistic), the tracker
settings (EKF gates by the inverse incomplete gamma function; PMBM with
IMM-UKF: densities, pruning, models, process noise, sigma-point weights,
latency) and the plot extraction settings.

A default input file whose `madeFor` does not match the configuration (for
example after changing `cfg.ant.nElements`, `cfg.fc` or `cfg.adc.fs_Hz`) is
rebuilt by MATLAB; `radar_export_config` computes the same default data in
memory (antenna pattern, DDC filters, DBF matrix; a note says so) and leaves
the file as it is. Only the phase codes and mismatch filters are not
recomputed: it then asks to run `make_input_files(cfg, 'phaseCode')` in
MATLAB once, or to give a file without `madeFor`. Missing input files are
an error as well (the repository has all default files). Checked against
MATLAB's export (Octave 8.4) for the default radar, staggered PRF, phase
codes with mismatch filters, one element, 4 MHz DDC output, the three CFAR
windows with and without a fixed threshold, the CA, GO, SO and OS detectors
(also another OS rank), the FIR clutter filter (fixed and staggered), the EKF
with the CA model in 2-D and the speed gate, the PMBM tracker (3-D, 2-D with
two IMM models, one element), a given CPI length and FFT length, and rebuilt
default files (32 elements, other carrier frequency, other ADC rate): every
record within 3e-14 (relative).

**Radar modes and scan-to-scan PRF** (`../README.md`, "Radar modes" and
"Scan-to-scan PRF"):

* The mode (`cfg.modes.active`, at most 8 modes 0 ... 7) is applied by
  `radar_config.m` itself, so the export holds every setting of that mode:
  the waveforms, transmit times and receive windows (`cfg.wave.<pulse>.tTx_s`,
  `rxStart_s`, `rxEnd_s`: the receive intervals `short_rxFirst` / `_rxCount`,
  ... and the range axes), the PRF, the STC (only for `radar_generate_ddc`)
  and the whole processing chain (CFAR, tracker, Doppler window `dopWindow`,
  CPI, clutter filter, ...): the receiver processes every mode with the same
  code, from the records of its configuration file. The DDC record of the
  mode (automatic, or by hand: `cfg.rx.manualDdc`, `cfg.rx.nDdc`,
  `cfg.rx.ddcT0_s`) sets `nDdc` and the receive intervals; the selected phase
  code / mismatch pair of each sub-pulse (`cfg.wave.<pulse>.codeIndex`, one
  of the pairs `cfg.wave.<pulse>.availableCodes` of `cfg.files.phaseCode`
  the mode may use) sets the compression filters, and the selected (T, w)
  pair of the staggered PRF (`cfg.prf.staggerSet`, one of the pairs
  `cfg.prf.availableStaggerSets` of `cfg.files.stagger`) the MTI weights
  (`mtiCoeffs`, length(T) rows, one per stagger position: applied
  time-varying, by the stagger index of every PRI) and the
  Doppler axis. The rotation speed of the mode (`cfg.ant.rpm`, one of
  `cfg.ant.availableRpm`) sets `rate_dps` (record `rpm` for information),
  the CPI length and the azimuth steps. Records `ddcRecord` = [manual 1/0, time of the first DDC
  sample], `codeIndex` = [short long] (0: no phase code) and `staggerSet`
  (0: not staggered) are printed at the start (information). Both exporters
  and `radar_generate_ddc` check the choices against the files. Another mode: `--set "cfg.modes.active = 1; cfg =
  apply_radar_mode(cfg);"`; a mode with one sub-pulse per PRI switches the
  other one off in its file (`cfg.wave.<pulse>.enable = false`; there are no
  sub-modes: `cfg.modes.subMode` and `cfg.wave.singlePulse` are refused).
  Record `radarMode` = the mode number (information, printed at the start;
  files of earlier versions with a second value are read as well). Both exporters check the modes as `setup_radar.m`.
* `cfg.prf.mode = 'scan2scan'`: record `scan2scan` = 1, `prfScan_Hz`, and per
  PRF j the records `s2s<j>_pri_s`, `_cpiLength`, `_rowLen`, `_nfft`,
  `_dopWindow`, `_noiseGain`, `_noiseGainBypass`, `_dopFreq_Hz`, `_notchBins`,
  `_minHits`, `_trackVrSpan`, `_trackVrSpanPulse` (the records without the
  prefix are those of PRF 1). `config.c` loads them (`RadarConfig.prf`) with
  room for the largest set; the stagger index of the PRI header is the
  number of the PRF of the scan, and when it changes `processor.c` closes the
  open plots (to the tracker), puts the settings of that PRF into the
  configuration (`radar_config_select_prf`), restarts the CPI buffers, the
  plot extractors and the FFT, and gives the trackers the Doppler spans of
  the new PRF (`tracker_set_vr_span`). The timing counts the changes
  (`prfSwitches`). `radar_generate_ddc` writes the same schedule and headers
  as `pulse_schedule.m` / `pulse_header.m`.

**Options of the previous revision** (all in `../radar_config.m`, exported by both
exporters, read by `config.c`; older configuration files without the new
records behave as before):

* **Sub-pulses on/off and their carriers** (`cfg.wave.<pulse>.enable`,
  `.fc_Hz`; records `<pulse>_enable`, `<pulse>_fc_Hz`, `<pulse>_lambda_m`,
  `<pulse>_beamU`, `trackVrSpanPulse`): a sub-pulse that is off has no other
  records, no buffers and no processing (`processor.c`), its receive interval
  in the PRI header is [0 0] and is not checked; without the long pulse the
  short pulse is used to the end of its window (`handover_m` = Inf; video,
  DBF / MF out and the range-Doppler map). Every sub-pulse has its own
  wavelength (radial velocity of its plots, peak interpolation), its own beam
  directions (elevation of its plots: the DBF weights made for `cfg.fc` point
  to sin(el) * fc / fc_Hz on another carrier) and its own Doppler span in the
  trackers (a plot is unfolded with the span of its sub-pulse).
* **Clutter filter up to a range** (`cfg.mti.maxRange_m`; records
  `mtiMaxRange_m`, `noiseGainBypass`): the range cells beyond it get the
  newest pulse unfiltered instead of the canceller / FIR output (the same
  CPI), and their own noise gain, so the noise floor stays flat.
* **CPI length** `cfg.proc.cpiMode = 'auto' | 'manual'` (`cfg.proc.cpiLength`):
  only the exported `cpiLength`, `nfft`, noise gains and looks change.
* **TOMHT tracker** (`cfg.track.method = 'tomht'`; `trackMethod` 2, the
  IMM-UKF records `pmbm...` and `tomhtParams` = [pd maxHyp kBest
  log(hypPrune) nScan confirmScore deleteScore pDelete]): `tracker_tomht.c`,
  as `../src/track_tomht.m` (track trees scored by their log-likelihood
  ratio, k-best global hypotheses by Murty's algorithm, N-scan pruning,
  deletion by the score drop, the missed scans and the probability of the
  tree; the IMM-UKF of the PMBM). The decision history of a track hypothesis
  is a ring of its newest 24 looks plus a 64-bit hash of the older ones, so
  N-scan compares histories exactly (nScan at most 16). Its track updates
  equal MATLAB's (`test_tracker_tomht`, `ctest -R tracker_tomht`). The PPI
  data tip shows "TOMHT", its existence and model probabilities; the panel
  row is "Track MHT 3D".

## Generating the DDC files without MATLAB (`radar_generate_ddc`)

`radar_generate_ddc` (`tools/generate_ddc.c`, a CLion run configuration of
its own: choose **radar_generate_ddc** and press *Run*) does what
`../generate_ddc_files.m` does: it reads `../radar_config.m` (the
interpreter of `radar_export_config`, the input files of `cfg.files`),
simulates every active PRI of the schedule (`cfg.sim.nScans`,
`cfg.sim.sectors_deg`) up to the DDC output and writes the DDC files of the
simulator, `ddc_<n>.mat` (I, Q int16 [nDdc x nElements], `hdr` with every
field of `pulse_header.m`), into `cfg.io.ddcFolder`, and with
`cfg.io.saveRaw` (or `--raw`) the raw ADC data `pulse_<n>.mat` into
`cfg.io.rawFolder` (`cfg.io.matFormat`: `-v6`, or `-v7` compressed with zlib).
`radar_stream_send` then sends them to the receiver. Per PRI, as
`generate_rx_signal.m`, `adc_sample.m` and `ddc.m`: the targets (radar
equation, element phases, two-way patterns, Swerling 1 per antenna pass,
maneuvers of `target_state.m`) on the 30 MHz IF of every sub-pulse that is on (LO tuned to its carrier), the
terrain clutter (`clutter_terrain.m`: land, mountains, hills, desert, sea,
shapes, shadowing, elevation groups; sigma0 from `cfg.clutter.cnr_dB` as
`clutter_cnr.m`; Rayleigh cells with the Gaussian or exponential internal
motion; FFT convolution with the IF pulse), the transmitter leakage, the STC,
thermal noise, the receiver gain, the 16-bit ADC with its noise (ENOB), and
the fixed-point two-stage DDC (NCO fixed at the 30 MHz IF,
rounding and saturation of both stages). The PRIs run in parallel (OpenMP).

| Option | Meaning |
|---|---|
| `--config-m FILE` | the MATLAB configuration (default `../radar_config.m`); `write_config_m(cfg, FILE)` writes a cfg changed in MATLAB |
| `--set STATEMENT` | a MATLAB assignment after the file (repeatable), e.g. `--set "cfg.sim.sectors_deg = [20 45];"` |
| `--out FOLDER` | the DDC files (default `cfg.io.ddcFolder`) |
| `--raw`, `--no-raw` | also / not the raw ADC data (default `cfg.io.saveRaw`) |
| `--threads N` | PRIs in parallel (default: all cores) |
| `--targets FILE` | the targets from a CSV file (`name,rcs_m2,x,y,z,vx,vy,vz[,tStart,turn_dps,accelAlong,accelUp]...`, written by `export_targets_csv(cfg.targets, FILE)`) instead of `cfg.scenario.type` (`'six'`, `'challenge'`, `'random'`) |
| `--max-pulses N` | only the first N active PRIs |
| `--quiet` | print only errors and warnings |

```sh
radar_receiver_linux/build/radar_generate_ddc --set "cfg.sim.sectors_deg = [20 45];" --no-raw
radar_receiver_linux/build/radar_stream_send output/ddc_pulses --port 50000
```

Random numbers: the RCS of every scan, a random scenario and the clutter map
come from one stream seeded with `cfg.sim.seed`; every PRI has its own
stream (seed and pulse number), so the files do not depend on the number of
threads (`test_generate_ddc_c`). They are not MATLAB's numbers (another
generator): the same statistics. Without noise, clutter fluctuation and
Swerling fluctuation the files equal those of `generate_ddc_files.m`
(headers equal; at most a few samples 1 LSB apart, MATLAB sums the signal in
single precision), also with the 4 MHz output, other carriers, a sub-pulse
off and phase codes; with fixed clutter reflectivities (environment variable
`RADAR_GEN_FIXED_CLUTTER=1`, for that test) over the mountains and the hills
as well. Speed: about 70 ms per PRI on 4 threads (48 elements, terrain
clutter, noise; 30 ms without clutter and noise); the six-target sectors (2384
PRIs) in 225 s, whose files give exactly the 6 target plots in this receiver.
Not supported: `cfg.adc.quantize = false` (analog ADC values, MATLAB only).

## Options

| Option | Meaning |
|---|---|
| `--config FILE` | configuration from `export_receiver_config.m` (default `config/radar_config.bin`) |
| `--port N` | UDP port of the DDC stream (RDDC 50000, TVR 7121) |
| `--format rddc\|vbdr` | packet format of the DDC stream (default: `cfg.udp.format` of the configuration; `vbdr`: the VBDR board, see below) |
| `--config-m FILE`, `--config-set STMT`, `--no-board` | the Radar Settings of the PPI (see Radar Settings below) |
| `--record FILE` | also store every received datagram in FILE |
| `--replay FILE` | read the datagrams from a recorded FILE instead of the network (as fast as possible) |
| `--ppi` | show the interactive PPI (Qt build, see below) |
| `--ppi-snapshot FILE` | save the PPI as a PNG at the end and close it |
| `--ppi-show MODE` | what the PPI shows at the start: `plots` (default, after the plot extractor), `detections` (CFAR detections before it), `both`, `video` (the raw video: DDC output averaged over the DBF elements), `dbf` (DBF output of the selected beam; only with the DBF), `mf` (pulse compression output of the selected beam) or `slc` (sidelobe canceller output of the selected beam; only with the SLC); a mode that is not available shows the plots |
| `--ppi-beam N` | the beam after the DBF of `dbf`, `mf`, `slc` and the range-Doppler tab at the start (default 1; also in the panel) |
| `--ppi-tab TAB` | tab at the start: `ppi` (default) or `rd` (range-Doppler map of the selected beam next to a small PPI) |
| `--ppi-rd-plot P` | plot below the range-Doppler map at the start: `spectrum` (default, Doppler spectrum of a range bin) or `range` (range profile of a Doppler bin); also in the selector on top of that plot |
| `--ppi-rd-rate HZ` | range-Doppler maps per second handed to that tab (default `cfg.display.rdRate_Hz` in the configuration, 10) |
| `--cfar-threshold DB` | CFAR threshold factor 10 log10(alpha) in dB of the configured detector and window (default: the configuration, i.e. the method's Pfa); can also be changed in the PPI |
| `--log-dir DIR` | log the processing chain from the start into `DIR/<name>` (see Logging below; also the PPI tab *Controls*, whose folder field it fills) |
| `--log-name NAME` | name of the log folder (default `log_<date>_<time>`) |
| `--log-blocks LIST` | blocks of the log, comma separated: `ddc`, `dbf`, `mf`, `slc` (only with the SLC), `doppler`, `detection` (default `ddc,detection`), and `screen`: with `--ppi` the video of the window (see Screen recording below) |
| `--ffmpeg PATH` | the ffmpeg program of the screen recording (default: `ffmpeg` / `ffmpeg.exe` next to `radar_receiver`, else the one on `PATH`) |
| `--record-audio SPEC` | sound of the screen recording: `auto` (default: the default microphone), `none`, or an ffmpeg input `FORMAT:DEVICE` (`-f FORMAT -i DEVICE`), e.g. `pulse:default`, `alsa:hw:1,0`, `dshow:audio=Microphone (Realtek(R) Audio)` |
| `--record-fps N` | frames per second of the screen recording (default 10) |
| `--serial DEVICE` | send the CFAR output to a serial port (`/dev/ttyUSB0`, `COM3`, ...) |
| `--baud N` | serial baud rate (default 921600) |
| `--serial-content X` | `detections` (default: the pruned CFAR detections of every CPI update) or `plots` |
| `--threads N` | processing threads (default: `OMP_NUM_THREADS`, else number of cores - 1) |
| `--mf auto\|direct\|fft` | matched filter: direct valid convolution or FFT fast convolution (same result within float rounding); `auto` (default) takes the faster one for the thread count (with one element: the FFT, see Speed) |
| `--update-every N` | run Doppler, CFAR and extraction every N pulses (default from the configuration: 1) |
| `--plots-csv FILE` | plot list (default `plots.csv`; `''` = none) |
| `--detections-csv FILE` | all pruned CFAR detections (default none) |
| `--tracks-csv FILE` | every track update and deletion: id, confirmed, deleted, time, x, y, z, vx, vy, vz (East, North, up relative to the antenna), hits, misses, ax, ay, az (0 with the constant-velocity model) (default none) |
| `--idle-timeout S` | stop when no PRI arrived for S seconds after the first one (default 0 = never) |
| `--quiet` | do not print every plot and track confirmation (default: `cfg.console.plots` of the configuration). With a low CFAR threshold there can be thousands of plots per second; printing them can take longer than the processing |
| `--print-plots` | print them (overrides `cfg.console.plots = false`) |
| `--queue N` | PRIs buffered between the input thread and the processing (default 64) |
| `--no-skip` | never skip Doppler/CFAR updates when the processing falls behind (see Speed) |
| `--rt-priority N` | Linux: SCHED_FIFO priority N (1 ... 98) of the processing thread and its OpenMP workers, N + 1 for the UDP input thread (the PPI stays at normal priority); see "Linux and real time" |
| `--cpus LIST` | Linux: CPUs of the processing threads, e.g. `2-7` or `2,4,6`; without `--threads` one thread per CPU |
| `--input-cpus LIST` | Linux: CPUs of the UDP input thread (default: those of `--cpus`) |
| `--mlock` | Linux: lock all memory of the process (`mlockall`), so the processing gets no page faults |

Ctrl+C (or closing the PPI window) stops the receiver. The open plots are
closed and the processing times are printed.

## Input: UDP packets

**Per-PRI text capture** is off by default. In `../radar_config.m` set
`cfg.udp.dump.enable = true` and choose `cfg.udp.dump.folder` (default
`output/udp_pri` under the simulator root). Set `cfg.udp.dump.maxPris = 10`
to save only the first 10 PRIs per session. Use `-1` for continuous capture
(the default) or `0` to suppress text output. Processing and binary
`--record` continue after the text limit. Run `radar_export_config` again,
then restart `radar_receiver`. The startup message gives the new session
directory. Live UDP and `--replay` both produce one text file per RDDC pulse
or VBDR frame, including rejected datagrams and missing packet indices.
Each `DDC data` section lists signed decimal `int16` payload values, one
per line in arrival order (alternating I and Q, or real IF values).
See [file layout and examples](../README.md#inspect-received-udp-data-by-pri).

The writer runs on a separate thread. If its 32 MiB queue fills, input
waits for the writer and the receiver prints a warning. A full disk or
other write error stops text capture and leaves reception running.
Use brief captures or replay an existing `--record` file offline, since
text at full RDDC rate can exceed 1 GB/s. Re-export and restart to disable.

Each RDDC datagram is a 64-byte little-endian header followed by int16 (I, Q)
pairs, channel after channel (see "Raw data and UDP format" in
`../README.md`). The receiver reassembles every PRI from its packets in any
order. It ignores duplicates and foreign datagrams, drops PRIs with missing
packets (counted as incomplete), and follows the sender when it restarts.
A jump in the pulse numbers (a PRI lost, or a skipped azimuth sector)
restarts the CPI buffers and closes the open plots, as the MATLAB simulator
does between simulated sectors. A PRI whose layout (channels, DDC samples,
receive interval of each sub-pulse, DDC rate) differs from the configuration
is ignored and counted: export the configuration again. A PRI with more DDC
samples than the configuration (for example the DDC output of the whole PRI,
with the samples while transmitting and after the last receive window) is
accepted: only the receive windows are processed (test `core`). The layout
depends only on the pulse timing (transmit times, receive windows), the
instrumented range, the DDC filters and the decimation, so the CFAR method
and the pulse compression filters of the receiver may differ from those of
the sender.

The datagrams are read in a thread of their own, which puts the complete
PRIs into a queue (`--queue`). The socket is therefore emptied also while a
Doppler/CFAR update runs. With a live stream a PRI that finds the queue full
is dropped and counted; a replay waits instead.

The default RDDC stream carries 1812 complex samples per channel across
48 channels at about 844 PRIs/s. This amounts to 294 MB/s (2.35 Gbit/s)
before headers. Use 10 Gbit Ethernet and a large socket receive buffer.
On Linux, allow the 32 MB requested by the receiver with
`sysctl -w net.core.rmem_max=33554432`.

**TVR VBDR** uses two UDP datagrams on port 7121 per PRI. Each
starts with 80 bytes of little-endian metadata and system parameters.
Channel 1, subchannel 0 contains int16 IQ pairs for element 1. Subchannel
1 contains real int16 IF samples for spectroscopy. Both packets must
refer to the same frame and mode. The receiver discards frames that
conflict with its record length, carrier or phase code before logging
or processing them. The default PRI is 1185 us.

| Mode | IQ pairs (UDP payload bytes) | IF samples (UDP payload bytes) |
|---|---|---|
| 0, dual | 1812 (7328) | 1200 (2480) |
| 1, single | 2144 (8656) | 600 (1280) |

The sizes include the 80-byte VBDR header. IQ starts immediately after it
with a nominal first sample centre of 0.25 us. Board labels 127 and 487
in mode 0 correspond to IQ pairs 1 and 361. Label 87 in mode 1 corresponds
to IQ pair 1. See [TVR timing](../README.md#pri-timeline-and-range-coverage)
and the [wire format](../README.md#vbdr-stream) for details.

These record timings are also the defaults for RDDC modes 0 and 1.
Re-export older configurations and regenerate simulated DDC files when
switching to the new defaults.

For a loopback test, export a compatible configuration. Run the sender
in a separate terminal. Set the same mode on both sides.

```sh
build/radar_export_config --set "cfg.udp.format='vbdr';" --out build/tvr.bin
build/radar_receiver --config build/tvr.bin --ppi
build/radar_live_sim --format vbdr --fidelity fast --set "cfg.ant.nElements=1;"
```

Append `--set "cfg.modes.active=1; cfg=apply_radar_mode(cfg);"` to the
exporter and simulator for single pulse. The `--format vbdr` override on
the receiver also needs a matching one-channel configuration, e.g.
`config/radar_config_1ch.bin` for dual pulse. Use RDDC for SLC with
auxiliary channels.

## Radar Settings (RDDC and TVR boards)

For both RDDC and TVR, the receiver's PPI opens a persistent **TCP** connection
to the board at `cfg.board.host` on `cfg.board.port` (default **5000**).
The board or simulator (`radar_live_sim`, `radar_stream_send`,
`run_radar_sim` or `replay_ddc_udp`) is the TCP server.
The client reconnects on retry. The board returns a 44-byte ASCII reply
to each 16-byte ASCII request on the same connection, so no separate
reply port is needed. The fixed lengths define the message boundaries.
Neither side appends a terminator. Both tolerate CR, LF and NUL between
messages. The default UDP data ports are 50000 for RDDC and 7121 for TVR. See
[Board commands](../README.md#board-commands) for examples.

TVR controls include Radar Mode (0 dual, 1 single), zero-based Code and
PRT indices (0–3), shared RF (150–200 MHz) and Operation Mode (0 OPR,
1 Sim). RPM stays local.

With RDDC and `--ppi`, the tab *Controls* has the section **Radar Settings** below
*Logging* (see "Radar Settings of the PPI" in `../README.md`): Radar Mode,
Phase Code, Stagger Pattern, RPM, STC Main, STC Auxiliary, Gain Main, Gain
Auxiliary, Operation Mode, F1 and F2 with Apply, Reset defaults for this mode
/ for all modes, Export / Import settings (MAT-file), and the status. Each
Auxiliary dropdown lists the options shared by J1, J2 and J3 and applies the
selection to all three. It shows *Mixed* when their settings differ. A
dedicated thread (`board_control.c`) exchanges commands over TCP,
reads each change back and keeps the confirmed settings of every mode
until the program ends. A new radar mode, phase code, stagger
pattern, RPM, F1 or F2 confirmed by the board gives a new receiver
configuration: `radar_settings.c` evaluates `radar_config.m` with these
settings (the export of `radar_export_config`, built into the receiver), the
worker closes the open plots and goes on with it (the logger first writes
what it has queued); the change goes to the console and to `log_info.txt`
of a running log. At the start the receiver reads the registers of the
board and only warns when they differ (nothing is written).

| Option | Meaning |
|---|---|
| `--config-m FILE` | `radar_config.m` with the modes (default `../radar_config.m` of this project) |
| `--config-set STMT` | a MATLAB assignment run after it (repeatable): the `--set` statements the configuration file was exported with |
| `--no-board` | no Radar Settings, no commands to the board |

The settings of the modes come from `radar_config.m`, not from the
configuration file: keep both in step (export the configuration again after
a change of the mode files).

## Outputs

**Plots** (console, `--plots-csv`, PPI, serial): time, azimuth, range,
elevation (NaN with one element), radial velocity (ambiguous, + = away),
SNR, sub-pulse, number of CPI detections (hits), beam, range cell, Doppler
bin (0-based) and pulse number.
The SNR is power / noise - 1 with the noise floor of the beam (the median
of its map, scaled to the mean) or, with `cfg.report.snrNoise = 'cfar'`,
the CFAR noise estimate of the cell; the start of the console output says
which (`SNR noise: ...`). **Peak interpolation** (a block of its own after
the CFAR and the pruning, `peak_interpolation()` in `peak_interpolation.c`, as
`peak_interpolation.m`): with `cfg.report.dopplerInterp` the radial velocity
comes from a parabola through the powers [dB] of the Doppler bins d-1, d,
d+1 of the peak (circular), with `cfg.report.elevationInterp` (default on,
as before) the elevation from a parabola through the beams b-1, b, b+1 when
the peak beam has both neighbours. The detections, the plots, the serial
output and the tracker get the refined values; `dIdx` and `beam` stay the
cells of the peak. Both options are optional in the configuration file
(older files: Doppler off, elevation on); the start of the console output
says which are on, and which clutter filter (`cfg.mti.type`: the canceller
or an FIR filter from `inputs/mti_fir.mat`, given to the receiver as
`mtiCoeffs`).

**Serial frames** (little-endian; CRC-16/CCITT-FALSE, polynomial 0x1021,
init 0xFFFF, over the bytes after the sync word up to the CRC):

| Frame | Layout |
|---|---|
| Detections (type 1), 16 + 24 N bytes, N <= 200 per frame | `A5 5A`, u8 type = 1, u8 pulse (0 short, 1 long), u32 pulse number, f32 azimuth [deg], u16 N, then N records: u16 beam, u16 range cell, u16 Doppler bin, u16 reserved, f32 range [m], f32 radial velocity [m/s], f32 elevation [deg], f32 SNR [dB]; u16 CRC |
| Plot (type 2), 42 bytes | `A5 5A`, u8 type = 2, u8 pulse, u32 pulse number, f64 time [s], f32 azimuth, range, elevation, radial velocity, SNR, u16 beam, u16 hits, u16 CRC |

A CPI update with more than 200 detections is sent as several frames with
the same header. The serial output never blocks the processing. Frames go
into a 256 kB buffer; when the port cannot keep up, whole frames are dropped
and counted. 921600 baud carries about 92 kB/s, which is about 3800
detections per second. `tools/decode_serial.py` decodes a port or a capture
file (`decode_serial.py /dev/ttyUSB0`, `decode_serial.py capture.bin --csv`).

**PPI:** range rings, azimuth spokes (0 = North, clockwise) and the antenna
line. Short-pulse plots are cyan and long-pulse plots yellow. They are drawn
at ground range and, by default, removed when the antenna passes them again
in the next scan.

The window opens maximized and has three tabs. **PPI**: the PPI as above.
**Range-Doppler (selected beam)**: the range-Doppler map of the beam chosen
under *Beam* in the panel (`processor_set_rdmap()`: the power maps of both
sub-pulses after the noise-gain equalisation, the map the CFAR tests,
joined in range like the video in range bins of c / (2 fsOut)), colour = dB
above its noise floor (the median of the cells), from -3 dB (black) to the
strongest cell (at least 20 dB), with a colour scale; the CFAR detections of
the beam (white circles) and the MTI notch (dashed). A pixel column shows
the largest of its range bins, so a peak of one range cell stays visible.
Below the map (the selector on top of that plot, at its left; also in the
map's right-click menu; start: `--ppi-rd-plot spectrum|range`): the Doppler
spectrum (dB above noise) of one range bin or the range profile of one
Doppler bin, through the cell under the cursor, else the selected cell (a
click on the map), else the strongest detection (or cell), with the
detections circled and axis labels, to see a peak and the shape around it.
Both plots: wheel zoom at the cursor (Shift: horizontal axis only, Ctrl:
vertical only; keys `+` `-`), drag pan (arrows), double click or `R` all of
it again, hover data tip of the cell, detection or point, click pins it
(again: remove; `C` removes all); the view and the pinned tips stay while
new maps of the beam arrive. The PPI moves into this
tab, small next to the map, so both are seen live. The worker copies a map
to the display at most `cfg.display.rdRate_Hz` times a second (default 10,
`--ppi-rd-rate`; the display redraws at most 25 times a second), whichever tab is shown: the map
and the plot below it are always up to date when the tab is opened; a map is made when both sub-pulses had a
CPI update. Before the first map (the receiver waits for data) the tab
already shows the empty map and plot below it with their frames, grids,
ticks and axis labels (range from 0 to the instrumented range, the Doppler
axis of the configuration, the colour scale), with a line that the data
come with the first CPI update. The panel serves both tabs; *Save screenshot* (and key `S`,
the right-click menu and `--ppi-snapshot`) saves the whole window: the tab
bar, the shown tab (the PPI, or the map, the plot below it and the small
PPI) and the panel with the settings and the block times.
**Controls**: settings of the receiver, without the panel of the other two
tabs. For now it has the **Logging** box: *Folder* (with *Browse ...*; default
`./logs`, or `--log-dir`) and *Log name* (empty: `log_<date>_<time>`), next to
them the blocks to log (*DDC output*, *DBF output*, *Pulse compression output*, *SLC output* (only with
the sidelobe canceller), *Doppler output*,
*Detection output*)
and *Screen record* (with the sound of the microphone when there is one, else without sound), and next to them *Start logging* / *Stop logging* with the state of the log
(its folder, PRIs, files and MB written, the queue, PRIs dropped, file
errors, and the screen recording: its time, size, frame rate and sound input,
then the file saved or an error). While the log runs the blocks and the folder cannot be changed, the
PPI shows a blinking red **REC hh:mm:ss** in its top right corner (also the
small PPI of the range-Doppler tab), and the timing panel the time of the
logging (see Logging below).

The window, the taskbar and (Windows) the file `radar_receiver.exe` show the
program icon (`src/radar_icon.png` in the Qt resources `src/ppi.qrc`;
`src/radar_icon.ico` in `src/radar_receiver.rc` for the .exe). Linux: the
desktops take the icon of the taskbar, the dock and the window switcher not
from the window but from the desktop entry named by the application id
(Wayland ignores `setWindowIcon`; GNOME also uses the entry under X11), so
the icon did not show there. The program sets the application id
`radar_receiver` and, when the PPI opens on a display, writes the desktop
entry `~/.local/share/applications/radar_receiver.desktop` (Exec: this
program, Icon: the icon file) and the icon
`~/.local/share/icons/hicolor/256x256/apps/radar_receiver.png` when they are
missing or name another program file (a line says so; nothing with the
offscreen platform, `--ppi-snapshot` or `RADAR_NO_DESKTOP_ENTRY=1`). The
receiver then also appears as "Radar receiver" in the application menu.

The panel on the right of the window has:
* **Display**: *Plots (after extractor)* as before; *Detections (before
  extractor)*: the pruned CFAR detections of every CPI update, the input of
  the plot extractor, each drawn as an arc over the azimuth step between CPI
  updates (rotation rate x PRI x `--update-every`) at its ground range
  (darker cyan / yellow), so a target appears as an arc about one beamwidth
  long; or both; or *Video (DDC, elements avg.)*: the raw video instead of
  plots and detections. Key `D` switches too (plots, detections, both,
  video). The newest 60 000 detections are kept; they disappear like the
  plots. Video (`video.c`, as `ppi_video_add.m`): while the PPI shows it, the
  worker averages the DDC output of every PRI non-coherently over the
  elements (mean of I^2 + Q^2, before DBF and pulse compression), joins the
  receive intervals of the short pulse (up to the first long-pulse range
  cell) and of the long pulse, puts the result into range bins of
  c / (2 fsOut) (75 m at 2 MHz) and hands it to the PPI (about 25 us per PRI
  with 48 elements, counted as display time; nothing is computed in the other
  modes). The PPI keeps the newest video of every 0.25 deg azimuth bin (the
  mean of the PRIs in it) until the antenna passes again and draws it as an
  image: the colour is the power from 3 dB below the noise floor (black; a
  running 10th percentile of the video, as most of the raw video is clutter,
  plus the offset of that percentile for the mean of the nCh element powers:
  9.77 dB for one element, 0.86 dB for 48) over blue, cyan, green, yellow and red to
  50 dB above it (white); the legend shows the scale. A pixel shows the
  largest range bin under it, so an echo stays visible when zoomed out.
  *Clear display* clears the video too.
  *DBF out (selected beam)* and *MF out (selected beam)*: the same display
  for the beam chosen under **Beam after DBF** (default 1, the list shows
  the beam elevations): `processor_set_profile()` makes the processor hand
  over, in every PRI, |x|^2 of the beamformer output of that beam (the pulse
  compression input inside the receive intervals) or |y|^2 of the pulse
  compression output (matched filter, or the mismatch filter of a phase
  code), both sub-pulses joined like the video in the same range bins
  (`ProcessorCallbacks.profile`, a few microseconds per PRI, display time;
  nothing is computed in the other modes). One complex sample per bin has an
  exponential power, so the noise floor is the 10th percentile + 9.77 dB.
  Changing the mode or the beam starts an empty map. *SLC out (selected
  beam)*: the same after the sidelobe canceller (the list has it only with
  the SLC, `cfg.slc.enable`). *MF out* shows the compressed profile immediately
  before cancellation. Key `D` cycles plots, detections, both, video, DBF out,
  MF out, SLC out (those in the list).
* **Save screenshot (PNG) ...**: saves the whole window as it is now (the
  shown tab and this panel); the default file name has the date and time.
* **Tracks (T)**: shows or hides the tracks of the tracker (EKF or PMBM): a hollow
  triangle at the last update, so the plot (filled circle) lies inside it;
  magenta with its number and a 30 s velocity leader when confirmed, gray
  while tentative. Hover over it: number, state, tracker, range, azimuth, height and
  climb (3-D), speed, heading, acceleration (constant-acceleration model, PMBM),
  for the PMBM the existence probability and the IMM model probabilities,
  updates. A deleted track disappears.
* **CFAR threshold [dB]**: shows the detector and window (`cfg.cfar.type`, `cfg.cfar.method`), the
  threshold the processing uses and its false alarm probability
  (`cfar_pfa()`, needs `nLooks` in the configuration file: export it again
  with the current `export_receiver_config.m`). *Apply* sends the value in
  the field to the processing thread, which uses it from the next CPI update
  on and reports it back (also printed on the console); *Default* returns to
  the value of the configuration. The field does not go below the threshold
  of `cfg.cfar.maxPfa` (record `alphaMin`, default Pfa 1e-4); a lower
  `--cfar-threshold` is raised to it. Older configuration files without
  `alphaMin` have no limit.
* **Mean time per PRI [us]** (bottom right, above the help): the mean
  time per PRI over the PRIs since the previous panel update (at least 100;
  the last line says how many), so a change such as a lower CFAR threshold
  shows at once instead of creeping into a mean since the start, of every
  block of the processing thread:
  DBF, Pulse compression, SLC (if enabled), MTI (clutter filter), Doppler (FFT and non-coherent
  integration), CFAR of the configured detector and window (e.g. `CFAR OS 2-D`,
  in the panel `CFAR OS 2D`) with the pruning, peak interpolation (*Peak
  interp.*), plot extractor, tracking (e.g. *Track 3D PMBM*), the console output (printing the plots, track
  confirmations and messages; 0 with `--quiet`) and the display calls
  (handing the antenna, plots, detections, tracks and times to the PPI),
  the logging (*Logging (copy)*: the copies of the block outputs handed to the
  log writer; 0 without a log) and their total: the time the processing thread spends per PRI, display
  calls included. Every label has at most 15 characters (longer names are
  shortened, `1-D` -> `1D`), so the values stay inside the panel. Then
  *PPI draw (GUI)*: the time the GUI thread spends
  taking the data and drawing the PPI, per PRI, *Screen record*: the time the
  GUI thread spends grabbing the frames of the screen recording (the encoding
  runs in ffmpeg, a process of its own), per PRI, and *Log writer*: the time
  the writer thread of the log spends in the files, per PRI; these run on
  other threads (cores) at the same time as the processing, so they do not
  lengthen the PRI processing and are not in the total. The worker posts its
  accumulated times 4 times a second; the console and display times are
  also printed at the end (`Output per PRI`).

**Logging** (`logger.c`; the tab *Controls* or `--log-dir`, `--log-name`,
`--log-blocks`): the outputs of the selected blocks of every PRI as MAT-files
(-v6), each block in its folder of `<folder>/<name>/`:

| Folder, file | Variables |
|---|---|
| `radar_parameters.mat` | written when the log starts: struct `params` with every setting of the processing chain at that moment: `info` (start time, configuration file, blocks, last PRI before the start), `antenna` (channels, channels processed, beams, DBF matrix `W` [beams x channels] complex, beam elevations, tilt, height, rotation, ranges), `ddc`, `short` and `long` (carrier, waveform, receive interval, compression filter `taps` complex, range axis, CFAR cells, velocity axis), `slowTime` (CPI, stagger, clutter filter, Doppler method, window, noise gains, Doppler axis, NUFFT matrices `nufftA` [bins x samples x stagger], notch), `cfar` (detector, window, the threshold factor **in use** with its Pfa, and the design value of the configuration, CE table), `report`, `tracker`, `runtime` (matched filter method, threads, update skipping, range-Doppler rate) |
| `log_info.txt` | what the log holds, the CFAR threshold at the start and the changes during the log (*Apply* of the CFAR threshold: time, old and new threshold, Pfa, pulse number) |
| `screen_record.mp4` | with *Screen record* (`screen`): the video of the window, see Screen recording below |
| `ddc/ddc_<n>.mat` | `I`, `Q` (int16 [samples x channels], all channels of the PRI as received) and `hdr` (pulse and scan number, time, azimuth, PRI, stagger index, DDC rate, time of the first sample, receive intervals): the format of the simulator's DDC files, so a log is processed again with `radar_stream_send <folder>/<name>/ddc` (or `replay_ddc_udp.m`); `hdr.pri_s` is the time to the next PRI of the log |
| `dbf/dbf_<n>.mat` | `short`, `long`: the beamformer output (complex single [beams x samples], the pulse compression input: zero outside the receive window), `shortFirstSample`, `longFirstSample` (1-based DDC sample of the first column), `hdr` |
| `slc/slc_<n>.mat` | compressed range profiles after cancellation (only with the SLC), same axes and shape as `mf/` |
| `mf/mf_<n>.mat` | `short`, `long`: the pulse compression output (complex single [beams x range cells]), `shortRange_m`, `longRange_m`, `hdr` (as `cfg.io.saveMf` of the simulator) |
| `doppler/doppler_<n>.mat` | only PRIs with a CPI update: `short`, `long`: the range-Doppler power after the noise-gain equalisation (single [beams x range cells x Doppler bins], the map the CFAR tests), `f_Hz`, `shortV_mps`, `longV_mps`, `shortRange_m`, `longRange_m`, `hdr` (as `cfg.io.saveDoppler`) |
| `detection/detection_<n>.mat` | `dets`: the CFAR detections after the pruning (and the peak interpolation) of the PRI's CPI updates, `plots`: the plots closed in the PRI, one row each with the columns of `columns` (pulse 1 short / 2 long, pulse number, time, azimuth, range, elevation, radial velocity, SNR, power, beam, range cell, Doppler bin (1-based), hits), `hdr` |

`<n>` is the pulse number (7 digits). The processing thread only copies the
data of the PRI (time *Logging (copy)* in the timing panel); a writer thread of
normal priority writes the files (*Log writer*). The files of a PRI are
written when the next PRI arrives (then its `pri_s` is known). One file per
PRI and block keeps every block a folder of its own; the writer queue holds
up to 1 GB: when the disk cannot keep up (e.g. the Doppler maps of every
update: 48 MB per update with 21 beams, 2245 range cells and 64 bins), whole
PRIs are dropped from the log and counted (shown in the tab and printed when
the log ends). *Stop logging* writes the queued PRIs first. At the end of the
run the log is closed the same way. A log may hold only the screen recording
(no block checked): then `radar_parameters.mat`, `log_info.txt` and the video.

**Screen recording** (*Screen record* in the tab *Controls*, `--log-blocks
...,screen`): from *Start logging* to *Stop logging* the whole window of the
receiver (the shown tab, the panel, the tab bar, with every setting the user
changes) is recorded with the mouse pointer (drawn on the frames: an arrow,
with a yellow ring while a button is pressed) and the sound of the
microphone into `screen_record.mp4` of the log (H.264 and AAC; without
libx264 in ffmpeg MPEG-4 video). Qt itself has no screen recorder in Qt Widgets
(Qt 6.5+ Multimedia has `QScreenCapture` with `QMediaRecorder`, a module
that Qt 5 and many installations lack), so the receiver uses **ffmpeg**,
which must be installed: Linux `sudo apt install ffmpeg`; Windows: the
`ffmpeg.exe` of a build from ffmpeg.org (e.g. gyan.dev) next to
`radar_receiver.exe` or on `PATH` (or `--ffmpeg PATH`). A GUI timer grabs
the window (`QWidget::grab`: the window as drawn, also when other windows
cover it; menus and dialogs are windows of their own and are not in the
video) at 10 frames per second (`--record-fps`), at most 1920 pixels wide,
and writes the frames to ffmpeg, which encodes them in its own process
(`-preset ultrafast`). The frame rate is constant: a frame that comes late
is repeated, so the video keeps the time of the sound. The sound (no checkbox: always when a
microphone delivers sound): `--record-audio auto` (default) takes
the default input: on Linux PulseAudio's default source (else ALSA
`default`), on Windows the first DirectShow audio device (a headset in the
3.5 mm jack is usually *Microphone (Realtek ...)*: choose it as the default
recording device of the system, or name it with `--record-audio
"dshow:audio=Microphone (Realtek(R) Audio)"`; `ffmpeg -list_devices true -f
dshow -i dummy` lists the names). When no input delivers sound the video is
recorded without it (noted in the tab). *Stop logging* (or closing the
window) ends the file: ffmpeg writes its index, so stop the log before
killing the program. Grabbing a frame costs the GUI thread about one redraw
of the window (*Screen record* in the timing panel; measured about 10 ms per
frame for 800 x 800 pixels without a GPU), and ffmpeg one core at most; the
processing thread is not involved.

**CFAR detectors** (`cfar.c`, `cfg.cfar.type` and `cfg.cfar.method` in the
configuration): the same CA (mean of the training cells), GO / SO (larger /
smaller mean of the two half windows: before and after the cell in range
with the 2-D and range windows, below and above it in Doppler with the
Doppler window), OS (k-th smallest training cell) and CE (censored mean:
the mean of the training cells without the largest `nTrain - cfarCeKeep`,
in proportion at the range edges) detectors as
`cfar_detect.m`, each with the 2-D, range or Doppler window. CA keeps its
running box sums; GO and SO use running Doppler sums and range prefix sums
in double; OS counts, for the local peaks only (the other cells cannot
survive the pruning), the training cells below P/alpha, and selects the
k-th one only for a detection (its noise estimate); CE gathers the training
cells of the local peaks, selects the kept ones and averages them. The false alarm
probability of a threshold (`cfar_pfa()`, the PPI threshold field) is the
closed form for CA and a numerical integral (the same as `cfar_pfa.m`) for
GO, SO, OS and CE (CE: with the table of its statistic, record
`cfarCeTable`, from `cfar_ce_table.m` or `radar_export_config`).

**Doppler processing**: the FFT (fixed PRF; staggered PRF: the de-interleaved
rows) or, with `cfg.proc.staggerDoppler = 'nufft'` (record `dopplerMethod`
= 1), the NUFFT of the whole CPI: for every block of 32 cells the rowLen MTI
outputs times the matrix `nufftA` of the stagger position of the oldest
output (`nfft` velocity bins, rows already scaled for a flat noise floor;
the cells beyond `cfg.mti.maxRange_m` divided by `nufftBypassGain`), P =
|.|^2. The MTI notch is around the bin `zeroBin` (none when zero velocity is
not on the grid). It costs nfft x rowLen complex multiply-adds per cell and
CPI update (see the timing panel): with the default staggered PRF (48 elements,
21 beams, 128 bins x 114 outputs) `radar_bench` measured 24.5 ms per update
for the Doppler block against 1.9 ms with the de-interleaved rows (2 threads
of a 4-vCPU VM), and the CFAR 5.0 ms against 1.2 ms (4 times the Doppler
bins). For real time raise `cfg.proc.updateEvery`, use fewer bins
(`cfg.proc.nufft.nPoints`) or more threads.

**Channels**: the DBF combines the elements `chDbf` of every PRI
(`cfg.rx.nChannelsUsedDbf`, element numbers; older files: the first
`nChUsed`) with the DBF matrix of those elements; a PRI needs the channels up
to the largest element number used by the DBF and the SLC (more are
accepted, e.g. a 4-channel DDC stream of which only the first is used). The
DDC log keeps every channel.

**Sidelobe canceller** (`cfg.slc`, configuration records `slcEnabled`,
`chSlc`, `slcMethod`, ..., `<pulse>_slcTrainFirst` / `_slcTrainCount`;
`sidelobe_canceller.c`): after pulse compression, every compressed beam minus the compressed auxiliary elements
`chSlc` (`cfg.rx.nChannelsUsedSlc`) with weights estimated in every PRI from
the selected range cells of the sub-pulse. The available algorithms are QRD-SMI (QR decomposition of the
training samples with diagonal loading), QRD-RLS (Givens rotations carried
over the PRIs with a forgetting factor) or NLMS, in double precision; the
same as `sidelobe_canceller.m` (the C and MATLAB outputs agree to 1e-6,
`test_slc.m`). Its time is the row *SLC* of the block times and of the
summary at the end.

**Tracking** (`cfg.track.enable` in the configuration, `tracker.c`, which
selects `cfg.track.method`): `tracker_ekf.c`, the same EKF as `track_ekf.m`
(2-D or 3-D, constant velocity or constant acceleration, global nearest
neighbour association on batches of plots), or `tracker_pmbm.c`, the same
multi-target Bayesian tracker as `track_pmbm.m` (PMBM filter: Poisson
undetected targets, multi-Bernoulli mixture with Murty's k best
assignments; IMM-UKF state estimation with the CV, CA and coordinated-turn
models; see `../README.md`). The track updates of both are identical to
MATLAB's (`tests/test_tracker.c` with `../tests/test_tracker.m` and
`../tests/test_tracker_pmbm.m`). The tracks CSV (`--tracks-csv`) has, for the
PMBM, the existence probability and the model probabilities (`pCV, pCA,
pCT`) as its last columns. The radial velocity of the plots is a measurement as
well (`cfg.track.useRadialVelocity`): unambiguous when no target can be
faster than half the span of the Doppler axis (fixed PRF at 170 MHz:
+-441 m/s), otherwise unfolded with the range rate the track predicts. Once
per PRI it gets the plots of that PRI, associates a complete batch and
deletes old tracks (and, with `trackMinSpeed` > 0 from
`cfg.track.minSpeedEnable`, the tracks with 2+ updates slower than
`cfg.track.minSpeed_mps`), as `run_radar_sim.m` does; a gap in the pulse numbers
and the end of the data associate the open batch. Confirmations are printed
on the console (with their radial velocity; `cfg.console.plots`,
`--quiet`), and the number of updates at the end.

The PPI is interactive:

| Action | Effect |
|---|---|
| mouse wheel | zoom in/out around the cursor (up to x500); rings adapt to the visible range |
| left drag | pan |
| double click, `R`, `Home` | reset the view |
| hover over a plot or detection | data tip: range, azimuth, elevation, radial velocity, SNR, time, sub-pulse, CPI hits (plots), beam/cell/bin, pulse number |
| click on a plot or detection | pin its data tip on the display (click again to remove it) |
| right click | options: show plots / detections / both, short/long pulse, plot labels, range rings, antenna trail, plots shown (until the antenna passes again / two scans / all until cleared), minimum SNR, reset view, clear display, remove data tips, pause, save a screenshot |
| `+` `-`, arrows | zoom, pan |
| `C` | remove the pinned data tips |
| `D` | next display mode (plots / detections / both) |
| space, *Pause display* button | pause/resume the display (the processing continues; no new plots, video or range-Doppler map are taken, those of the pause are shown on resume, up to the queue limits) |
| `S` | save a screenshot (PNG) |
| `T` | show/hide the tracks |

The status line shows the zoom and the range, azimuth and east/north
position of the cursor.

## Speed

The processing is written for x86 CPUs with AVX2:
* The data is float and stored as separate real and imaginary arrays, so
  the inner loops of every stage vectorise.
* DBF: three beams are formed per pass over the channel data.
* Matched filter: FFT fast convolution (the valid convolution, within float
  rounding) or direct convolution, whichever is faster for the filter
  length and the number of threads. The FFTs of up to 24 beams run as the
  lanes of one batched FFT. A single element (no DBF) is split into the 8
  interleaved sub-sequences of a four-step FFT (8 FFTs of length N/8 as the
  lanes of one vector, twiddles, FFTs of length 8 over the lanes), so its
  fast convolution is vectorised too: 15 us instead of 55 us for the long
  pulse of the 80 km configuration (300 taps, 771 range cells).
* Only the matched filter outputs that the MTI needs are kept, and the MTI
  output of every pulse is computed once and kept in a ring, stored by
  blocks of 32 cells (`[block][slot][32]`), so that the Doppler processing
  of a block reads contiguous memory.
* Doppler: radix-2^2 FFTs of 32 cells at once (a block of 128 x 32 complex
  values fits the L1 cache).
* CFAR: beam by beam, so the data stays in the cache. The range sums of a
  Doppler row come from partial sums of 1, 2, 4, ... cells, added in one
  pass; only the rows d-oD ... d+1+oD are kept (a ring of 16 rows instead
  of the range sums of the whole map); the Doppler sums are running sums
  (double). The local peak test is part of the CFAR test (see Pruning).
  With fewer beams than threads (one element) the tested range cells are
  split into chunks of at least 64 cells for the threads; each chunk sums
  the cells its windows need, so the sums and decisions are those of the
  whole beam.
* Noise floor (the SNR of the reports): the exact median of the beam's map
  (as MATLAB's `median`), selected among the values of a bracket around the
  median of the previous update (about 1 % of them; one vectorised pass
  counts the values below the bracket and copies those inside it); a sample
  of 2048 values gives the bracket when that one misses. It took more time
  than the CFAR itself with the histogram of the previous version. With
  `cfg.report.snrNoise = 'cfar'` (record `snrNoise` of the configuration;
  older files without it: median) the SNR uses the CFAR noise estimate of
  the cell, which the CFAR keeps for its detections, and no median is
  computed (about 0.03 ms less per PRI with one element; the SNR of a
  target near a strong one or near clutter residue is too low).
* Plot extractor: a detection joins the oldest open group near it, found in
  a hash grid of the cells (beam, range cell, Doppler bin / 8) instead of a
  search through all open groups (with a low threshold there are thousands).
* All stages are split over threads with OpenMP, and all buffers are
  allocated once. A loop never gets more threads than it has work items
  (beams, range chunks, cell blocks). Otherwise every idle thread has to be
  woken and reach the closing barrier; with the PPI and the UDP input on the
  other cores that wait made the single-beam matched filter take more than
  1 ms per PRI instead of about 0.1 ms.
* `radar_bench` measures the time of every block on synthetic PRIs (noise,
  moving targets, optional clutter) for a list of CFAR thresholds, without
  the network, the display and the console: `radar_bench --config
  config/radar_config_1ch.bin --threads 11`. The default thread count is
  all logical CPUs but one: on a CPU with performance and efficiency cores
  (e.g. a Core i5-13420H: 4 + 4 cores, 12 threads, so 11 threads) that
  leaves one logical CPU for the UDP input and the PPI; compare
  `--threads 4`, `6`, `8` and `11` with `radar_bench` and start the
  receiver with the fastest one.

Processing time per PRI with `radar_bench` (synthetic PRIs with moving
targets, Doppler/CFAR on every pulse, mean over 1000 PRIs (300 with 48
elements) and two runs; the 80 km default radar: 262 + 771 range cells;
4-vCPU Intel Xeon VM, built with `-march=native`), before and after the
changes to the CFAR, pruning, noise floor, plot extractor and single-beam
matched filter listed above (the reports, plots and tracks are the same):

| Configuration | Threads | CFAR threshold | before | now |
|---|---|---|---|---|
| 1 element (`config/radar_config_1ch.bin`) | 3 | 12.8 dB (Pfa 1e-8, default) | 1.44 ms | 0.35 ms |
| | 3 | 8 dB (Pfa 2e-3) | 1.53 ms | 0.44 ms |
| | 3 | 6 dB (Pfa 2e-2) | 2.33 ms | 0.87 ms |
| | 1 | 12.8 dB | 1.56 ms | 0.64 ms |
| 48 elements, 21 beams (`config/radar_config.bin`) | 3 | 12.8 dB | 7.9 ms | 6.0 ms |
| | 3 | 8 dB | 24.7 ms | 9.2 ms |

With one element and the default threshold the CFAR block (CFAR, pruning
and reports, the "CFAR" row of the PPI panel) took 1.22 ms of the 1.44 ms,
most of it the median of the noise floor (computed for every sub-pulse with
a detection); now 0.21 ms. The matched filter went from 0.07 to 0.02 ms,
the Doppler processing from 0.14 to 0.11 ms. At 6 dB the plot extractor
took 0.31 ms (now 0.07 ms), with 48 elements at 8 dB 8.2 ms (now 0.65 ms).
With a threshold at which most cells are false alarms (4 dB, Pfa 8e-2:
1100 detections per update, 14 000 plots in a second) the EKF tracker
takes 7 - 8 ms per PRI: it gets thousands of false plots. The replays of
`tests/test_c_receiver.m` (fixed PRF, 50 km: 262 + 371 range cells, 3
threads) now take 0.18 ms per PRI with one element and 2.7 ms with 48
elements.

Measured with the previous version (replay of the six-target streams of
`tests/test_c_receiver.m`: 48 channels, 21 beams, both sub-pulses, 273 +
382 range cells; 4-vCPU Intel Xeon VM at 2.1 GHz, AVX2):

| PRF | Threads | Doppler/CFAR every pulse | every 8 pulses |
|---|---|---|---|
| fixed (CPI 114, FFT 128) | 1 | 8.6 ms | 1.6 ms |
| fixed | 3 | 3.6 ms | 0.80 ms |
| staggered (4 x 28, FFT 32) | 1 | 4.4 ms | 0.91 ms |
| staggered | 3 | 1.7 ms | 0.63 ms |

DBF, matched filter and MTI together take about 0.45 ms per PRI with 3
threads. One Doppler/CFAR update of both sub-pulses takes about 4 ms (fixed
PRF), so with `--update-every 8` the receiver keeps up with 1000 PRIs/s on
this small machine. In a real-time test (`radar_stream_send`, 2.7 Gbit/s
over localhost) it dropped no PRIs and plotted every target, with
`--update-every` 1, 4 and 8. With every-pulse updates, about three quarters
of the updates were skipped automatically. A desktop CPU with 8 or more cores is
correspondingly faster. The 80 km default configuration has about twice as
many long-pulse range cells. Another 4-vCPU VM (Xeon at 2.8 GHz, AVX-512)
was about 1.6 times slower (fixed PRF, 3 threads: 6.0 ms per PRI, 1.35 ms
every 8 pulses; the same with the receiver before the latest fixes). In the
real-time test with `--threads 2` it still dropped no PRIs and plotted every
target: with `--update-every 8` about half of the updates were skipped (fixed
PRF; a third with the staggered PRF), with every-pulse updates nine tenths.

**CFAR detectors: processing time** (`radar_bench`, 4-vCPU VM, 3 threads,
Doppler/CFAR on every pulse, each detector at its threshold for Pfa 1e-8,
2-D window; "CFAR" = CFAR with the pruning and the reports, per PRI):

| Elements | CA | GO | SO | OS (rank 0.9) | total per PRI with CA / OS |
|---|---|---|---|---|---|
| 48 (21 beams) | 3.1 ms | 7.7 ms | 7.9 ms | 5.0 ms | 6.0 / 8.2 ms |
| 1 | 0.22 ms | 0.43 ms | 0.42 ms | 0.45 ms | 0.36 / 0.62 ms |

CA keeps its float box sums; GO and SO need the two half sums of every
cell (double prefix sums, a branch-free loop for the interior cells); OS
counts the training cells of the local peaks only and stops as soon as too
many lie above P/alpha. The PMBM tracker costs about as much as the EKF at
the design threshold (about 1 us per PRI with a few plots per scan).

**Real time.** Doppler processing and CFAR on every new pulse, as in MATLAB,
take longer than a 1 ms PRI on a small PC. The receiver handles this in two
ways:
* `--update-every N` (for example 4 or 8) runs Doppler, CFAR and plot
  extraction every N pulses: 0.14 or 0.29 deg of antenna rotation. The fast
  time processing (DBF, matched filter, MTI) still runs for every pulse.
* Independently of that, when the processing falls behind a live stream
  (more than a quarter of `--queue` waiting), Doppler/CFAR updates are
  skipped until it has caught up. DBF, matched filter and MTI continue, so
  the CPI buffers stay complete. An update after skipped ones counts for all
  the pulses it covers. A plot then still needs detections over the same
  azimuth extent (2 deg), so targets are still plotted as long as some
  updates run while they are in the beam.
  `--no-skip` switches this off.

Without skipped updates the plots are exactly those of MATLAB. The default
48-channel RDDC stream needs 10 Gbit Ethernet and a receive buffer of
at least 32 MB (see "Input: UDP packets").

## Linux and real time

The receiver builds and runs on Linux as it is (all tests run on Linux);
nothing has to be changed. For CLion and Qt on Ubuntu 24.04 / Debian 12:

```sh
sudo apt install build-essential cmake qt6-base-dev zlib1g-dev
```

(OpenMP comes with GCC; Qt 5 works too: `qtbase5-dev`.) In CLion open the
`radar_receiver` folder and choose the Release profile. Allow the large UDP
receive buffer (2.35 Gbit/s of IQ data with 48 elements) and, for
`--serial`, the serial port.

```sh
echo 'net.core.rmem_max=33554432' | sudo tee /etc/sysctl.d/90-radar.conf
sudo sysctl --system
sudo usermod -aG dialout $USER
```

**Ubuntu real-time kernel** (https://ubuntu.com/real-time, PREEMPT_RT).
From Ubuntu 26.04 on it is in the normal archive, free and without Ubuntu
Pro:

```sh
sudo apt install ubuntu-realtime
sudo reboot
uname -v                            # contains PREEMPT_RT
```

Ubuntu 22.04 and 24.04 need Ubuntu Pro (free for personal use on up to 5
machines): `sudo pro attach <token>`, `sudo pro enable realtime-kernel`.
The previous kernel stays installed and can be chosen in the GRUB menu
(Esc or Shift while booting); remove the real-time one with
`sudo apt remove ubuntu-realtime` and its `linux-image-*realtime*`
packages. Before installing it, measure whether it is needed at all: the
average processing time does not get shorter (the kernel bounds the delays,
it does not speed up the processing; throughput can even drop a little),
and with the PRI queue of the input thread delays of a few ms cost no PRI.
`sudo apt install rt-tests; sudo cyclictest -m -p 90 -t -i 200 -D 5m` shows
the largest scheduling delay (`Max`, us) of this computer under its normal
load. The proprietary NVIDIA driver and DKMS modules (VirtualBox, some
Wi-Fi drivers) may not build for the real-time kernel.
(For Intel Core / Atom CPUs Ubuntu also offers `--variant=intel-iotg`, the
same kernel with Intel's time-coordinated computing support; the generic
variant is enough here.) The real-time kernel bounds the time until a
thread of high priority runs, but only threads with a real-time priority
profit from it: the receiver therefore sets it itself (nothing else changes
in the program):

```sh
radar_receiver --config cfg.bin --ppi --rt-priority 40 --cpus 2-7 --input-cpus 1 --mlock
```

* `--rt-priority 40`: the processing thread and its OpenMP workers run with
  SCHED_FIFO 40, the UDP input thread with 41 (it must empty the socket
  even while an update runs). Stay below 50: the interrupt threads of a
  PREEMPT_RT kernel (network card, timer) run at 50 and must not wait for
  the processing. The PPI (Qt GUI thread) keeps the normal priority, so a
  slow redraw never delays the processing.
* `--cpus 2-7`, `--input-cpus 1`: the processing threads only on CPUs 2-7,
  the input thread on CPU 1; the PPI, the network interrupts and the rest of
  the system use the others. The thread count is the number of CPUs given.
  The OpenMP workers inherit priority and CPUs (do not also set
  `OMP_PLACES` / `OMP_PROC_BIND`). On a CPU with performance and efficiency
  cores give the processing the performance cores: `lscpu --extended` shows
  them (the larger `MAXMHZ`; on a Core i5-13420H usually CPUs 0-7 are the
  4 performance cores with their two hardware threads each and CPUs 8-11
  the efficiency cores). Measure the choice with `radar_bench`.
* `--mlock`: all memory is locked (`mlockall`) and freed memory stays in the
  process, so no buffer causes a page fault during the processing.

Without the permission the receiver prints a warning and runs with normal
priority (or unlocked memory). Allow it once for the user (log in again):

```sh
echo "$USER - rtprio 95"          | sudo tee -a /etc/security/limits.d/90-radar.conf
echo "$USER - memlock unlimited"  | sudo tee -a /etc/security/limits.d/90-radar.conf
```

or for the program: `sudo setcap cap_sys_nice,cap_ipc_lock+ep radar_receiver`
(again after every build). Further settings of the system that make the
timing steadier (none is needed to run the receiver):

* keep the processing CPUs free of other work: kernel parameters
  `isolcpus=2-7 nohz_full=2-7 rcu_nocbs=2-7` (in `GRUB_CMDLINE_LINUX`,
  then `sudo update-grub`); the receiver's `--cpus 2-7` still uses them;
* the interrupts of the network card on the CPU of the input thread or next
  to it: `/proc/irq/<n>/smp_affinity_list` (stop `irqbalance`);
* CPU frequency governor `performance` (`cpupower frequency-set -g
  performance`), and in the BIOS/UEFI deep C-states off when the latency
  still varies;
* idle OpenMP workers wait actively for a while (GNU OpenMP: about 0.1 -
  0.3 ms) and with SCHED_FIFO nothing of lower priority runs on their CPU
  meanwhile; on CPUs that are not isolated set `OMP_WAIT_POLICY=passive`
  (they then sleep at once, and waking them costs a few microseconds).

The kernel stops real-time threads for 50 ms in every second when they would
take more than 95 % of a CPU (`kernel.sched_rt_runtime_us`); with the
processing well below the PRI this never happens.

## Sending DDC files or a recording with the PRI timing (`radar_stream_send`)

`radar_stream_send` sends recorded DDC data over UDP at the real PRI rate
(or `--speed X` times faster), so the receiver can be tested in real time
without MATLAB. The source is either

* a folder of DDC files `ddc_<n>.mat`, written by the simulator with
  `cfg.io.saveDdc = true` (one file per PRI: `I`, `Q`, `hdr`), or
* a stream recorded with `radar_receiver --record FILE`.

The data are not processed: every PRI of a DDC file is split into exactly
the datagrams that the simulator sends live (`udp_make_packets.m`), with
`--payload` bytes of samples per datagram; a recording is sent datagram by
datagram as it was received.

```sh
radar_stream_send ../output/ddc_pulses --host 192.168.1.20 --port 50000
radar_stream_send ../output/ddc_pulses --payload 8192 --spread 0.8 --timing-csv timing.csv
radar_receiver --config cfg.bin --port 50000 --record stream.rec   # while MATLAB streams
radar_stream_send stream.rec --port 50001 --loops 10
```

| Option | Default | Meaning |
|---|---|---|
| `--host H`, `--port N` | 127.0.0.1, 50000 (RDDC) or 7121 (TVR) | UDP data destination (IPv4) |
| `--speed X` | 1 | replay speed (0 = as fast as possible) |
| `--payload BYTES` | 1400 | DDC bytes per datagram (DDC files only; 1400 fits a 1500-byte MTU) |
| `--spread F` | 0 | send the datagrams of a PRI evenly over the fraction F of the PRI instead of as one burst |
| `--no-gaps` | | a skipped sector lasts one PRI. Recorded RDDC uses the mean PRI across the gap because its header stores pulse numbers and start times only. The original timestamps stay in the datagrams. |
| `--catch-up` | | after a late PRI, send the next ones at once until the original schedule is reached (default: keep the PRI spacing, no burst) |
| `--loops N` | 1 | send the data N times; pulse numbers and times continue |
| `--queue N` | 256 | PRIs read ahead (filled before the first PRI is sent) |
| `--timing-csv FILE` | | scheduled and real send time and delay of every PRI |
| `--quiet` | | only the summary |
| `--format rddc\|vbdr` | `cfg.udp.format` | TVR VBDR sends one complex IQ channel and one real IF channel. |
| `--board-port N` | `cfg.board.port` (5000) for RDDC, 5000 for TVR | TCP listen port for commands and replies. Match the receiver's board port. |
| `--no-board` | | disable the TCP control server |

Timing:
* The send time of every PRI is its PRI start time from the header
  (`hdr.time_s`) divided by `--speed`, on one monotonic clock: errors do not
  accumulate. The sender sleeps until 2 ms before the send time (20 ms on
  Windows, where `Sleep` can wake a timer tick late) and busy-waits for the
  rest. On this 4-vCPU VM, with nothing else running, the PRIs left with a
  median delay of 0.1 us and the PRI intervals were within 13 ... 34 us
  (99 %) of the 1 ms PRI, 1000 PRIs/s at 2.2 Gbit/s with 1400-byte payloads.
  Late PRIs come from the operating system (the VM stalled the process for
  up to a few ms now and then).
* A reader thread reads and splits the files ahead into a queue of
  `--queue` PRIs, so reading never delays a PRI (1 ms PRI: 256 PRIs =
  0.26 s of data, 88 MB for 48 channels). Reading a 48-channel file takes
  less than 0.5 ms.
* At the end a summary gives the number of late PRIs, the largest and the
  median delay and the error of the PRI intervals.
* When the receiver runs on the same PC, leave a core for the sender
  (`--threads`) and use `--update-every` so the receiver keeps up; on this
  4-vCPU VM, with `--threads 2 --update-every 8`, all 397 PRIs of a
  48-channel recording arrived complete and gave the MATLAB plot.

## Real-time simulator (`radar_live_sim`)

`radar_live_sim` (a run configuration in CLion) is `radar_generate_ddc` in
real time: it simulates every PRI of `../radar_config.m` (targets, terrain
clutter, leakage, STC, noise, ADC, fixed-point DDC) and sends it to the
receiver at its PRI time, in the format of `cfg.udp.format` (RDDC or VBDR),
until Ctrl+C. Producer threads (`--threads`, default all cores) simulate the
next PRIs ahead into a ring of 64 PRIs; the main thread sends every PRI on
one clock and answers the board commands in the idle time (it acts as the
board: every command is printed, the registers are kept and read back).

TVR uses mode, code, shared RF and PRT indices. RDDC also supports
independent F1 and F2, plus rotation speed (0x32) when `cfg.board.sendRpm = true`.
After 0.3 s without another write the simulator evaluates `radar_config.m` with
the new settings, drops the PRIs simulated ahead and goes on from the time,
azimuth and pulse number reached. STC, gain and the operation mode are only
stored. With the receiver's PPI (Radar Settings) this gives a closed loop:
choose another mode in the PPI, the simulator switches, the receiver
processes the new mode.

```sh
radar_live_sim                                        # cfg.udp, cfg.board of ../radar_config.m, until Ctrl+C
radar_live_sim --format vbdr --set "cfg.ant.nElements = 1;" --fidelity fast
radar_live_sim --set "cfg.sim.sectors_deg = [20 60];" --speed 0.25 --threads 2
```

| Option | Default | Meaning |
|---|---|---|
| `--config-m FILE`, `--set STMT` | `../radar_config.m` | as `radar_generate_ddc` |
| `--host H`, `--port N` | `cfg.udp.host`, `cfg.udp.port` (RDDC) or `cfg.udp.vbdr.port` (TVR) | the receiver |
| `--format rddc\|vbdr` | `cfg.udp.format` | packet format |
| `--payload BYTES` | `cfg.udp.payloadBytes` | RDDC bytes per datagram. TVR uses fixed sizes. |
| `--threads N` | all cores | producer threads |
| `--targets FILE.csv` | `cfg.scenario` | targets (as `radar_generate_ddc`) |
| `--fidelity full\|fast` | `cfg.sim.liveFidelity` | `full`: as `radar_generate_ddc`; `fast`: the signal at the DDC rate (targets, leakage, STC, noise; no terrain clutter, no ADC clipping, the pulse not shaped by the DDC filters) |
| `--board-port N` | `cfg.board.port` (5000) | TCP listen port for RDDC or TVR commands and replies |
| `--no-board` | | do not answer the board commands |
| `--speed X` | 1 | send X times as fast as real time (e.g. 0.25 when the receiver runs on the same slow computer) |
| `--max-pulses N`, `--duration S` | | stop after N PRIs / S seconds of simulated time |
| `--quiet` | | only errors and the summary |

The schedule is endless (`cfg.sim.nScans` is not used); `cfg.sim.sectors_deg`
limits the PRIs simulated and sent, the time and azimuth advance outside
the sectors too. When the producers cannot keep up, the PRIs go out later
than their time and the simulated time runs slower than the real time: the
PRTs in the stream stay those of the radar, and the progress line (every
5 s) says how many PRIs were late and how far the simulation is behind.
On this 4-vCPU VM: 48 elements with `full` took tens of milliseconds per PRI
(far from real time); one element with `fast` kept up with 1000 PRIs/s on 2
threads; the receiver on the same VM detected the target of the six-target
scenario at 30 deg (11.9 km, -234 m/s) from both fidelities over VBDR.

## Tests

| Test | What it checks |
|---|---|
| `tracker` (`tests/test_tracker.c`) | (the tracker of the configuration, `cfg.track.method`) two crossing targets over 6 scans, 3-D and 2-D (plots with radial velocity): two confirmed tracks that stay on their targets; GNN with two targets 200 m apart: each track stays on its own target; speed gate: a 3 m/s track is deleted at its second update with `trackMinSpeed` = 5 m/s, a 100 m/s one kept; with plots, a configuration and the track log from `../tests/test_tracker.m` (CV and CA, 2-D and 3-D, with and without the radial velocity, staggered PRF with folded plot velocities), every C track update equals MATLAB's (same plot, state within 1e-6); with the calls of `../tests/test_tracker_pmbm.m` (16 PMBM cases: maneuvers, constant acceleration, 30 false plots per scan, close and crossing targets, the challenge scenario) every update of the C PMBM tracker equals MATLAB's |
| `core` (`tests/test_core.c`) | batched FFT against a direct DFT; plot extractor, also on random dense detection streams (hundreds of open groups) against the linear search of `plot_extractor.m`: the same plots in the same order; a moving target through the whole chain with the exported configuration (its velocity a quarter of the Doppler axis from zero, for any carrier frequency; one plot at the right range, velocity and beam); direct and fast-convolution matched filters give the same plot; the same target with the CFAR threshold raised to 45 dB at run time gives no detection; `cfar_pfa()` against the closed forms of CA, GO, SO and OS (one look) and the Pfa 1e-8 of the configured threshold; the display taps of the processor (`processor_set_profile`, `processor_set_rdmap`): a DBF and an MF profile every PRI, the MF peak in the target's range bin, the DBF echo above the noise, the range-Doppler map of the target's beam with its peak at the target's range bin and Doppler bin and only that beam's detections; the raw video of the PPI (`video.c`): mean power over the channels, the short-pulse samples up to the handover, then the long-pulse samples, in the right range bins; records with 500 DDC samples more than the configuration (large values after the last receive window) give the same plot |
| `core_phasecode` | the same core test with `config/radar_config_phasecode.bin` (both sub-pulses P4 phase codes with mismatch filters; the same as mode 0 of the default `radar_config.bin`): the echo is the real code, the plot lies on the target cell |
| `export_scan2scan`, `core_scan2scan` | `cfg.prf.mode = 'scan2scan'` exported and processed: the core test, and a target in a scan with PRF 1 and in the next scan with PRF 2 (stagger index 1, then 2): one change of the PRF, the settings of PRF 2 in use, the target found in both scans with its radial velocity on the Doppler axis of each PRF |
| `export_lfm_mode`, `core_lfm_mode`, `export_mode7`, `core_mode7` | radar mode 1 (single LFM pulse) and radar mode 7 (the last of the 8 modes, `cfg.modes.available = [0 ... 7]`) with only the long pulse (`cfg.wave.short.enable = false`), selected with `--set "...; cfg = apply_radar_mode(cfg);"`, exported and processed |
| `export_agility`, `core_agility` | stagger pair 3 (5 PRIs), phase codes 2 (short) and 4 (long) with their mismatch filters and a manual DDC record of 1820 samples from 0 us (the ADC record starts before the PRI), exported and processed; the core test drives a staggered configuration with the stagger positions in turn and the echo in the passband of the clutter filter |
| `export_mode2`, `core_mode2`, `export_blackman`, `core_blackman` | radar mode 2 (short pulse sent at 11 us, receive windows 40 - 248 us and 533 - 1780 us, PRI 1.8 ms: 3556 DDC samples, ranges 4.4 - 31.8 km and 31.8 - 200 km) and the Blackman Doppler window, exported and processed |
| `core_1ch` | the same core test with `config/radar_config_1ch.bin` (the default radar with one receive element, no DBF): four-step FFT and direct matched filter give the same plot |
| `cfar` (`tests/test_cfar.c`) | the CFAR detectors of `cfar.c` (CA, GO, SO, OS) against the statistic computed directly from the training cells combined with the direct local peak test: every decision and noise estimate, for every detector with the 2-D, 1-D range and 1-D Doppler windows and tested range intervals in the middle, at both range edges (also when the whole interval lies within the cells of the shifted windows) and over all cells, with the beams of the configuration and with one beam split into range chunks over 4 threads; the noise floor median equals that of a sorted copy (400 maps: odd and even sizes, ties, zeros, a structured half; with and without a bracket from the previous median); the pruning of tens of thousands of CFAR detections (a strong target with sidelobes, 3000 strong cells) gives exactly the cells of the direct pairwise rules; the peak interpolation: a Gaussian peak gives its exact fractional Doppler bin and beam, the Doppler bin wraps at the edge of the axis, the lowest beam keeps its centre, nothing changes with the options off |
| `cfar_1ch` | the same CFAR test with `config/radar_config_1ch.bin` |
| `udp_input` | reassembly with shuffled, duplicate, missing and foreign datagrams; timeouts; record and replay; fuzzing; TVR packet lengths, marker, IQ and IF data, previous PRT, missing frames, wrong modes, frame counter rollover and azimuth wrap. Per-PRI text limits with continued reception for both protocols |
| `board` (`tests/test_board.c`) | TCP exchanges with simulated RDDC and TVR boards, including split and consecutive requests, optional separators, invalid commands and reconnection. Startup readback, register changes, mode switches, settings import and export, reset and timeouts. |
| `live_sim_fast`, `live_sim_vbdr`, `live_sim_vbdr_single` | `radar_live_sim`: 300 PRIs with one element and the fidelity `fast`; 20 PRIs per TVR mode (dual in full simulation, single in fast simulation) |
| `ddc_files` (`tests/test_ddc_files.c`) | MAT-file reader with files written as MATLAB writes them (data in smaller storage types, small elements, skipped char field, compressed `-v7`: with zlib, or stored blocks for the built-in inflate without zlib; with zlib the built-in inflate is checked against zlib's dynamic and fixed Huffman blocks); folder listing; the datagrams of a DDC file are accepted by `udp_input.c` and give back the same PRI; corrupted, truncated, `-v7.3` and big-endian files are refused |
| `mfile` (`tests/test_mfile.c`) | the MATLAB subset of `radar_export_config`: function line, comments, block comments, continuation lines, matrices with spaces and unary minus, multi-line cells, `struct`, `fullfile`/`fileparts`/`mfilename`, precedence (`-2^2`), indexing, functions, `--set` statements, unevaluated MATLAB functions, subfunctions; function files with input arguments (in the caller's folder), `feval`, `sprintf`, a function file with an `if` block unevaluated, too many input arguments; errors with the line |
| `export_config`, `core_exported` | `radar_export_config` writes the configuration of `../radar_config.m`, and the core test runs the whole chain with it |
| `export_<variant>`, `core_<variant>` | the options of this revision exported and processed by the core test: `short_off` / `long_off` (one sub-pulse: its plot, no update of the other, the video of one sub-pulse), `carriers` (165 / 175 MHz, the clutter filter up to 50 km, a manual CPI of 96 pulses), `channels` (the DBF of the elements 5 ... 8 of 48: the target in its beam, the video over these elements), `slc` (DBF of the elements 1 ... 44, sidelobe canceller with 45 ... 48: the target through the SLC, and a noise jammer about 36 dB above the noise from one direction on every element: for QRD-SMI, QRD-RLS and NLMS the SLC output at least 10 dB below the pulse compression output and within 3 dB of the noise, without the jammer at most 1 dB more noise); the core test also checks the range limit of the clutter filter in every configuration (a stationary echo cancelled before it and kept beyond it, the same noise floor on both sides) |
| `tracker_tomht` | the self tests of `tracker` with the TOMHT tracker (`cfg.track.method = 'tomht'`) |
| `generate_ddc`, `generated_ddc_files` | `radar_generate_ddc` writes 4 PRIs of the default configuration (targets, terrain clutter, noise) and they are read back (`ddc_load`): the channels, consecutive pulses, the receive intervals of the header, signal present |
| `serial` | frame encoding and CRC; real output to a pseudo-terminal (Linux): exact bytes, 200-detection split, non-blocking drops, close |
| `ppi` | the Qt PPI runs off-screen with antenna updates, plots, detections and a CFAR threshold report and saves a snapshot |
| `ppi_interactive` | mouse, wheel and key events: data tips, cursor readout, zoom around the cursor, pan, pin/unpin, reset, filters, persistence options, pause, clear; detections (display modes, arcs drawn, data tips, key D); window panel: display mode box, CFAR threshold Apply/Default and its report, screenshot of the whole window, program icon in the resources, mean block times (labels of at most 15 characters, the peak interpolation row); raw video (box and key D, rows of 160 azimuth bins, noise floor, echo drawn, nothing where the antenna did not pass, plots hidden, Clear); DBF out / MF out (beam selector, profile wanted only in these modes and for the selected beam, rows of another kind or beam not shown, noise floor of one-sample rows, echo bright); range-Doppler tab (map wanted in both tabs, the PPI moved next to it and back, map drawn with the peak bright and the noise dark, spectrum at the strongest detection, hover readout, data tips of a detection, a cell and a spectrum point, zoom of both axes around the cursor and of one (Shift), pan by dragging, pin and unpin by a click, zoom and pins kept by a new map, reset by double click, range profile through the detection's Doppler bin, a map of another beam ignored, screenshot of the tab); pause button (no new map or plot while paused, the newest on resume, follows Space); data tip readable in the window; tracks (triangle drawn around the plot, data tip, PMBM data tip with existence and model probabilities, checkbox and key T, deletion); the video noise floor stays within 0.5 dB while the antenna crosses a 45 deg sector whose rows are 95% clutter (the mountains; the earlier running mean drifted 1.2 dB there and re-coloured the map); the application id and the desktop entry with the icon file (Linux); Radar Settings with a simulated board: the dropdowns of mode 0, the check at the start, a phase code chosen in the dropdown is written and read back and gives the new configuration, mode 1 (its phase code dropdown off), F2 with Apply (written as F2 - fcMin), screenshot `ppi_radar_settings.png` |
| `../tests/test_c_receiver.m` (Octave/MATLAB) | the six-target scenario streamed over UDP to this receiver: the C plots must match the MATLAB plots; the recording is replayed to check that the result is repeatable and to measure the time |
