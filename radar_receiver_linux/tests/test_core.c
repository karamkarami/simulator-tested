/*
 * test_core.c - unit tests of the processing core:
 *   1) batched FFT against a direct DFT,
 *   2) plot extractor (azimuth grouping, minimum hits, flush; random dense
 *      streams against the linear search of plot_extractor.m),
 *   3) the exported configuration (argv[1]) and a synthetic moving target
 *      processed end to end (DBF, matched filter, MTI, Doppler, CFAR,
 *      pruning, extraction): exactly one plot at the right range, radial
 *      velocity and elevation beam.
 */
#include "radar_rx.h"
#include "extractor.h"
#include "fft.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846

static int failures = 0;

/* The weight of element channel ch in a beam (the conjugate phase of the beam: a target steered to
 * it adds up), 1 for an element that is not in the DBF (cfg.rx.nChannelsUsedDbf). */
static void beam_steer(const RadarConfig *cfg, int beam, int ch, double *sr, double *si)
{
    *sr = 1;
    *si = 0;
    if (!cfg->dbfEnabled) return;
    for (int k = 0; k < cfg->nChUsed; k++) {
        if ((cfg->chDbf ? cfg->chDbf[k] : k) != ch) continue;
        const double wr = cfg->wRe[beam * cfg->nChUsed + k], wi = cfg->wIm[beam * cfg->nChUsed + k], m = hypot(wr, wi);
        if (m > 0) { *sr = wr / m; *si = -wi / m; }
        return;
    }
}
#define CHECK(cond, ...) do { if (!(cond)) { failures++; printf("FAIL %s:%d: ", __FILE__, __LINE__); \
                                              printf(__VA_ARGS__); printf("\n"); } } while (0)

/* ------------------------------------------------------------------------ */

static void test_fft(void)
{
    const int sizes[] = { 2, 8, 32, 128, 512 };
    const int nSig = 5;
    for (size_t t = 0; t < sizeof sizes / sizeof sizes[0]; t++) {
        const int n = sizes[t];
        FftPlan plan;
        CHECK(fft_plan_init(&plan, n) == 0, "plan %d", n);
        double *xr = malloc(sizeof(double) * n * nSig), *xi = malloc(sizeof(double) * n * nSig);
        float *re = malloc(sizeof(float) * n * nSig), *im = malloc(sizeof(float) * n * nSig);
        srand(1234 + n);
        for (int c = 0; c < nSig; c++)
            for (int m = 0; m < n; m++) {
                xr[c * n + m] = rand() / (double)RAND_MAX - 0.5;
                xi[c * n + m] = rand() / (double)RAND_MAX - 0.5;
                re[plan.bitrev[m] * nSig + c] = (float)xr[c * n + m];
                im[plan.bitrev[m] * nSig + c] = (float)xi[c * n + m];
            }
        fft_rows(&plan, re, im, nSig, nSig);
        double maxErr = 0;
        for (int c = 0; c < nSig; c++)
            for (int k = 0; k < n; k++) {
                double sr = 0, si = 0;
                for (int m = 0; m < n; m++) {
                    const double a = -2 * PI * k * m / n;
                    sr += xr[c * n + m] * cos(a) - xi[c * n + m] * sin(a);
                    si += xr[c * n + m] * sin(a) + xi[c * n + m] * cos(a);
                }
                const double e = hypot(re[k * nSig + c] - sr, im[k * nSig + c] - si);
                if (e > maxErr) maxErr = e;
            }
        CHECK(maxErr < 1e-4 * n, "FFT %d: max error %g", n, maxErr);
        free(xr); free(xi); free(re); free(im);
        fft_plan_free(&plan);
    }
}

/* ------------------------------------------------------------------------ */

typedef struct { Detection plots[16]; int n; } PlotList;

static void collect_plot(void *user, const Detection *plot)
{
    PlotList *l = user;
    if (l->n < 16) l->plots[l->n++] = *plot;
}

static Detection det_at(int b, int r, int d, double power, double az)
{
    Detection x;
    memset(&x, 0, sizeof x);
    x.beam = b; x.rIdx = r; x.dIdx = d; x.power = power; x.az_deg = az; x.range_m = 1000.0 * r;
    return x;
}

static void test_extractor(void)
{
    Extractor e;
    PlotList l = { .n = 0 };
    extractor_init(&e, 32, 3, 1);
    /* target A: 5 updates, peak in the third, moves one range cell and wraps in Doppler */
    for (int k = 0; k < 5; k++) {
        Detection d[2];
        int n = 0;
        d[n++] = det_at(4, 100 + (k == 3), k < 3 ? 31 : 0, k == 2 ? 50.0 : 10.0, 10.0 + k);
        if (k == 1) d[n++] = det_at(10, 300, 5, 99.0, 11.0);    /* single hit: no plot */
        extractor_update(&e, d, n, 0, collect_plot, &l);
    }
    CHECK(l.n == 0, "no plot may close while the target is still detected (%d)", l.n);
    extractor_update(&e, NULL, 0, 0, collect_plot, &l);      /* first miss: still open */
    CHECK(l.n == 0, "plot closed after the first miss (maxMiss = 1)");
    extractor_update(&e, NULL, 0, 0, collect_plot, &l);      /* second miss: closes */
    CHECK(l.n == 1, "expected 1 plot, got %d", l.n);
    if (l.n == 1) {
        CHECK(l.plots[0].hits == 5, "hits %d", l.plots[0].hits);
        CHECK(fabs(l.plots[0].az_deg - 12.0) < 1e-9, "plot azimuth %g (strongest detection)", l.plots[0].az_deg);
    }
    /* flush closes an open group with enough hits */
    l.n = 0;
    for (int k = 0; k < 3; k++) {
        Detection d = det_at(0, 50, 7, 5.0, 100.0 + k);
        extractor_update(&e, &d, 1, 0, collect_plot, &l);
    }
    extractor_update(&e, NULL, 0, 1, collect_plot, &l);
    CHECK(l.n == 1, "flush: expected 1 plot, got %d", l.n);
    extractor_free(&e);
}

/* The extractor (hash grid) against the linear search of plot_extractor.m on
 * random dense detection streams: thousands of open groups, detections that
 * fit several groups (the first, i.e. oldest, one must get them), Doppler
 * wrap-around, skipped-update weights and flushes: the same plots in the
 * same order. */
typedef struct { int beam, rIdx, dIdx, hits, miss; Detection best; } RefGroup;
typedef struct { Detection *p; int n, cap; } PlotVec;

static void vec_plot(void *user, const Detection *plot)
{
    PlotVec *v = user;
    if (v->n == v->cap) {
        v->cap = v->cap ? 2 * v->cap : 256;
        v->p = realloc(v->p, sizeof(Detection) * v->cap);
        if (!v->p) abort();
    }
    v->p[v->n++] = *plot;
}

static void ref_update(RefGroup **gp, int *ng, int *cap, int nDop, int minHits, int maxMiss, int weight,
                       const Detection *dets, int n, int flush, PlotVec *out)
{
    RefGroup *g = *gp;
    const int nOld = *ng;
    char *updated = calloc((size_t)nOld + n + 1, 1);
    for (int i = 0; i < n; i++) {
        const Detection *d = &dets[i];
        int j = -1;
        for (int k = 0; k < *ng && j < 0; k++) {
            int dDop = abs(g[k].dIdx - d->dIdx);
            if (nDop - dDop < dDop) dDop = nDop - dDop;
            if (abs(g[k].beam - d->beam) <= 1 && abs(g[k].rIdx - d->rIdx) <= 2 && dDop <= 1) j = k;
        }
        if (j < 0) {
            if (*ng == *cap) { *cap = *cap ? 2 * *cap : 64; g = realloc(g, sizeof(RefGroup) * *cap); }
            j = (*ng)++;
            g[j].hits = weight;  g[j].best = *d;
        } else {
            g[j].hits += weight;
            if (d->power > g[j].best.power) g[j].best = *d;
        }
        g[j].beam = d->beam;  g[j].rIdx = d->rIdx;  g[j].dIdx = d->dIdx;  g[j].miss = 0;
        updated[j] = 1;
    }
    int kept = 0;
    for (int k = 0; k < *ng; k++) {
        if (!updated[k]) g[k].miss++;
        if (g[k].miss > maxMiss || flush) {
            if (g[k].hits >= minHits) { Detection p = g[k].best; p.hits = g[k].hits; vec_plot(out, &p); }
        } else {
            g[kept++] = g[k];
        }
    }
    *ng = kept;
    *gp = g;
    free(updated);
}

static void test_extractor_random(void)
{
    const int nDop = 32, minHits = 3, maxMiss = 2;
    Extractor e;
    extractor_init(&e, nDop, minHits, maxMiss);
    RefGroup *g = NULL;
    int ng = 0, cap = 0, maxOpen = 0;
    PlotVec a = { NULL, 0, 0 }, b = { NULL, 0, 0 };
    Detection *dets = malloc(sizeof(Detection) * 400);
    char *used = calloc(6 * 60 * 32, 1);
    srand(99);
    for (int u = 0; u < 600; u++) {
        const int n = u % 97 == 50 ? 0 : rand() % 400;          /* dense: many groups per cell neighbourhood */
        int m = 0;
        memset(used, 0, 6 * 60 * 32);
        for (int i = 0; i < n; i++) {
            const int beam = rand() % 6, r = rand() % 60, d = rand() % nDop;
            if (used[(beam * 60 + r) * 32 + d]) continue;       /* one detection per cell */
            used[(beam * 60 + r) * 32 + d] = 1;
            dets[m] = det_at(beam, r, d, rand() / (double)RAND_MAX, 0.1 * u);
            dets[m].pulseNumber = (uint32_t)u;
            m++;
        }
        const int weight = u % 13 == 7 ? 3 : 1, flush = u % 150 == 149;
        e.weight = weight;
        extractor_update(&e, dets, m, flush, vec_plot, &a);
        ref_update(&g, &ng, &cap, nDop, minHits, maxMiss, weight, dets, m, flush, &b);
        if (e.n > maxOpen) maxOpen = e.n;
        CHECK(e.n == ng, "update %d: %d open groups, the reference has %d", u, e.n, ng);
    }
    int same = a.n == b.n;
    for (int i = 0; same && i < a.n; i++)
        same = a.p[i].beam == b.p[i].beam && a.p[i].rIdx == b.p[i].rIdx && a.p[i].dIdx == b.p[i].dIdx &&
               a.p[i].hits == b.p[i].hits && a.p[i].power == b.p[i].power && a.p[i].pulseNumber == b.p[i].pulseNumber;
    CHECK(same, "extractor: %d plots, the linear search gives %d (or they differ)", a.n, b.n);
    printf("extractor: %d plots from random streams (up to %d open groups), as the linear search\n", a.n, maxOpen);
    extractor_free(&e);
    free(g); free(a.p); free(b.p); free(dets); free(used);
}

/* ------------------------------------------------------------------------ */

typedef struct {
    PlotList plots;
    int updates[N_PULSES];
    int dets[N_PULSES];
    /* display taps (processor_set_profile / processor_set_rdmap) */
    int nProfile[3], nRd;
    double dR;
    int mfPeakBin;              /* bin of the largest MF profile value (latest PRI with the target) */
    double dbfTarget, dbfElse;  /* DBF profile: mean power at the echo, elsewhere (latest PRI) */
    int dbfLo, dbfHi;           /* bins of the echo                                          */
    int rdPeakBin, rdPeakDop;   /* largest cell of the latest map outside the MTI notch     */
    int rdDetsOk;               /* the map lists only detections of its beam                */
    int beam, withTarget;
} Sink;

static void on_profile(void *user, int kind, const float *row, int nBins, double dR_m, double az, double t)
{
    Sink *s = user;
    (void)az; (void)t;
    s->nProfile[kind]++;
    s->dR = dR_m;
    if (!s->withTarget) return;
    if (kind == PROFILE_MF) {
        int best = 0;
        for (int b = 1; b < nBins; b++) if (row[b] > row[best]) best = b;
        s->mfPeakBin = best;
    } else {
        double in = 0, out = 0;
        int nin = 0, nout = 0;
        for (int b = 0; b < nBins; b++) {
            if (!(row[b] > 0)) continue;
            if (b >= s->dbfLo && b <= s->dbfHi) { in += row[b]; nin++; } else { out += row[b]; nout++; }
        }
        s->dbfTarget = nin ? in / nin : 0;
        s->dbfElse = nout ? out / nout : 0;
    }
}

static void on_rdmap(void *user, const RdMap *m)
{
    Sink *s = user;
    s->nRd++;
    if (!s->withTarget) return;
    float best = -1;
    const int z = m->nfft / 2;
    for (int d = 0; d < m->nfft; d++) {
        if (abs(d - z) <= m->notchBins) continue;
        for (int b = 0; b < m->nBins; b++)
            if (m->power[(size_t)d * m->nBins + b] > best) { best = m->power[(size_t)d * m->nBins + b]; s->rdPeakBin = b; s->rdPeakDop = d; }
    }
    s->rdDetsOk = 1;
    for (int i = 0; i < m->nDets; i++) s->rdDetsOk &= m->dets[i].beam == s->beam;
}

static void on_detections(void *user, int pulse, const Detection *d, int n)
{
    Sink *s = user;
    (void)d;
    s->updates[pulse]++;
    s->dets[pulse] += n;
}

static void on_plot(void *user, const Detection *plot)
{
    collect_plot(&((Sink *)user)->plots, plot);
}

static double gauss(void)
{
    double u1 = (rand() + 1.0) / (RAND_MAX + 2.0), u2 = rand() / (RAND_MAX + 1.0);
    return sqrt(-2 * log(u1)) * cos(2 * PI * u2);
}

/* The receive intervals of the PRI header ([0 0] for a sub-pulse that is off) and the test pulse:
 * the long one, or the short one without it. */
static void set_header_intervals(const RadarConfig *cfg, PriData *pri)
{
    uint32_t *idx[N_PULSES] = { pri->shortIdx, pri->longIdx };
    for (int i = 0; i < N_PULSES; i++) {
        const PulseConfig *pc = &cfg->pulse[i];
        idx[i][0] = pc->enable ? (uint32_t)pc->rxFirst + 1 : 0;
        idx[i][1] = pc->enable ? (uint32_t)(pc->rxFirst + pc->rxCount) : 0;
    }
}

/* A VBDR record contains one channel even with a multi-element antenna. */
static void set_pri_layout(const RadarConfig *cfg, PriData *pri, int extraSamples)
{
    pri->format = cfg->udpFormat;
    pri->nCh = cfg->udpFormat == UDP_FORMAT_VBDR ? 1 : cfg->nCh;
    pri->nSamples = cfg->nDdc + extraSamples;
    pri->ddcFs_Hz = (float)cfg->fsOut_Hz;
    pri->ddcT0_s = (float)cfg->ddcT0_s;
    set_header_intervals(cfg, pri);
}

static int test_pulse(const RadarConfig *cfg) { return cfg->pulse[PULSE_LONG].enable ? PULSE_LONG : PULSE_SHORT; }

static int16_t sat16(double v)
{
    v = floor(v + 0.5);
    return (int16_t)(v > 32767 ? 32767 : v < -32768 ? -32768 : v);
}

/* A target of the long pulse: echo = transmitted waveform (the pulse of the
 * configuration, or else from the matched filter taps; scaled to the energy
 * of the unit-norm taps), steered to one elevation beam, moving with vr. With
 * a mismatch filter the echo starts mfShift samples after the start of the
 * target cell (its range axis). Noise 16 LSB rms per component like the
 * simulator's DDC output. */
/* DDC samples appended to every record of test_end_to_end (a record longer than the configured
 * one, e.g. the DDC output of the whole PRI: only the receive windows are processed); they hold
 * large values that would change the plots if they were used */
static int g_extraSamples = 0;

static int test_end_to_end(const char *configPath, int mfDirect, double threshold_dB, Detection *plotOut, int snrNoise,
                           double amp)
{
    RadarConfig cfg;
    char err[256];
    if (radar_config_load(configPath, &cfg, err, sizeof err) != 0) {
        CHECK(0, "configuration %s: %s", configPath, err);
        return 0;
    }
    cfg.mfMethod = mfDirect ? MF_DIRECT : MF_AUTO;
    cfg.snrNoise = snrNoise;
    CHECK(cfg.nCh >= 1 && cfg.nDdc > 0 && cfg.cpiLength > 0, "configuration sizes");
    CHECK(!cfg.pulse[PULSE_SHORT].enable || !cfg.pulse[PULSE_LONG].enable ||
          cfg.pulse[PULSE_SHORT].ddcFirst < cfg.pulse[PULSE_LONG].ddcFirst, "short pulse before the long one");
    const int TP = test_pulse(&cfg);
    printf("config: %d channels, %d beams, %d DDC samples, CPI %d, nfft %d, %s PRF, %s matched filter\n",
           cfg.nCh, cfg.nBeams, cfg.nDdc, cfg.cpiLength, cfg.nfft, cfg.staggered ? "staggered" : "fixed",
           mfDirect ? "direct" : "automatic");
    for (int i = 0; i < N_PULSES; i++)
        if (cfg.pulse[i].enable) printf("  %s pulse: %s, %s filter, %d taps, %d range cells\n", i == PULSE_SHORT ? "short" : "long",
               cfg.pulse[i].waveform == WAVE_PHASE_CODE ? "phase code" : "LFM",
               cfg.pulse[i].compression == COMPRESSION_MISMATCH ? "mismatch" : "matched", cfg.pulse[i].nTaps,
               cfg.pulse[i].nRange);

    const PulseConfig *pc = &cfg.pulse[TP];
    const int beam = cfg.nBeams > 4 ? cfg.nBeams / 3 : 0;
    const int r0 = pc->nRange / 2;                      /* range cell of the target */
    const int nEcho = pc->nPulse ? pc->nPulse : pc->nTaps;
    double pulseNorm = 0.0;
    for (int m = 0; m < pc->nPulse; m++) pulseNorm += pc->pulseRe[m] * pc->pulseRe[m] + pc->pulseIm[m] * pc->pulseIm[m];
    pulseNorm = pulseNorm > 0.0 ? sqrt(pulseNorm) : 1.0;
    /* a quarter of the Doppler axis from zero (inside the unambiguous interval,
     * outside the MTI notch, for any carrier frequency), 0.3 bins off a bin centre */
    const double dv = fabs(cfg.dopFreq_Hz[1] - cfg.dopFreq_Hz[0]) * pc->lambda_m / 2;   /* Doppler bin [m/s] */
    const double vr = -(cfg.nfft / 4 + 0.3) * dv;
    /* staggered PRF: the rows are sampled every sum(PRI), so vr is folded; the echo gets vr plus whole
     * row PRFs (round(0.4 nStagger) of them, near 0.4 x the PRF) so that it lies in the passband of the
     * 3-pulse clutter filter of the whole pulse train (at a quarter of the row axis it would be at about
     * 6% of the PRF, deep in the MTI notch); the plot gives the folded vr */
    double vrEcho = vr;
    if (cfg.staggered && cfg.dopplerMethod == DOPPLER_FFT) {   /* (the NUFFT measures vr on its grid itself) */
        const double rowPrf = 1.0 / (cfg.nStagger * cfg.meanPri_s);
        vrEcho = vr - floor(0.4 * cfg.nStagger + 0.5) * rowPrf * pc->lambda_m / 2;
    }
    /* PRI of the configuration, amplitude per element (LSB). A staggered PRF: the pulses at the mean PRI
     * with the stagger positions in turn, so that every de-interleaved row is sampled every sum(PRI), as
     * its Doppler axis */
    const double pri_s = cfg.meanPri_s;
    const int nPulses = cfg.cpiLength + 60, nWith = cfg.cpiLength + 30;

    PriData pri;
    memset(&pri, 0, sizeof pri);
    set_pri_layout(&cfg, &pri, g_extraSamples);
    const int nRec = pri.nSamples;
    pri.iq = malloc(sizeof(int16_t) * 2 * (size_t)pri.nCh * nRec);
    double *steerRe = malloc(sizeof(double) * pri.nCh), *steerIm = malloc(sizeof(double) * pri.nCh);
    for (int ch = 0; ch < pri.nCh; ch++)                 /* matched to the beam weights (of the DBF elements) */
        beam_steer(&cfg, beam, ch, &steerRe[ch], &steerIm[ch]);

    Processor *proc = processor_create(&cfg, 0);
    CHECK(proc != NULL, "processor_create");
    CHECK(processor_cfar_alpha(proc) == cfg.alpha, "the CFAR threshold starts at the configuration value");
    if (!isnan(threshold_dB)) processor_set_cfar_alpha(proc, pow(10.0, threshold_dB / 10.0));
    Sink sink;
    memset(&sink, 0, sizeof sink);
    ProcessorCallbacks cb = { on_detections, on_plot, NULL, &sink, NULL, on_profile, on_rdmap, NULL };
    const int taps = !mfDirect && isnan(threshold_dB) && snrNoise == SNR_NOISE_MEDIAN;   /* (one of the runs) */
    sink.beam = beam;
    if (taps) processor_set_rdmap(proc, 1, beam, 0.0);
    srand(42);
    double tProc = 0;
    for (int k = 0; k < nPulses; k++) {
        pri.pulseNumber = 1000 + k;
        pri.scanNumber = 1;
        pri.az_deg = (float)fmod(k * cfg.rate_dps * pri_s, 360.0);
        pri.time_s = k * pri_s;
        pri.staggerIndex = (uint16_t)(cfg.staggered ? k % cfg.nStagger + 1 : 1);
        for (int ch = 0; ch < pri.nCh; ch++)            /* (the same noise with and without extra samples) */
            for (int n = 0; n < 2 * cfg.nDdc; n++) pri.iq[2 * (size_t)ch * nRec + n] = sat16(16.0 * gauss());
        for (int ch = 0; ch < pri.nCh; ch++)
            for (int n = 2 * cfg.nDdc; n < 2 * nRec; n++) pri.iq[2 * (size_t)ch * nRec + n] = (int16_t)(n % 2 ? -30000 : 30000);
        if (k < nWith) {
            const double ph = -4 * PI * vrEcho * pri.time_s / pc->lambda_m;   /* baseband phase -4*pi*R/lambda */
            const int first = pc->ddcFirst + r0 + pc->mfShift;
            for (int ch = 0; ch < pri.nCh; ch++) {
                const double cr = amp * (steerRe[ch] * cos(ph) - steerIm[ch] * sin(ph));
                const double ci = amp * (steerRe[ch] * sin(ph) + steerIm[ch] * cos(ph));
                for (int m = 0; m < nEcho; m++) {
                    /* waveform s[m]: the pulse, or conj(h[nTaps-1-m]) */
                    const double sr = pc->nPulse ? pc->pulseRe[m] / pulseNorm : pc->tapsRe[pc->nTaps - 1 - m];
                    const double si = pc->nPulse ? pc->pulseIm[m] / pulseNorm : -pc->tapsIm[pc->nTaps - 1 - m];
                    int16_t *v = pri.iq + 2 * ((size_t)ch * nRec + first + m);
                    v[0] = sat16(v[0] + cr * sr - ci * si);
                    v[1] = sat16(v[1] + cr * si + ci * sr);
                }
            }
        }
        if (taps) {
            processor_set_profile(proc, k % 2 ? PROFILE_MF : PROFILE_DBF, beam);   /* both outputs, alternating */
            sink.withTarget = k < nWith;
            const double dR = 299792458.0 / (2 * cfg.fsOut_Hz);
            sink.dbfLo = (int)floor((pc->range_m[0] + (pc->ddcFirst + r0 + pc->mfShift - pc->rxFirst) * dR) / dR);
            sink.dbfHi = sink.dbfLo + nEcho - 1;
        } else {
            processor_set_profile(proc, PROFILE_NONE, 0);
        }
        const double t0 = now_seconds();
        processor_process(proc, &pri, &cb);
        tProc += now_seconds() - t0;
    }
    processor_flush(proc, &cb);
    ProcessorTiming tm;
    processor_timing(proc, &tm);
    if (g_extraSamples && pri.format == UDP_FORMAT_VBDR) {
        CHECK(tm.rejected == (uint64_t)nPulses && tm.pris == 0 && sink.plots.n == 0,
              "oversized VBDR records: %llu of %d rejected", (unsigned long long)tm.rejected, nPulses);
        processor_destroy(proc);
        free(steerRe);
        free(steerIm);
        free(pri.iq);
        radar_config_free(&cfg);
        return 0;  /* no plot to compare */
    }
    CHECK(tm.rejected == 0 && tm.pris == (uint64_t)nPulses, "%llu PRIs rejected", (unsigned long long)tm.rejected);
    printf("per PRI [ms]: DBF %.2f, MF %.2f, MTI %.2f, Doppler %.2f, CFAR %.2f, peak interpolation %.3f, "
           "extraction %.2f, total %.2f\n", tm.dbf_ms / tm.pris, tm.mf_ms / tm.pris, tm.mti_ms / tm.pris,
           tm.doppler_ms / tm.pris, tm.cfar_ms / tm.pris, tm.interp_ms / tm.pris, tm.extract_ms / tm.pris,
           tm.total_ms / tm.pris);

    printf("end to end: %d PRIs in %.1f ms (%.2f ms per PRI), %d/%d CPI updates, %d/%d detections, %d plots\n",
           nPulses, tProc * 1e3, tProc * 1e3 / nPulses, sink.updates[0], sink.updates[1],
           sink.dets[0], sink.dets[1], sink.plots.n);
    CHECK(sink.updates[TP] == nPulses - cfg.cpiLength + 1 || cfg.updateEvery > 1,
          "CPI updates %d", sink.updates[TP]);
    CHECK(cfg.pulse[1 - TP].enable || sink.updates[1 - TP] == 0, "updates of a sub-pulse that is off");
    if (!isnan(threshold_dB)) {          /* a threshold above the target peak: nothing is detected */
        CHECK(sink.dets[0] + sink.dets[1] == 0 && sink.plots.n == 0,
              "CFAR threshold %.1f dB: %d detections, %d plots (expected none)", threshold_dB,
              sink.dets[0] + sink.dets[1], sink.plots.n);
        processor_destroy(proc);
        free(steerRe);
        free(steerIm);
        free(pri.iq);
        radar_config_free(&cfg);
        return sink.plots.n == 0;
    }
    int found = 0;
    for (int i = 0; i < sink.plots.n; i++) {
        const Detection *p = &sink.plots.plots[i];
        printf("  plot: %s, range %.1f m (cell %d), vr %.2f m/s, beam %d, el %.2f deg, SNR %.1f dB, hits %d\n",
               p->pulse == PULSE_LONG ? "long" : "short", p->range_m, p->rIdx, p->vr_mps, p->beam,
               p->el_deg, p->snr_dB, p->hits);
        if (p->pulse == TP && abs(p->rIdx - r0) <= 1 && fabs(p->vr_mps - vr) < 0.75 * dv &&
            abs(p->beam - beam) <= 1) {
            found++;
            *plotOut = *p;
        }
    }
    CHECK(found == 1, "expected the target as one test-pulse plot at cell %d, %.1f m/s, beam %d", r0, vr, beam);
    if (taps) {                          /* the display taps of the target's beam */
        const int tb = (int)floor(pc->range_m[r0] / sink.dR);
        const int dExp = (int)lround(cfg.nfft / 2 - vr / dv);   /* Doppler bin of vr (after fftshift) */
        printf("taps: %d DBF and %d MF profiles, %d range-Doppler maps; MF peak in bin %d (target %d), DBF echo "
               "%.1f dB above the rest, map peak at bin %d / Doppler %d (target %d / %d)\n", sink.nProfile[PROFILE_DBF],
               sink.nProfile[PROFILE_MF], sink.nRd, sink.mfPeakBin, tb, 10 * log10(sink.dbfTarget / sink.dbfElse),
               sink.rdPeakBin, sink.rdPeakDop, tb, dExp);
        CHECK(sink.nProfile[PROFILE_DBF] == (nPulses + 1) / 2 && sink.nProfile[PROFILE_MF] == nPulses / 2,
              "a profile every PRI (%d DBF, %d MF)", sink.nProfile[PROFILE_DBF], sink.nProfile[PROFILE_MF]);
        /* one PRI: the echo is spread over the pulse (about 1 dB above the noise per sample after the DBF with
         * 48 elements); after the pulse compression it stands out (with one element its SNR in one PRI is
         * too low for a check, also with a few DBF elements (cfg.rx.nChannelsUsedDbf): the range-Doppler
         * map below integrates the CPI) */
        if (cfg.nChUsed > 8) {
            CHECK(abs(sink.mfPeakBin - tb) <= 1, "MF profile peak at bin %d, target %d", sink.mfPeakBin, tb);
            CHECK(sink.dbfTarget > 1.15 * sink.dbfElse, "DBF profile: echo %.1f, elsewhere %.1f", sink.dbfTarget, sink.dbfElse);
        }
        CHECK(sink.nRd >= nWith - cfg.cpiLength && abs(sink.rdPeakBin - tb) <= 1 && abs(sink.rdPeakDop - dExp) <= 1 &&
              sink.rdDetsOk, "range-Doppler map: %d maps, peak bin %d / %d, Doppler %d / %d", sink.nRd,
              sink.rdPeakBin, tb, sink.rdPeakDop, dExp);
    }
    CHECK(sink.plots.n == 1, "expected exactly one plot, got %d", sink.plots.n);

    processor_destroy(proc);
    free(steerRe);
    free(steerIm);
    free(pri.iq);
    radar_config_free(&cfg);
    return found == 1;
}

/* cfg.mti.maxRange_m: the clutter filter only up to a range. Two stationary echoes (zero
 * Doppler) of the long pulse, one before and one beyond the limit, in noise: the first is
 * cancelled by the MTI, the second stays at zero Doppler; the noise floor away from zero
 * Doppler is the same on both sides of the limit (the noise gain of the unfiltered cells). */
static void on_rdmap_keep(void *user, const RdMap *m)
{
    RdMap *dst = user;
    free((void *)dst->power);
    float *pw = malloc(sizeof(float) * (size_t)m->nfft * m->nBins);
    memcpy(pw, m->power, sizeof(float) * (size_t)m->nfft * m->nBins);
    *dst = *m;
    dst->power = pw;
    dst->dets = NULL;
}

static void test_mti_range(const char *configPath)
{
    RadarConfig cfg;
    char err[256];
    if (radar_config_load(configPath, &cfg, err, sizeof err) != 0) { CHECK(0, "configuration: %s", err); return; }
    if (cfg.staggered) { printf("MTI range limit: fixed PRF only, skipped\n"); radar_config_free(&cfg); return; }
    PulseConfig *pc = &cfg.pulse[test_pulse(&cfg)];
    const int r1 = pc->nRange / 4, r2 = 3 * pc->nRange / 4;
    cfg.mtiMaxRange_m = pc->range_m[pc->nRange / 2];
    for (int p = 0; p < N_PULSES; p++) {
        cfg.pulse[p].mtiCells = 0;
        for (int k = 0; k < cfg.pulse[p].nRange; k++) if (cfg.pulse[p].range_m[k] <= cfg.mtiMaxRange_m) cfg.pulse[p].mtiCells = k + 1;
    }
    for (int d = 0; d < cfg.nfft; d++) cfg.noiseGainBypass[d] = 1.0f;   /* fixed PRF: unit-energy window, no filter */
    const int beam = cfg.nBeams > 4 ? cfg.nBeams / 3 : 0;
    const int nEcho = pc->nPulse ? pc->nPulse : pc->nTaps;
    double pulseNorm = 0.0;
    for (int m = 0; m < pc->nPulse; m++) pulseNorm += pc->pulseRe[m] * pc->pulseRe[m] + pc->pulseIm[m] * pc->pulseIm[m];
    pulseNorm = pulseNorm > 0.0 ? sqrt(pulseNorm) : 1.0;
    PriData pri;
    memset(&pri, 0, sizeof pri);
    set_pri_layout(&cfg, &pri, 0);
    pri.iq = malloc(sizeof(int16_t) * 2 * (size_t)pri.nCh * cfg.nDdc);
    Processor *proc = processor_create(&cfg, 0);
    RdMap map;
    memset(&map, 0, sizeof map);
    ProcessorCallbacks cb;
    memset(&cb, 0, sizeof cb);
    cb.user = &map;
    cb.rdmap = on_rdmap_keep;
    processor_set_rdmap(proc, 1, beam, 0.0);
    srand(7);
    for (int k = 0; k < cfg.cpiLength + 5; k++) {
        pri.pulseNumber = 1 + k;
        pri.scanNumber = 1;
        pri.az_deg = 0.0f;                                /* no scan modulation: a stationary echo */
        pri.time_s = k * 1e-3;
        pri.staggerIndex = 1;
        for (size_t i = 0; i < 2 * (size_t)pri.nCh * cfg.nDdc; i++) pri.iq[i] = sat16(16.0 * gauss());
        for (int e = 0; e < 2; e++) {
            const int first = pc->ddcFirst + (e ? r2 : r1) + pc->mfShift;
            for (int ch = 0; ch < pri.nCh; ch++) {
                double sr0, si0;
                beam_steer(&cfg, beam, ch, &sr0, &si0);
                for (int m = 0; m < nEcho; m++) {
                    const double sr = pc->nPulse ? pc->pulseRe[m] / pulseNorm : pc->tapsRe[pc->nTaps - 1 - m];
                    const double si = pc->nPulse ? pc->pulseIm[m] / pulseNorm : -pc->tapsIm[pc->nTaps - 1 - m];
                    int16_t *v = pri.iq + 2 * ((size_t)ch * cfg.nDdc + first + m);
                    v[0] = sat16(v[0] + 200.0 * (sr0 * sr - si0 * si));
                    v[1] = sat16(v[1] + 200.0 * (sr0 * si + si0 * sr));
                }
            }
        }
        processor_process(proc, &pri, &cb);
    }
    CHECK(map.power != NULL, "MTI range limit: no range-Doppler map");
    if (map.power) {
        const int z = map.nfft / 2;
        const int b1 = (int)floor(pc->range_m[r1] / map.dR_m), b2 = (int)floor(pc->range_m[r2] / map.dR_m);
        /* Compare up to 100 real cells on each side. The TVR short-only
         * profile is just 91 cells, so fixed bin offsets can go below zero
         * or include empty parts of the display. */
        const int guard = pc->nRange >= 240 ? 20 : 1;
        double n1 = 0, n2 = 0;
        int c1 = 0, c2 = 0;
        for (int r = 0; r < pc->nRange; r++) {
            const int delta = r - pc->nRange / 2;
            if (abs(delta) < guard || abs(delta) >= guard + 100) continue;
            const int b = (int)floor(pc->range_m[r] / map.dR_m);
            if (b < 0 || b >= map.nBins) continue;
            for (int d = 0; d < map.nfft; d++) {
                if (abs(d - z) <= map.notchBins + 4) continue;
                if (delta < 0) { n1 += map.power[(size_t)d * map.nBins + b]; c1++; }
                else           { n2 += map.power[(size_t)d * map.nBins + b]; c2++; }
            }
        }
        CHECK(c1 > 0 && c2 > 0, "MTI range limit: no noise cells to compare");
        n1 /= c1 ? c1 : 1;  n2 /= c2 ? c2 : 1;
        const double p1 = map.power[(size_t)z * map.nBins + b1], p2 = map.power[(size_t)z * map.nBins + b2];
        printf("MTI up to %.1f km: stationary echo before it %.1f dB, beyond it %.1f dB over the noise; noise floor "
               "beyond / before %.2f dB\n", cfg.mtiMaxRange_m / 1e3, 10 * log10(p1 / n1), 10 * log10(p2 / n2),
               10 * log10(n2 / n1));
        CHECK(10 * log10(p2 / n2) > 30 && 10 * log10(p1 / n1) < 10, "MTI range limit: echo before %.1f dB, beyond %.1f dB",
              10 * log10(p1 / n1), 10 * log10(p2 / n2));
        CHECK(fabs(10 * log10(n2 / n1)) < 0.5, "MTI range limit: noise floor differs by %.2f dB", 10 * log10(n2 / n1));
        free((void *)map.power);
    }
    processor_destroy(proc);
    free(pri.iq);
    radar_config_free(&cfg);
}

/* False alarm probability of the CFAR threshold (the inverse of cfar_alpha.m):
 * CA, GO, SO and OS against their single-look closed forms (as test_cfar.m),
 * and the threshold of the configuration. */
static void test_cfar_pfa(const char *configPath)
{
    RadarConfig c;
    memset(&c, 0, sizeof c);
    c.nLooks = 1.0;
    /* CA, one look: closed form (1 + alpha/N)^-N */
    for (int n = 8; n <= 300; n *= 3) {
        const double alpha = n * (pow(1e-6, -1.0 / n) - 1.0);
        c.nTrain = n;
        const double pfa = cfar_pfa(&c, alpha);
        CHECK(fabs(pfa / 1e-6 - 1.0) < 1e-9, "cfar_pfa one look, N = %d: %.6e (expected 1e-6)", n, pfa);
    }
    c.nTrain = 100;  c.nLooks = 1.5;
    CHECK(fabs(cfar_pfa(&c, 0.0) - 1.0) < 1e-12, "cfar_pfa(alpha = 0) = 1");
    c.nLooks = 0.0;
    CHECK(isnan(cfar_pfa(&c, 10.0)), "cfar_pfa without nLooks is NaN");
    /* GO, SO (Gandhi and Kassam) and OS (Rohling), one look, N = 32, halves of 16, k = 24, alpha = 10 */
    {
        const int N = 32, n = 16, k = 24;
        const double T = 10.0;
        double s = 0.0, os = 1.0, binom = 1.0;           /* binom = C(n+j-1, j) */
        for (int j = 0; j < n; j++) {
            if (j > 0) binom *= (double)(n + j - 1) / j;
            s += binom * pow(2.0 + T / n, -(n + j));
        }
        for (int i = 0; i < k; i++) os *= (double)(N - i) / (N - i + T);
        const double ref[3] = { 2.0 * pow(1.0 + T / n, -n) - 2.0 * s, 2.0 * s, os };
        const int types[3] = { CFAR_GO, CFAR_SO, CFAR_OS };
        c.nTrain = N;  c.cfarNHalf = n;  c.cfarOsK = k;  c.nLooks = 1.0;
        for (int t = 0; t < 3; t++) {
            c.cfarType = types[t];
            const double pfa = cfar_pfa(&c, T);
            printf("CFAR %s, one look, alpha 10: Pfa %.6e (closed form %.6e)\n", cfar_type_name(types[t]), pfa, ref[t]);
            CHECK(fabs(pfa / ref[t] - 1.0) < 1e-6, "cfar_pfa %s: %.6e (closed form %.6e)", cfar_type_name(types[t]), pfa,
                  ref[t]);
        }
    }
    /* the configuration: alpha was designed for cfg.cfar.pfa = 1e-8 with nLooks looks */
    RadarConfig cfg;
    char err[256];
    if (radar_config_load(configPath, &cfg, err, sizeof err) != 0) return;
    if (cfg.nLooks > 0) {
        const double pfa = cfar_pfa(&cfg, cfg.alpha);
        printf("CFAR %s: alpha %.3f (%.2f dB), %d training cells, %.2f looks -> Pfa %.3e\n", cfar_type_name(cfg.cfarType),
               cfg.alpha, 10 * log10(cfg.alpha), cfg.nTrain, cfg.nLooks, pfa);
        CHECK(fabs(pfa / 1e-8 - 1.0) < 1e-3, "Pfa of the configured threshold %.4e (expected 1e-8)", pfa);
        CHECK(cfar_pfa(&cfg, cfg.alpha * 2.0) < pfa, "a higher threshold has a lower Pfa");
        if (cfg.alphaMin > 0.0) {                      /* lowest threshold: cfg.cfar.maxPfa = 1e-4 */
            const double pmax = cfar_pfa(&cfg, cfg.alphaMin);
            CHECK(fabs(pmax / 1e-4 - 1.0) < 1e-3 && cfg.alphaMin < cfg.alpha,
                  "Pfa of the lowest threshold %.4e (expected 1e-4)", pmax);
        }
    } else {
        printf("configuration without nLooks: Pfa check skipped\n");
    }
    radar_config_free(&cfg);
}

/* Raw video of the PPI (video.c): the mean of I^2 + Q^2 over the channels, the
 * short-pulse samples up to the first long-pulse range cell, then the
 * long-pulse samples, in range bins of c / (2 fsOut). */
static void test_video(const char *configPath)
{
    RadarConfig cfg;
    char err[256];
    if (radar_config_load(configPath, &cfg, err, sizeof err) != 0) return;
    VideoLayout v;
    CHECK(video_layout_init(&v, &cfg, cfg.maxRange_m) == 0, "video layout");
    const PulseConfig *ps = &cfg.pulse[PULSE_SHORT], *pl = &cfg.pulse[PULSE_LONG];
    if (!ps->enable || !pl->enable) {                   /* one sub-pulse: its samples only, no handover */
        const PulseConfig *on = ps->enable ? ps : pl;
        CHECK(v.nSamples > 0 && v.nSamples <= on->rxCount, "video of one sub-pulse: %d samples", v.nSamples);
        printf("video: %d samples of the %s pulse only\n", v.nSamples, ps->enable ? "short" : "long");
        video_layout_free(&v);
        radar_config_free(&cfg);
        return;
    }
    PriData pri;
    memset(&pri, 0, sizeof pri);
    pri.nCh = cfg.nCh;
    pri.nSamples = cfg.nDdc;
    pri.iq = calloc((size_t)2 * cfg.nCh * cfg.nDdc, sizeof(int16_t));
    float *row = calloc((size_t)v.nBins, sizeof(float));
    const int kS = 5, kL = 10;
    int kBeyond = -1;                                   /* a short-pulse sample beyond the handover */
    for (int k = ps->rxCount - 1; k >= 0; k--)
        if (ps->range_m[0] + k * v.dR_m >= pl->range_m[0]) kBeyond = k;
    for (int ch = 0; ch < cfg.nCh; ch++) {
        int16_t *x = pri.iq + 2 * (size_t)ch * cfg.nDdc;
        x[2 * (ps->rxFirst + kS)] = (int16_t)(ch % 2 ? 2 : 4);              /* mean 10 */
        x[2 * (pl->rxFirst + kL)] = 4;  x[2 * (pl->rxFirst + kL) + 1] = 3;  /* 25 */
        if (kBeyond >= 0) x[2 * (ps->rxFirst + kBeyond)] = 100;
    }
    video_row(&v, &pri, row);
    const int bS = (int)floor((ps->range_m[0] + kS * v.dR_m) / v.dR_m), bL = (int)floor((pl->range_m[0] + kL * v.dR_m) / v.dR_m);
    double rest = 0;
    for (int b = 0; b < v.nBins; b++) if (b != bS && b != bL) rest += row[b];
    double expS = 0;                                    /* the mean over the DBF elements */
    for (int k = 0; k < cfg.nChUsed; k++) expS += ((cfg.chDbf ? cfg.chDbf[k] : k) % 2 ? 4.0 : 16.0) / cfg.nChUsed;
    CHECK(fabs(row[bS] - expS) < 1e-4 && fabs(row[bL] - 25.0) < 1e-4 && rest == 0.0,
          "video: short %.3f (expected %.1f), long %.3f (25), elsewhere %.3f (0: no short-pulse sample beyond "
          "the handover)", row[bS], expS, row[bL], rest);
    printf("video: %d samples (short up to %.2f km, long from %.2f km) in %d bins of %.1f m\n", v.nSamples,
           pl->range_m[0] / 1e3, pl->range_m[0] / 1e3, v.nBins, v.dR_m);
    free(row);
    free(pri.iq);
    video_layout_free(&v);
    radar_config_free(&cfg);
}

/* Scan-to-scan PRF (cfg.prf.mode = 'scan2scan'): a target in a scan with PRF 1 and in the next
 * scan with PRF 2 (stagger index of the header 1, then 2). The processor switches the slow-time
 * settings once (CPI length, FFT, Doppler axis of PRF 2) and finds the target in both scans with
 * its radial velocity on the Doppler axis of each PRF. */
static void test_scan2scan(const char *configPath)
{
    RadarConfig cfg;
    char err[256];
    if (radar_config_load(configPath, &cfg, err, sizeof err) != 0) {
        CHECK(0, "configuration %s: %s", configPath, err);
        return;
    }
    if (!cfg.scan2scan || cfg.nPrf < 2) {
        radar_config_free(&cfg);
        return;
    }
    CHECK(cfg.prfIndex == 0 && cfg.cpiLength == cfg.prf[0].cpiLength, "scan-to-scan PRF: PRF 1 in use at the start");
    const int TP = test_pulse(&cfg);
    const PulseConfig *pc = &cfg.pulse[TP];
    const int beam = cfg.nBeams > 4 ? cfg.nBeams / 3 : 0, r0 = pc->nRange / 2;
    double pulseNorm = 0.0;
    for (int m = 0; m < pc->nPulse; m++) pulseNorm += pc->pulseRe[m] * pc->pulseRe[m] + pc->pulseIm[m] * pc->pulseIm[m];
    pulseNorm = pulseNorm > 0.0 ? sqrt(pulseNorm) : 1.0;
    const double vr = -60.0;                             /* inside +-PRF/4 of every PRF, outside the notch */
    PriData pri;
    memset(&pri, 0, sizeof pri);
    pri.nCh = cfg.nCh;
    pri.nSamples = cfg.nDdc;
    pri.ddcFs_Hz = (float)cfg.fsOut_Hz;
    set_header_intervals(&cfg, &pri);
    pri.iq = malloc(sizeof(int16_t) * 2 * (size_t)cfg.nCh * cfg.nDdc);
    Processor *proc = processor_create(&cfg, 0);
    Sink sink;
    memset(&sink, 0, sizeof sink);
    ProcessorCallbacks cb = { on_detections, on_plot, NULL, &sink, NULL, NULL, NULL, NULL };
    srand(7);
    double t = 0;
    uint32_t pulse = 1;
    int plotsAfter[2] = { 0, 0 };
    double tScan2 = 0;                                  /* start of the second scan */
    for (int scan = 0; scan < 2; scan++) {
        const double pri_s = cfg.prf[scan].pri_s;
        if (scan == 1) tScan2 = t;
        const int nPulses = cfg.prf[scan].cpiLength + 60, nWith = cfg.prf[scan].cpiLength + 30;
        for (int k = 0; k < nPulses; k++, pulse++) {
            pri.pulseNumber = pulse;
            pri.scanNumber = (uint32_t)scan + 1;
            pri.az_deg = (float)fmod(t * cfg.rate_dps, 360.0);
            pri.time_s = t;
            pri.staggerIndex = (uint16_t)(scan + 1);
            for (size_t i = 0; i < 2 * (size_t)cfg.nCh * cfg.nDdc; i++) pri.iq[i] = sat16(16.0 * gauss());
            if (k < nWith) {
                const double ph = -4 * PI * vr * t / pc->lambda_m;
                const int first = pc->ddcFirst + r0 + pc->mfShift;
                for (int ch = 0; ch < cfg.nCh; ch++) {
                    double sr0, si0;
                    beam_steer(&cfg, beam, ch, &sr0, &si0);
                    const double cr = 30.0 * (sr0 * cos(ph) - si0 * sin(ph)), ci = 30.0 * (sr0 * sin(ph) + si0 * cos(ph));
                    for (int m = 0; m < (pc->nPulse ? pc->nPulse : pc->nTaps); m++) {
                        const double sr = pc->nPulse ? pc->pulseRe[m] / pulseNorm : pc->tapsRe[pc->nTaps - 1 - m];
                        const double si = pc->nPulse ? pc->pulseIm[m] / pulseNorm : -pc->tapsIm[pc->nTaps - 1 - m];
                        int16_t *v = pri.iq + 2 * ((size_t)ch * cfg.nDdc + first + m);
                        v[0] = sat16(v[0] + cr * sr - ci * si);
                        v[1] = sat16(v[1] + cr * si + ci * sr);
                    }
                }
            }
            processor_process(proc, &pri, &cb);
            t += pri_s;
        }
        if (scan == 0) {
            CHECK(cfg.prfIndex == 0, "scan-to-scan PRF: still PRF 1 in the first scan");
        } else {
            processor_flush(proc, &cb);
            CHECK(cfg.prfIndex == 1 && cfg.cpiLength == cfg.prf[1].cpiLength && cfg.nfft == cfg.prf[1].nfft &&
                  cfg.dopFreq_Hz[1] == cfg.prf[1].dopFreq_Hz[1], "scan-to-scan PRF: the settings of PRF 2 in the second scan");
        }
        plotsAfter[scan] = sink.plots.n;
    }
    ProcessorTiming tm;
    processor_timing(proc, &tm);
    CHECK(tm.prfSwitches == 1, "scan-to-scan PRF: %llu PRF changes (expected 1)", (unsigned long long)tm.prfSwitches);
    int found[2] = { 0, 0 };
    for (int i = 0; i < sink.plots.n; i++) {
        const Detection *d = &sink.plots.plots[i];
        const int sc = d->time_s < tScan2 ? 0 : 1;   /* (the plots of scan 1 close at the PRF change) */
        if (d->pulse == TP && abs(d->rIdx - r0) <= 1 && fabs(d->vr_mps - vr) < 2 * fabs(cfg.prf[sc].dopFreq_Hz[1] - cfg.prf[sc].dopFreq_Hz[0]) * pc->lambda_m / 2)
            found[sc] = 1;
    }
    CHECK(found[0] && found[1], "scan-to-scan PRF: the target in the scan of PRF 1 (%d) and of PRF 2 (%d)", found[0], found[1]);
    printf("scan-to-scan PRF: %d PRFs, %d plots, PRF changes %llu\n", cfg.nPrf, sink.plots.n,
           (unsigned long long)tm.prfSwitches);
    (void)plotsAfter;
    processor_destroy(proc);
    free(pri.iq);
    radar_config_free(&cfg);
}

/* Sidelobe canceller (configuration with cfg.slc.enable): a noise jammer from one direction on every
 * element (about 36 dB above the noise of an element) in every PRI. For each algorithm (QRD-SMI,
 * QRD-RLS, NLMS) the SLC output of every beam, outside the training samples, is at least 10 dB below
 * the pulse compression output and within 3 dB of the noise alone (the jammer cancelled); without the jammer the
 * SLC adds less than 1 dB of noise. */
typedef struct { const RadarConfig *cfg; int pulse, stage; double pMf, pSlc; long nMf, nSlc; } SlcSink;

static void slc_block(void *user, const BlockOutput *o)
{
    SlcSink *k = user;
    if (o->pulse != k->pulse) return;
    const PulseConfig *pc = &k->cfg->pulse[o->pulse];
    if (o->kind == LOG_DBF) {
        CHECK(k->stage == 0 && o->nSamples == pc->ddcCount, "DBF must return compression input first");
        k->stage = 1;
        return;
    }
    CHECK((k->stage == 1 && o->kind == LOG_MF) || (k->stage == 2 && o->kind == LOG_SLC),
          "expected pulse compression then SLC after DBF");
    k->stage = o->kind == LOG_MF ? 2 : 0;
    CHECK(o->nSamples == 0 && o->nRange == pc->nRange, "MF and SLC both log compressed range cells");
    double sum = 0;
    long cnt = 0;
    for (int b = 0; b < o->nBeams; b++)
        for (int j = 0; j < o->nRange; j++) {
            const int t = pc->rxFirst + j;
            if (t >= pc->slcTrainFirst && t < pc->slcTrainFirst + pc->slcTrainCount) continue;
            const double re = o->re[(size_t)b * o->nRange + j], im = o->im[(size_t)b * o->nRange + j];
            sum += re * re + im * im;
            cnt++;
        }
    if (o->kind == LOG_MF) { k->pMf = sum; k->nMf = cnt; }
    else { k->pSlc = sum; k->nSlc = cnt; }
}

static void test_slc(const char *configPath)
{
    RadarConfig cfg;
    char err[256];
    if (radar_config_load(configPath, &cfg, err, sizeof err) != 0) return;
    if (!cfg.slcEnabled) {
        radar_config_free(&cfg);
        return;
    }
    static const char *names[3] = { "QRD-SMI", "QRD-RLS", "NLMS" };
    const int pulse = cfg.pulse[PULSE_LONG].enable ? PULSE_LONG : PULSE_SHORT;
    /* A short pulse can have fewer compressed cells than trainCells. Keep
     * half the profile for an independent measurement in that case. */
    PulseConfig *pc = &cfg.pulse[pulse];
    if (pc->slcTrainCount == pc->nRange) {
        pc->slcTrainCount = pc->nRange / 2;
        pc->slcTrainFirst = pc->rxFirst + pc->nRange - pc->slcTrainCount;
    }
    PriData pri;
    memset(&pri, 0, sizeof pri);
    pri.nCh = cfg.nCh;
    pri.nSamples = cfg.nDdc;
    pri.ddcFs_Hz = (float)cfg.fsOut_Hz;
    set_header_intervals(&cfg, &pri);
    pri.iq = malloc(sizeof(int16_t) * 2 * (size_t)cfg.nCh * cfg.nDdc);
    const double phi = 2.0;                                 /* jammer phase step between the elements */
    for (int m = 0; m < 3; m++) {
        double noiseMf = 0, noiseSlc = 0;
        for (int jam = 0; jam < 2; jam++) {
            cfg.slcMethod = m;
            cfg.slcWeightMemory = 1;                        /* the weights of every PRI (the algorithm alone) */
            Processor *proc = processor_create(&cfg, 1);
            processor_set_log(proc, LOG_DBF | LOG_MF | LOG_SLC);
            SlcSink sink = { &cfg, pulse, 0, 0, 0, 0, 0 };
            ProcessorCallbacks cb;
            memset(&cb, 0, sizeof cb);
            cb.user = &sink;
            cb.block = slc_block;
            for (int k = 0; k < 12; k++) {                  /* NLMS, RLS: weights carried over the PRIs */
                pri.pulseNumber = (uint32_t)k + 1;
                pri.time_s = k * 1e-3;
                pri.staggerIndex = 1;
                for (int n = 0; n < cfg.nDdc; n++) {
                    const double jr = jam ? 1000.0 * gauss() / sqrt(2.0) : 0, ji = jam ? 1000.0 * gauss() / sqrt(2.0) : 0;
                    for (int ch = 0; ch < cfg.nCh; ch++) {
                        const double c = cos(phi * ch), sn = sin(phi * ch);
                        int16_t *v = pri.iq + 2 * ((size_t)ch * cfg.nDdc + n);
                        v[0] = sat16(jr * c - ji * sn + 16.0 * gauss());
                        v[1] = sat16(jr * sn + ji * c + 16.0 * gauss());
                    }
                }
                sink.nMf = sink.nSlc = 0;
                processor_process(proc, &pri, &cb);
                CHECK(sink.stage == 0 && sink.nMf == sink.nSlc && sink.nMf > 0, "missing or incomplete MF / SLC output");
            }
            processor_destroy(proc);
            const double mf = sink.pMf / (sink.nMf ? sink.nMf : 1), slc = sink.pSlc / (sink.nSlc ? sink.nSlc : 1);
            if (!jam) {
                noiseMf = mf;
                noiseSlc = slc;
                CHECK(slc < 1.26 * mf, "%s without jammer: SLC output %.1f dB above the MF output (limit 1 dB)",
                      names[m], 10 * log10(slc / mf));
            } else {
                CHECK(slc < 0.1 * mf && slc < 2.0 * noiseMf,
                      "%s: jammer %.1f dB above the noise at the MF output, SLC output %.1f dB above it (limits: "
                      "10 dB below the MF output, 3 dB above the noise)", names[m], 10 * log10(mf / noiseMf),
                      10 * log10(slc / noiseMf));
                printf("SLC %s: MF output %.1f dB, SLC output %.1f dB above the noise (no jammer: %.2f dB)\n", names[m],
                       10 * log10(mf / noiseMf), 10 * log10(slc / noiseMf), 10 * log10(noiseSlc / noiseMf));
            }
        }
    }
    free(pri.iq);
    radar_config_free(&cfg);
}

int main(int argc, char **argv)
{
    test_fft();
    test_extractor();
    test_extractor_random();
    if (argc > 1) {
        /* fast convolution (where cheaper) and direct matched filter: same plot */
        Detection a, b;
        const double amp = 30.0;
        if (test_end_to_end(argv[1], 0, NAN, &a, SNR_NOISE_MEDIAN, amp) &&
            test_end_to_end(argv[1], 1, NAN, &b, SNR_NOISE_MEDIAN, amp)) {
            CHECK(a.rIdx == b.rIdx && a.dIdx == b.dIdx && a.beam == b.beam && a.hits == b.hits,
                  "fast and direct matched filter give different plots");
            CHECK(fabs(a.snr_dB - b.snr_dB) < 0.01 && fabs(a.power / b.power - 1) < 1e-4,
                  "fast and direct matched filter: SNR %.4f / %.4f dB, power ratio %.6f",
                  a.snr_dB, b.snr_dB, a.power / b.power);
        }
        /* records longer than the configuration (DDC output of the whole PRI, junk after the last
         * receive window): the same plot for RDDC, rejected for fixed-length VBDR */
        {
            Detection e;
            g_extraSamples = 500;
            if (test_end_to_end(argv[1], 0, NAN, &e, SNR_NOISE_MEDIAN, amp))
                CHECK(e.rIdx == a.rIdx && e.dIdx == a.dIdx && e.beam == a.beam && e.hits == a.hits && e.power == a.power,
                      "a record with 500 more DDC samples changes the plot");
            g_extraSamples = 0;
        }
        /* the same target with the CFAR threshold raised far above its peak (run-time change) */
        test_end_to_end(argv[1], 0, 45.0, &a, SNR_NOISE_MEDIAN, amp);
        /* the SNR with the CFAR noise of the cell instead of the median of the map:
         * the same plot, a target alone in noise has nearly the same SNR */
        Detection c;
        double tol = 1.5, snrAmp = amp;
        RadarConfig cc;
        char e2[256];
        if (radar_config_load(argv[1], &cc, e2, sizeof e2) == 0) {
            const int p = test_pulse(&cc);
            if (cc.pulse[p].waveform == WAVE_PHASE_CODE) {
                tol = 2.5;
                /* With array gain the TVR 13-chip pulse puts the strong target's
                 * sidelobes above the local noise. Use a 6 dB weaker target
                 * just for comparing the two noise estimates. */
                if (p == PULSE_SHORT && cc.nChUsed > 8) snrAmp *= 0.5;
            }
            radar_config_free(&cc);
        }
        if (test_end_to_end(argv[1], 0, NAN, &c, SNR_NOISE_CFAR, snrAmp) &&
            test_end_to_end(argv[1], 0, NAN, &a, SNR_NOISE_MEDIAN, snrAmp)) {
            CHECK(a.rIdx == c.rIdx && a.dIdx == c.dIdx && a.beam == c.beam && a.hits == c.hits && a.power == c.power,
                  "the SNR noise changes the plot");
            CHECK(fabs(a.snr_dB - c.snr_dB) < tol, "SNR with the median %.2f dB, with the CFAR noise %.2f dB (limit %.1f dB)",
                  a.snr_dB, c.snr_dB, tol);
            printf("SNR of the target: %.2f dB with the median of the map, %.2f dB with the CFAR noise\n",
                   a.snr_dB, c.snr_dB);
        }
        test_cfar_pfa(argv[1]);
        test_video(argv[1]);
        test_mti_range(argv[1]);
        test_scan2scan(argv[1]);
        test_slc(argv[1]);
    } else {
        printf("no configuration file given: end-to-end test skipped\n");
    }
    if (failures) printf("%d FAILURE(S)\n", failures);
    else printf("all core tests passed\n");
    return failures ? 1 : 0;
}
