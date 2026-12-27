/*
 * config.c - loads the receiver configuration written by export_receiver_config.m.
 *
 * File: 8 bytes "RADRXCFG", uint32 version, uint32 number of records; every
 * record: char name[32], uint32 type (0 real, 1 complex), uint32 rows,
 * uint32 cols, rows*cols doubles (complex: re, im pairs), column-major.
 */
#include "radar_rx.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    char     name[33];
    uint32_t isComplex, rows, cols;
    double  *data;          /* rows*cols values (complex: 2*rows*cols) */
} Record;

typedef struct {
    Record *rec;
    int     n;
    char   *err;
    size_t  errLen;
    int     failed;
} RecordSet;

static void set_error(RecordSet *rs, const char *fmt, ...)
{
    if (rs->failed) return;                       /* keep the first error */
    rs->failed = 1;
    va_list ap;
    va_start(ap, fmt);
    if (rs->err && rs->errLen) vsnprintf(rs->err, rs->errLen, fmt, ap);
    va_end(ap);
}

static const Record *find(RecordSet *rs, const char *name)
{
    for (int i = 0; i < rs->n; i++)
        if (strcmp(rs->rec[i].name, name) == 0) return &rs->rec[i];
    set_error(rs, "configuration value '%s' is missing", name);
    return NULL;
}

/* The record, or NULL without an error (optional values). */
static const Record *find_optional(const RecordSet *rs, const char *name)
{
    for (int i = 0; i < rs->n; i++)
        if (strcmp(rs->rec[i].name, name) == 0) return &rs->rec[i];
    return NULL;
}

static double get_scalar(RecordSet *rs, const char *name)
{
    const Record *r = find(rs, name);
    return (r && r->rows * r->cols >= 1) ? r->data[0] : 0.0;
}

static int get_int(RecordSet *rs, const char *name)
{
    return (int)lround(get_scalar(rs, name));
}

/* Older files have no limit. The optional folder is a row of UTF-8 bytes. */
static void get_udp_dump(RecordSet *rs, RadarConfig *cfg)
{
    const Record *r = find_optional(rs, "udpDumpMaxPris");
    cfg->udpDumpMaxPris = -1;
    if (r) {
        if (r->isComplex || r->rows != 1 || r->cols != 1 ||
            !(r->data[0] >= -1 && r->data[0] <= INT32_MAX && r->data[0] == floor(r->data[0]))) {
            set_error(rs, "udpDumpMaxPris must be one integer from -1 to 2147483647");
            return;
        }
        cfg->udpDumpMaxPris = (int)r->data[0];
        if (cfg->udpDumpMaxPris == 0) return;
    }
    r = find_optional(rs, "udpDumpFolder");
    if (!r) return;
    if (r->isComplex || r->rows != 1 || !r->cols || r->cols >= sizeof cfg->udpDumpFolder) {
        set_error(rs, "invalid udpDumpFolder size or type in the configuration");
        return;
    }
    for (uint32_t i = 0; i < r->cols; i++) {
        const double b = r->data[i];
        if (!(b >= 32 && b <= 255 && b != 127 && b == floor(b))) {
            set_error(rs, "invalid byte in udpDumpFolder at offset %u", i);
            return;
        }
        cfg->udpDumpFolder[i] = (char)(unsigned char)b;
    }
    cfg->udpDumpFolder[r->cols] = '\0';
    if (strspn(cfg->udpDumpFolder, " ") == r->cols)
        set_error(rs, "blank udpDumpFolder in the configuration");
}

/* Real vector of n values (n = 0: any length, returned in *nOut). */
static double *get_doubles(RecordSet *rs, const char *name, int n, int *nOut)
{
    const Record *r = find(rs, name);
    if (!r) return NULL;
    int count = (int)(r->rows * r->cols);
    if (r->isComplex || (n > 0 && count != n)) {
        set_error(rs, "configuration value '%s' has %d values, expected %d", name, count, n);
        return NULL;
    }
    double *v = malloc(sizeof(double) * (count > 0 ? count : 1));
    if (!v) { set_error(rs, "out of memory"); return NULL; }
    memcpy(v, r->data, sizeof(double) * count);
    if (nOut) *nOut = count;
    return v;
}

static float *get_floats(RecordSet *rs, const char *name, int n)
{
    double *d = get_doubles(rs, name, n, NULL);
    if (!d) return NULL;
    float *f = malloc(sizeof(float) * (n > 0 ? n : 1));
    if (!f) { free(d); set_error(rs, "out of memory"); return NULL; }
    for (int i = 0; i < n; i++) f[i] = (float)d[i];
    free(d);
    return f;
}

/* Complex values as separate real / imaginary float arrays. rowMajor: convert
 * a [rows x cols] MATLAB matrix (column-major) to row-major order. */
static int get_complex(RecordSet *rs, const char *name, int rows, int cols, int rowMajor,
                       float **re, float **im)
{
    const Record *r = find(rs, name);
    if (!r) return -1;
    /* a real record is accepted as complex values with zero imaginary part (e.g. the taps of
     * a binary phase code with a real mismatch filter) */
    if ((int)r->rows != rows || (int)r->cols != cols) {
        set_error(rs, "configuration value '%s' should be complex %d x %d", name, rows, cols);
        return -1;
    }
    *re = malloc(sizeof(float) * rows * cols);
    *im = malloc(sizeof(float) * rows * cols);
    if (!*re || !*im) { set_error(rs, "out of memory"); return -1; }
    for (int c = 0; c < cols; c++) {
        for (int rr = 0; rr < rows; rr++) {
            int src = c * rows + rr;                       /* column-major */
            int dst = rowMajor ? rr * cols + c : src;
            (*re)[dst] = (float)r->data[r->isComplex ? 2 * src : src];
            (*im)[dst] = r->isComplex ? (float)r->data[2 * src + 1] : 0.0f;
        }
    }
    return 0;
}

static int read_records(FILE *f, RecordSet *rs)
{
    char magic[8];
    uint32_t head[2];
    long fileSize = -1;                            /* bounds the sizes stored in the file */
    if (fseek(f, 0, SEEK_END) == 0) fileSize = ftell(f);
    if (fileSize < 0 || fseek(f, 0, SEEK_SET) != 0) {
        set_error(rs, "cannot read the configuration file");
        return -1;
    }
    if (fread(magic, 1, 8, f) != 8 || memcmp(magic, "RADRXCFG", 8) != 0 ||
        fread(head, sizeof(uint32_t), 2, f) != 2 || head[0] != 2) {
        set_error(rs, "not a receiver configuration file of version 2: export it again with export_receiver_config.m");
        return -1;
    }
    if (head[1] > 10000) {
        set_error(rs, "corrupt configuration file (%u records)", head[1]);
        return -1;
    }
    rs->rec = calloc(head[1] > 0 ? head[1] : 1, sizeof(Record));
    if (!rs->rec) { set_error(rs, "out of memory"); return -1; }
    rs->n = (int)head[1];
    for (int i = 0; i < rs->n; i++) {
        Record *r = &rs->rec[i];
        uint32_t dims[3];
        if (fread(r->name, 1, 32, f) != 32 || fread(dims, sizeof(uint32_t), 3, f) != 3) {
            set_error(rs, "truncated configuration file");
            return -1;
        }
        r->name[32] = '\0';
        r->isComplex = dims[0];
        r->rows = dims[1];
        r->cols = dims[2];
        /* the sizes must fit into the rest of the file (so the byte count below cannot overflow) */
        const uint64_t perValue = sizeof(double) * (r->isComplex ? 2 : 1), left = (uint64_t)(fileSize - ftell(f));
        if (r->rows != 0 && r->cols > left / perValue / r->rows) {
            set_error(rs, "truncated configuration file (record '%s')", r->name);
            return -1;
        }
        size_t count = (size_t)r->rows * r->cols * (r->isComplex ? 2 : 1);
        r->data = malloc(sizeof(double) * (count > 0 ? count : 1));
        if (!r->data || fread(r->data, sizeof(double), count, f) != count) {
            set_error(rs, "truncated configuration file (record '%s')", r->name);
            return -1;
        }
    }
    return 0;
}

static void free_records(RecordSet *rs)
{
    for (int i = 0; i < rs->n; i++) free(rs->rec[i].data);
    free(rs->rec);
}

int radar_config_load(const char *path, RadarConfig *cfg, char *err, size_t errLen)
{
    RecordSet rs = { NULL, 0, err, errLen, 0 };
    memset(cfg, 0, sizeof(*cfg));
    FILE *f = fopen(path, "rb");
    if (!f) {
        if (err && errLen) snprintf(err, errLen, "cannot open %s", path);
        return -1;
    }
    int ok = read_records(f, &rs) == 0;
    fclose(f);

    if (ok) {
        cfg->nCh             = get_int(&rs, "nCh");
        {                                              /* optional: every channel in older files */
            const Record *r = find_optional(&rs, "nChUsed");
            cfg->nChUsed = r && r->rows * r->cols >= 1 ? (int)lround(r->data[0]) : cfg->nCh;
            if (!rs.failed && (cfg->nChUsed < 1 || cfg->nChUsed > cfg->nCh))
                set_error(&rs, "invalid number of channels used (nChUsed %d of %d)", cfg->nChUsed, cfg->nCh);
        }
        cfg->chDbf = malloc(sizeof(int) * (size_t)(cfg->nChUsed > 0 ? cfg->nChUsed : 1));
        cfg->chNeeded = cfg->nChUsed;
        if (!cfg->chDbf) set_error(&rs, "out of memory");
        if (!rs.failed) {                              /* optional: the first nChUsed elements */
            const Record *r = find_optional(&rs, "chDbf");
            if (r && (int)(r->rows * r->cols) != cfg->nChUsed)
                set_error(&rs, "chDbf has %d values, expected nChUsed = %d", (int)(r->rows * r->cols), cfg->nChUsed);
            for (int k = 0; k < cfg->nChUsed && !rs.failed; k++) {
                cfg->chDbf[k] = r ? (int)lround(r->data[k]) : k;
                if (cfg->chDbf[k] < 0 || cfg->chDbf[k] >= cfg->nCh)
                    set_error(&rs, "invalid DBF element %d (of %d)", cfg->chDbf[k] + 1, cfg->nCh);
                else if (cfg->chDbf[k] + 1 > cfg->chNeeded) cfg->chNeeded = cfg->chDbf[k] + 1;
            }
        }
        {                                              /* sidelobe canceller (optional: off) */
            const Record *r = find_optional(&rs, "slcEnabled");
            cfg->slcEnabled = r && r->rows * r->cols >= 1 && r->data[0] != 0;
        }
        if (cfg->slcEnabled && !rs.failed) {
            double *v = get_doubles(&rs, "chSlc", 0, &cfg->nAux);
            cfg->chSlc = malloc(sizeof(int) * (size_t)(cfg->nAux > 0 ? cfg->nAux : 1));
            if (!rs.failed && (!v || !cfg->chSlc || cfg->nAux < 1)) set_error(&rs, "the SLC has no auxiliary elements (chSlc)");
            for (int k = 0; k < cfg->nAux && !rs.failed; k++) {
                cfg->chSlc[k] = (int)lround(v[k]);
                if (cfg->chSlc[k] < 0 || cfg->chSlc[k] >= cfg->nCh)
                    set_error(&rs, "invalid SLC element %d (of %d)", cfg->chSlc[k] + 1, cfg->nCh);
                else if (cfg->chSlc[k] + 1 > cfg->chNeeded) cfg->chNeeded = cfg->chSlc[k] + 1;
            }
            free(v);
            cfg->slcMethod        = get_int(&rs, "slcMethod");
            cfg->slcSmiLoading_dB = get_scalar(&rs, "slcSmiLoading_dB");
            cfg->slcRlsLambda     = get_scalar(&rs, "slcRlsLambda");
            cfg->slcRlsDelta_dB   = get_scalar(&rs, "slcRlsDelta_dB");
            cfg->slcNlmsMu        = get_scalar(&rs, "slcNlmsMu");
            cfg->slcNlmsEps       = get_scalar(&rs, "slcNlmsEps");
            {
                const Record *l = find_optional(&rs, "slcNlmsLoading_dB");
                cfg->slcNlmsLoading_dB = l && l->rows * l->cols >= 1 ? l->data[0] : -INFINITY;
            }
            {
                const Record *m = find_optional(&rs, "slcWeightMemory");
                cfg->slcWeightMemory = m && m->rows * m->cols >= 1 ? m->data[0] : 1.0;
            }
            if (!rs.failed && (cfg->slcMethod < SLC_QRD_SMI || cfg->slcMethod > SLC_NLMS ||
                               !(cfg->slcRlsLambda > 0 && cfg->slcRlsLambda <= 1) || !(cfg->slcNlmsMu > 0 && cfg->slcNlmsMu < 2) ||
                               !(cfg->slcNlmsEps >= 0) || !(cfg->slcWeightMemory >= 1)))
                set_error(&rs, "invalid sidelobe canceller settings");
        }
        cfg->nBeams          = get_int(&rs, "nBeams");
        cfg->dbfEnabled      = get_int(&rs, "dbfEnabled");
        if (cfg->dbfEnabled)
            get_complex(&rs, "W", cfg->nBeams, cfg->nChUsed, 1, &cfg->wRe, &cfg->wIm);
        cfg->beamU           = get_doubles(&rs, "beamU", cfg->nBeams, NULL);
        cfg->tilt_deg        = get_scalar(&rs, "tilt_deg");
        cfg->height_m        = get_scalar(&rs, "height_m");
        cfg->rate_dps        = get_scalar(&rs, "rate_dps");
        cfg->azBeamwidth_deg = get_scalar(&rs, "azBeamwidth_deg");
        cfg->maxRange_m      = get_scalar(&rs, "maxRange_m");
        cfg->nDdc            = get_int(&rs, "nDdc");
        cfg->fsOut_Hz        = get_scalar(&rs, "fsOut_Hz");

        static const char *names[N_PULSES] = { "short", "long" };
        for (int p = 0; p < N_PULSES; p++) {
            PulseConfig *pc = &cfg->pulse[p];
            char key[48];
            snprintf(key, sizeof key, "%s_enable", names[p]);    /* optional: on in older files */
            const Record *en = find_optional(&rs, key);
            pc->enable = en ? en->rows * en->cols >= 1 && en->data[0] != 0 : 1;
            snprintf(key, sizeof key, "%s_fc_Hz", names[p]);
            const Record *fc = find_optional(&rs, key);
            pc->fc_Hz = fc && fc->rows * fc->cols >= 1 ? fc->data[0] : 0.0;
            snprintf(key, sizeof key, "%s_lambda_m", names[p]); pc->lambda_m = get_scalar(&rs, key);
            if (!pc->enable) continue;                    /* off: no cells, nothing else in the file */
            snprintf(key, sizeof key, "%s_beamU", names[p]);
            if (find_optional(&rs, key)) pc->beamU = get_doubles(&rs, key, cfg->nBeams, NULL);
            else if (cfg->beamU) {
                pc->beamU = malloc(sizeof(double) * (size_t)cfg->nBeams);
                if (pc->beamU) memcpy(pc->beamU, cfg->beamU, sizeof(double) * (size_t)cfg->nBeams);
            }
            snprintf(key, sizeof key, "%s_ddcFirst", names[p]);  pc->ddcFirst = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_ddcCount", names[p]);  pc->ddcCount = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_nTaps", names[p]);     pc->nTaps    = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_nRange", names[p]);    pc->nRange   = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_taps", names[p]);
            get_complex(&rs, key, 1, pc->nTaps, 0, &pc->tapsRe, &pc->tapsIm);
            snprintf(key, sizeof key, "%s_range_m", names[p]);  pc->range_m = get_doubles(&rs, key, pc->nRange, NULL);
            snprintf(key, sizeof key, "%s_delay_s", names[p]);  pc->delay_s = get_doubles(&rs, key, pc->nRange, NULL);
            snprintf(key, sizeof key, "%s_testFirst", names[p]); pc->testFirst = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_testCount", names[p]);
            pc->testCount = get_int(&rs, key);
            /* pulse compression */
            snprintf(key, sizeof key, "%s_waveform", names[p]);    pc->waveform = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_compression", names[p]);
            pc->compression = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_nChips", names[p]);      pc->nChips = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_mfShift", names[p]);     pc->mfShift = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_pulse", names[p]);
            const Record *pulse = find(&rs, key);
            if (pulse) {
                pc->nPulse = (int)(pulse->rows * pulse->cols);
                get_complex(&rs, key, 1, pc->nPulse, 0, &pc->pulseRe, &pc->pulseIm);
            }
            if (!rs.failed && ((pc->waveform != WAVE_LFM && pc->waveform != WAVE_PHASE_CODE) ||
                               (pc->compression != COMPRESSION_MATCHED && pc->compression != COMPRESSION_MISMATCH) ||
                               (pc->compression == COMPRESSION_MISMATCH && pc->waveform != WAVE_PHASE_CODE) ||
                               pc->mfShift <= -pc->nTaps || pc->mfShift >= pc->nTaps))
                set_error(&rs, "invalid pulse compression of the %s pulse", names[p]);
            snprintf(key, sizeof key, "%s_rxFirst", names[p]);  pc->rxFirst = get_int(&rs, key);
            snprintf(key, sizeof key, "%s_rxCount", names[p]);  pc->rxCount = get_int(&rs, key);
            if (cfg->slcEnabled) {                        /* compressed cell 0 is aligned to rxFirst */
                snprintf(key, sizeof key, "%s_slcTrainFirst", names[p]);  pc->slcTrainFirst = get_int(&rs, key);
                snprintf(key, sizeof key, "%s_slcTrainCount", names[p]);  pc->slcTrainCount = get_int(&rs, key);
                if (!rs.failed && (pc->slcTrainCount < 1 || pc->slcTrainFirst < pc->rxFirst ||
                                   (int64_t)pc->slcTrainFirst - pc->rxFirst + pc->slcTrainCount > pc->nRange))
                    set_error(&rs, "SLC training outside the %s pulse compression range. Re-export the configuration.", names[p]);
            }
            if (!rs.failed && (pc->ddcCount != pc->nRange + pc->nTaps - 1 || pc->rxCount < 1 ||
                               pc->rxFirst < 0 || pc->rxFirst + pc->rxCount > cfg->nDdc ||
                               pc->ddcFirst + pc->ddcCount <= pc->rxFirst ||
                               pc->ddcFirst >= pc->rxFirst + pc->rxCount))
                set_error(&rs, "inconsistent DDC segment of the %s pulse", names[p]);
        }
        if (!rs.failed && !cfg->pulse[PULSE_SHORT].enable && !cfg->pulse[PULSE_LONG].enable)
            set_error(&rs, "both sub-pulses are switched off");
        cfg->handover_m = cfg->pulse[PULSE_LONG].enable && cfg->pulse[PULSE_LONG].range_m
                        ? cfg->pulse[PULSE_LONG].range_m[0] : INFINITY;

        cfg->cpiLength  = get_int(&rs, "cpiLength");
        cfg->nStagger   = get_int(&rs, "nStagger");
        cfg->staggered  = get_int(&rs, "staggered");
        {
            const Record *r = find(&rs, "mtiCoeffs");
            if (r && !r->isComplex && (int)r->rows == cfg->nStagger) {
                cfg->nMtiTaps = (int)r->cols;
                cfg->mtiCoeffs = malloc(sizeof(double) * r->rows * r->cols);
                for (uint32_t k = 0; k < r->rows; k++)          /* to row-major */
                    for (uint32_t l = 0; l < r->cols; l++)
                        cfg->mtiCoeffs[k * r->cols + l] = r->data[l * r->rows + k];
            } else if (r) {
                set_error(&rs, "mtiCoeffs must have nStagger rows");
            }
        }
        cfg->nRows        = get_int(&rs, "nRows");
        cfg->rowLen       = get_int(&rs, "rowLen");
        cfg->nfft         = get_int(&rs, "nfft");
        cfg->dopWindow    = get_floats(&rs, "dopWindow", cfg->rowLen);
        cfg->noiseGain    = get_floats(&rs, "noiseGain", cfg->nfft);
        {                                              /* optional: the clutter filter on every cell */
            const Record *r = find_optional(&rs, "mtiMaxRange_m");
            cfg->mtiMaxRange_m = INFINITY;
            if (r && (r->isComplex || r->rows * r->cols != 1))
                set_error(&rs, "configuration value 'mtiMaxRange_m' must be a real scalar");
            else if (r) cfg->mtiMaxRange_m = r->data[0];
            if (find_optional(&rs, "noiseGainBypass")) {
                cfg->noiseGainBypass = get_floats(&rs, "noiseGainBypass", cfg->nfft);
            } else if (cfg->noiseGain && cfg->nfft > 0) {
                cfg->noiseGainBypass = malloc(sizeof(float) * (size_t)cfg->nfft);
                if (cfg->noiseGainBypass) memcpy(cfg->noiseGainBypass, cfg->noiseGain, sizeof(float) * (size_t)cfg->nfft);
            }
            for (int p = 0; p < N_PULSES; p++) {
                PulseConfig *pc = &cfg->pulse[p];
                pc->mtiCells = 0;
                for (int k = 0; pc->range_m && k < pc->nRange; k++) if (pc->range_m[k] <= cfg->mtiMaxRange_m) pc->mtiCells = k + 1;
            }
        }
        cfg->dopFreq_Hz   = get_doubles(&rs, "dopFreq_Hz", cfg->nfft, NULL);
        cfg->notchBins    = get_int(&rs, "notchBins");
        cfg->zeroBin      = cfg->nfft / 2;
        {                                              /* optional: the FFT in older files */
            const Record *r = find_optional(&rs, "dopplerMethod");
            cfg->dopplerMethod = r && r->rows * r->cols >= 1 && lround(r->data[0]) == 1 ? DOPPLER_NUFFT : DOPPLER_FFT;
        }
        if (cfg->dopplerMethod == DOPPLER_NUFFT && !rs.failed) {
            cfg->zeroBin = get_int(&rs, "zeroBin");
            const int K = cfg->nfft, N = cfg->rowLen, S = cfg->nStagger;
            float *ar = NULL, *ai = NULL;
            if (K < 1 || N < 1 || S < 1 || cfg->nRows != 1 || !cfg->staggered || cfg->zeroBin < -1 || cfg->zeroBin >= K)
                set_error(&rs, "invalid NUFFT settings in the configuration");
            else if (get_complex(&rs, "nufftA", K * S, N, 1, &ar, &ai) == 0) {
                cfg->nufftARe = ar;                    /* row (p*K + j), row-major: [p][j][n] */
                cfg->nufftAIm = ai;
                float *g = get_floats(&rs, "nufftBypassGain", K * S);   /* [K x S] column-major = [p][j] */
                cfg->nufftBypassGain = g;
                for (int i = 0; g && i < K * S && !rs.failed; i++)
                    if (!(g[i] > 0.0f)) set_error(&rs, "invalid NUFFT bypass gain in the configuration");
            } else {
                free(ar); free(ai);
            }
        }
        {                                              /* optional: preserve the old all-range notch in older files */
            const Record *r = find_optional(&rs, "notchMaxRange_m");
            if (!r) cfg->notchMaxRange_m = INFINITY;
            else if (r->isComplex || r->rows * r->cols != 1)
                set_error(&rs, "configuration value 'notchMaxRange_m' must be a real scalar");
            else cfg->notchMaxRange_m = r->data[0];
        }
        cfg->medianToMean = get_scalar(&rs, "medianToMean");
        cfg->guardRange   = get_int(&rs, "guardRange");
        cfg->trainRange   = get_int(&rs, "trainRange");
        cfg->guardDoppler = get_int(&rs, "guardDoppler");
        cfg->trainDoppler = get_int(&rs, "trainDoppler");
        cfg->nTrain       = get_int(&rs, "nTrain");
        cfg->cfarMethod   = get_int(&rs, "cfarMethod");
        {                                              /* optional: CA in older files */
            const Record *r = find_optional(&rs, "cfarType");
            cfg->cfarType = (r && r->rows * r->cols >= 1) ? (int)lround(r->data[0]) : CFAR_CA;
            r = find_optional(&rs, "cfarNHalf");
            cfg->cfarNHalf = (r && r->rows * r->cols >= 1) ? (int)lround(r->data[0]) : 0;
            r = find_optional(&rs, "cfarOsK");
            cfg->cfarOsK = (r && r->rows * r->cols >= 1) ? (int)lround(r->data[0]) : 0;
            r = find_optional(&rs, "cfarNoiseScale");
            cfg->cfarNoiseScale = (r && r->rows * r->cols >= 1) ? r->data[0] : 1.0;
            r = find_optional(&rs, "cfarCeKeep");
            cfg->cfarCeKeep = (r && r->rows * r->cols >= 1) ? (int)lround(r->data[0]) : 0;
            r = find_optional(&rs, "cfarCeTable");               /* CE: [log z; log G] (2 x n) */
            if (r && !r->isComplex && r->rows == 2 && r->cols >= 2) {
                cfg->nCeTable = (int)r->cols;
                cfg->ceLogZ = malloc(sizeof(double) * r->cols);
                cfg->ceLogG = malloc(sizeof(double) * r->cols);
                if (!cfg->ceLogZ || !cfg->ceLogG) set_error(&rs, "out of memory");
                for (uint32_t k = 0; k < r->cols && !rs.failed; k++) {
                    cfg->ceLogZ[k] = r->data[2 * k];
                    cfg->ceLogG[k] = r->data[2 * k + 1];
                }
            }
        }
        cfg->alpha        = get_scalar(&rs, "alpha");
        {                                              /* optional: no limit in older files */
            const Record *r = find_optional(&rs, "alphaMin");
            cfg->alphaMin = (r && r->rows * r->cols >= 1 && r->data[0] > 0.0) ? r->data[0] : 0.0;
        }
        cfg->nLooks       = get_scalar(&rs, "nLooks");
        cfg->sidelobeMargin_dB = get_scalar(&rs, "sidelobeMargin_dB");
        {                                              /* optional: median in older files */
            const Record *r = find_optional(&rs, "snrNoise");
            cfg->snrNoise = (r && r->rows * r->cols >= 1 && lround(r->data[0]) == 1) ? SNR_NOISE_CFAR : SNR_NOISE_MEDIAN;
        }
        {                                              /* optional: as before these options */
            const Record *r = find_optional(&rs, "dopplerInterp");
            cfg->dopplerInterp = (r && r->rows * r->cols >= 1) ? lround(r->data[0]) != 0 : 0;
            r = find_optional(&rs, "elevationInterp");
            cfg->elevationInterp = (r && r->rows * r->cols >= 1) ? lround(r->data[0]) != 0 : 1;
            r = find_optional(&rs, "mtiType");
            cfg->mtiType = (r && r->rows * r->cols >= 1 && lround(r->data[0]) == 1) ? MTI_FIR : MTI_CANCELLER;
        }
        cfg->minHits      = get_int(&rs, "minHits");
        cfg->maxMiss      = get_int(&rs, "maxMiss");
        cfg->updateEvery  = get_int(&rs, "updateEvery");
        cfg->consolePlots = get_int(&rs, "consolePlots");
        {                                              /* optional: 10 maps per second in older files */
            const Record *r = find_optional(&rs, "rdRate_Hz");
            cfg->rdRate_Hz = (r && r->rows * r->cols >= 1 && r->data[0] > 0) ? r->data[0] : 10.0;
        }
        cfg->minExtent_deg = get_scalar(&rs, "minExtent_deg");
        cfg->meanPri_s    = get_scalar(&rs, "meanPri_s");
        cfg->trackEnable  = get_int(&rs, "trackEnable");
        if (cfg->trackEnable) {
            cfg->trackDim = get_int(&rs, "trackDim");
            double *v = get_doubles(&rs, "trackSigma", 3, NULL);
            double *q = get_doubles(&rs, "trackQ", 3, NULL);
            if (v) memcpy(cfg->trackSigma, v, sizeof cfg->trackSigma);
            if (q) memcpy(cfg->trackQ, q, sizeof cfg->trackQ);
            free(v);
            free(q);
            cfg->trackSigmaV0 = get_scalar(&rs, "trackSigmaV0");
            cfg->trackModel = get_int(&rs, "trackModel");
            cfg->trackSigmaA0 = get_scalar(&rs, "trackSigmaA0");
            cfg->trackBatchGap_s = get_scalar(&rs, "trackBatchGap_s");
            cfg->trackBatchMax_s = get_scalar(&rs, "trackBatchMax_s");
            cfg->trackGate = get_scalar(&rs, "trackGate");
            cfg->trackUseVr = get_int(&rs, "trackUseVr");
            cfg->trackVrUnambiguous = get_int(&rs, "trackVrUnambiguous");
            cfg->trackSigmaVr = get_scalar(&rs, "trackSigmaVr");
            cfg->trackVrSpan = get_scalar(&rs, "trackVrSpan");
            {                                      /* optional: one carrier in older files */
                const Record *r = find_optional(&rs, "trackVrSpanPulse");
                for (int p = 0; p < N_PULSES; p++)
                    cfg->pulse[p].vrSpan_mps = r && r->rows * r->cols == N_PULSES ? r->data[p] : cfg->trackVrSpan;
            }
            cfg->trackGateVr = get_scalar(&rs, "trackGateVr");
            cfg->trackConfirmHits = get_int(&rs, "trackConfirmHits");
            cfg->trackMaxMissTentative = get_int(&rs, "trackMaxMissTentative");
            cfg->trackMaxMiss = get_int(&rs, "trackMaxMiss");
            {                                      /* optional: no speed gate in older files */
                const Record *r = find_optional(&rs, "trackMinSpeed");
                cfg->trackMinSpeed = (r && r->rows * r->cols >= 1) ? r->data[0] : 0.0;
            }
            cfg->scanTime_s = get_scalar(&rs, "scanTime_s");
            {                                      /* optional: the EKF in older files */
                const Record *r = find_optional(&rs, "trackMethod");
                cfg->trackMethod = (r && r->rows * r->cols >= 1) ? (int)lround(r->data[0]) : TRACK_METHOD_EKF;
                r = find_optional(&rs, "trackAz0_deg");
                cfg->trackAz0_deg = (r && r->rows * r->cols >= 1) ? r->data[0] : 0.0;
            }
            if (cfg->trackMethod == TRACK_METHOD_PMBM || cfg->trackMethod == TRACK_METHOD_TOMHT) {
                cfg->pmbmPd = get_scalar(&rs, "pmbmPd");
                cfg->pmbmPs = get_scalar(&rs, "pmbmPs");
                double *l = get_doubles(&rs, "pmbmLogLambda", 3, NULL);
                double *pr = get_doubles(&rs, "pmbmPrune", 4, NULL);
                double *qv = get_doubles(&rs, "pmbmQCv", 3, NULL), *qa = get_doubles(&rs, "pmbmQCa", 3, NULL);
                double *qt = get_doubles(&rs, "pmbmQCt", 3, NULL), *tu = get_doubles(&rs, "pmbmTurn", 3, NULL);
                double *un = get_doubles(&rs, "pmbmUnused", 2, NULL), *uk = get_doubles(&rs, "pmbmUkf", 4, NULL);
                double *ti = get_doubles(&rs, "pmbmTiming", 2, NULL);
                int nm = 0;
                double *mo = get_doubles(&rs, "pmbmModels", -1, &nm), *mu = NULL;
                if (mo && nm >= 1 && nm <= 3) mu = get_doubles(&rs, "pmbmMu0", nm, NULL);
                cfg->pmbmMaxHyp = get_int(&rs, "pmbmMaxHyp");
                cfg->pmbmSwitchLambda = get_scalar(&rs, "pmbmSwitchLambda");
                if (l && pr && qv && qa && qt && tu && un && uk && ti && mo && mu) {
                    cfg->pmbmLogLambdaC = l[0];  cfg->pmbmLogLambdaU = l[1];  cfg->pmbmLogVrDensity = l[2];
                    cfg->pmbmLogHypPrune = pr[0];  cfg->pmbmRPrune = pr[1];  cfg->pmbmRConfirm = pr[2];
                    cfg->pmbmRDelete = pr[3];
                    memcpy(cfg->pmbmQCv, qv, sizeof cfg->pmbmQCv);
                    memcpy(cfg->pmbmQCa, qa, sizeof cfg->pmbmQCa);
                    memcpy(cfg->pmbmQCt, qt, sizeof cfg->pmbmQCt);
                    cfg->pmbmQTurn = tu[0];  cfg->pmbmSigmaTurn0 = tu[1];  cfg->pmbmSigmaClimb0 = tu[2];
                    cfg->pmbmVarUnusedA = un[0];  cfg->pmbmVarUnusedW = un[1];
                    cfg->pmbmUkfScale = uk[0];  cfg->pmbmWm0 = uk[1];  cfg->pmbmWc0 = uk[2];  cfg->pmbmWi = uk[3];
                    cfg->pmbmLatency_s = ti[0];  cfg->pmbmMaintStep_s = ti[1];
                    cfg->pmbmNModels = nm;
                    for (int j = 0; j < nm; j++) {
                        cfg->pmbmModels[j] = (int)lround(mo[j]);
                        cfg->pmbmMu0[j] = mu[j];
                    }
                } else {
                    set_error(&rs, "incomplete PMBM tracker settings in the configuration");
                }
                free(l); free(pr); free(qv); free(qa); free(qt); free(tu); free(un); free(uk); free(ti); free(mo); free(mu);
                int badModel = 0;
                for (int j = 0; j < cfg->pmbmNModels; j++) badModel |= cfg->pmbmModels[j] < PMBM_CV || cfg->pmbmModels[j] > PMBM_CT;
                if (!rs.failed && (!(cfg->pmbmPd > 0 && cfg->pmbmPd < 1) || !(cfg->pmbmPs > 0 && cfg->pmbmPs <= 1) ||
                                   cfg->pmbmMaxHyp < 1 || badModel || !(cfg->pmbmUkfScale > 0)))
                    set_error(&rs, "invalid PMBM tracker settings in the configuration");
            }
            if (cfg->trackMethod == TRACK_METHOD_TOMHT) {  /* the IMM-UKF above, and the MHT settings */
                double *v = get_doubles(&rs, "tomhtParams", 8, NULL);
                if (v) {
                    cfg->tomhtPd = v[0];  cfg->tomhtMaxHyp = (int)lround(v[1]);  cfg->tomhtKBest = (int)lround(v[2]);
                    cfg->tomhtLogHypPrune = v[3];  cfg->tomhtNScan = (int)lround(v[4]);  cfg->tomhtConfirmScore = v[5];
                    cfg->tomhtDeleteScore = v[6];  cfg->tomhtPDelete = v[7];
                }
                free(v);
                if (!rs.failed && (!(cfg->tomhtPd > 0 && cfg->tomhtPd < 1) || cfg->tomhtMaxHyp < 1 || cfg->tomhtKBest < 1 ||
                                   cfg->tomhtNScan < 1 || cfg->tomhtNScan > 16 || !(cfg->tomhtDeleteScore > 0) ||
                                   !(cfg->tomhtPDelete > 0 && cfg->tomhtPDelete < 1)))
                    set_error(&rs, "invalid TOMHT tracker settings in the configuration (nScan 1 ... 16)");
            }
            if (!rs.failed && ((cfg->trackDim != 2 && cfg->trackDim != 3) || !(cfg->trackGate > 0) ||
                               !(cfg->scanTime_s > 0) || (cfg->trackModel != TRACK_CV && cfg->trackModel != TRACK_CA) ||
                               !(cfg->trackBatchGap_s >= 0) || !(cfg->trackBatchMax_s >= 0) ||
                               !(cfg->trackMinSpeed >= 0) ||
                               (cfg->trackMethod != TRACK_METHOD_EKF && cfg->trackMethod != TRACK_METHOD_PMBM &&
                                cfg->trackMethod != TRACK_METHOD_TOMHT)))
                set_error(&rs, "invalid tracker settings in the configuration");
        }

        if (!rs.failed && (cfg->updateEvery < 1 || cfg->minHits < 1 || cfg->maxMiss < 0 || cfg->cpiLength < 1 ||
                           cfg->nfft < 1 || cfg->nRows < 1 || cfg->rowLen < 1 ||
                           (cfg->rowLen > cfg->nfft && cfg->dopplerMethod == DOPPLER_FFT) ||
                           cfg->nBeams < 1 || cfg->nCh < 1 || cfg->nStagger < 1 || cfg->nMtiTaps < 1 ||
                           !cfg->mtiCoeffs || cfg->notchBins < 0 || isnan(cfg->notchMaxRange_m) || cfg->notchMaxRange_m < 0.0))
            set_error(&rs, "invalid sizes in the configuration");
        for (int p = 0; p < N_PULSES && !rs.failed; p++) {
            const PulseConfig *pc = &cfg->pulse[p];
            if (!pc->enable) continue;
            if (pc->nTaps < 1 || pc->nRange < 1)
                set_error(&rs, "invalid matched filter or range axis in the configuration");
            else if (pc->testFirst < 0 || pc->testCount < 0 || pc->testFirst + pc->testCount > pc->nRange)
                set_error(&rs, "invalid CFAR range interval in the configuration");
        }
        if (!rs.failed && (cfg->cfarMethod < CFAR_2D || cfg->cfarMethod > CFAR_DOPPLER))
            set_error(&rs, "invalid CFAR method in the configuration");
        if (!rs.failed && (cfg->cfarType < CFAR_CA || cfg->cfarType > CFAR_CE || !(cfg->cfarNoiseScale > 0.0) ||
                           ((cfg->cfarType == CFAR_GO || cfg->cfarType == CFAR_SO) && cfg->cfarNHalf < 1) ||
                           (cfg->cfarType == CFAR_OS && (cfg->cfarOsK < 1 || cfg->cfarOsK > cfg->nTrain)) ||
                           (cfg->cfarType == CFAR_CE && (cfg->cfarCeKeep < 1 || cfg->cfarCeKeep > cfg->nTrain))))
            set_error(&rs, "invalid CFAR detector (type, half window, rank or noise scale) in the configuration");
        if (!rs.failed) {                                  /* CFAR window */
            const int gR = cfg->guardRange, oR = gR + cfg->trainRange;
            const int gD = cfg->guardDoppler, oD = gD + cfg->trainDoppler;
            const int nTrain = (2 * oR + 1) * (2 * oD + 1) - (2 * gR + 1) * (2 * gD + 1);
            int tooShort = 0;                              /* the shifted range window must fit */
            for (int p = 0; p < N_PULSES; p++) tooShort |= cfg->pulse[p].enable && 2 * oR + 1 > cfg->pulse[p].nRange;
            if (gR < 0 || gD < 0 || cfg->trainRange < 0 || cfg->trainDoppler < 0 || nTrain < 1 ||
                nTrain != cfg->nTrain || 2 * oD + 1 > cfg->nfft || 2 * oR + 1 >= 64 || tooShort)
                set_error(&rs, "invalid CFAR window in the configuration");
        }
        if (!rs.failed && cfg->dopplerMethod == DOPPLER_FFT && (cfg->nfft & (cfg->nfft - 1)) != 0)
            set_error(&rs, "the Doppler FFT length %d is not a power of 2", cfg->nfft);
        if (!rs.failed && cfg->nRows * cfg->rowLen + cfg->nMtiTaps - 1 > cfg->cpiLength)
            set_error(&rs, "the CPI buffer is shorter than the Doppler processing needs");
        /* radar mode (information) */
        {
            const Record *r = find_optional(&rs, "radarMode");
            if (r && r->rows * r->cols >= 1) cfg->radarMode = (int)lround(r->data[0]);
            r = find_optional(&rs, "ddcRecord");
            if (r && r->rows * r->cols >= 2) { cfg->ddcManual = r->data[0] != 0; cfg->ddcT0_s = r->data[1]; }
            r = find_optional(&rs, "codeIndex");
            if (r && r->rows * r->cols >= 2) { cfg->codeIndex[0] = (int)lround(r->data[0]); cfg->codeIndex[1] = (int)lround(r->data[1]); }
            r = find_optional(&rs, "staggerSet");
            if (r && r->rows * r->cols >= 1) cfg->staggerSet = (int)lround(r->data[0]);
            r = find_optional(&rs, "udpFormat");           /* the DDC stream (optional: 'rddc') */
            if (r && r->rows * r->cols >= 1) cfg->udpFormat = (int)lround(r->data[0]);
            get_udp_dump(&rs, cfg);
            r = find_optional(&rs, "priSequence_s");       /* the PRIs of the stagger (optional) */
            if (r && r->rows * r->cols >= 1) {
                cfg->priSequence_s = malloc(sizeof(double) * (size_t)(r->rows * r->cols));
                if (cfg->priSequence_s) {
                    cfg->nPriSequence = r->rows * r->cols;
                    memcpy(cfg->priSequence_s, r->data, sizeof(double) * (size_t)cfg->nPriSequence);
                }
            }
        }
        cfg->maxCpiLength = cfg->cpiLength;
        cfg->maxNfft = cfg->nfft;
        cfg->maxRowLen = cfg->rowLen;
        /* scan-to-scan PRF: the slow-time settings of every PRF */
        if (!rs.failed && find_optional(&rs, "scan2scan") && get_int(&rs, "scan2scan")) {
            int nPrf = 0;
            double *prfHz = get_doubles(&rs, "prfScan_Hz", 0, &nPrf);
            free(prfHz);
            if (!rs.failed && (nPrf < 1 || cfg->staggered || cfg->nRows != 1))
                set_error(&rs, "invalid scan-to-scan PRF in the configuration");
            if (!rs.failed) {
                cfg->scan2scan = 1;
                cfg->nPrf = nPrf;
                cfg->prf = calloc((size_t)nPrf, sizeof(PrfProfile));
                if (!cfg->prf) set_error(&rs, "out of memory");
            }
            for (int j = 0; j < cfg->nPrf && !rs.failed; j++) {
                PrfProfile *q = &cfg->prf[j];
                char nm[48];
#define S2S(f) (snprintf(nm, sizeof nm, "s2s%d_%s", j + 1, f), nm)
                q->pri_s = get_scalar(&rs, S2S("pri_s"));
                q->cpiLength = get_int(&rs, S2S("cpiLength"));
                q->rowLen = get_int(&rs, S2S("rowLen"));
                q->nfft = get_int(&rs, S2S("nfft"));
                q->notchBins = get_int(&rs, S2S("notchBins"));
                q->minHits = get_int(&rs, S2S("minHits"));
                if (rs.failed || q->nfft < 1 || (q->nfft & (q->nfft - 1)) != 0 || q->rowLen < 1 || q->rowLen > q->nfft ||
                    q->rowLen + cfg->nMtiTaps - 1 > q->cpiLength || q->minHits < 1 || q->notchBins < 0 ||
                    2 * (cfg->guardDoppler + cfg->trainDoppler) + 1 > q->nfft || !(q->pri_s > 0)) {
                    set_error(&rs, "invalid settings of PRF %d of the scan-to-scan PRF in the configuration", j + 1);
                    break;
                }
                q->dopWindow = get_floats(&rs, S2S("dopWindow"), q->rowLen);
                q->noiseGain = get_floats(&rs, S2S("noiseGain"), q->nfft);
                q->noiseGainBypass = get_floats(&rs, S2S("noiseGainBypass"), q->nfft);
                q->dopFreq_Hz = get_doubles(&rs, S2S("dopFreq_Hz"), q->nfft, NULL);
                q->trackVrSpan = get_scalar(&rs, S2S("trackVrSpan"));
                {
                    const Record *r = find(&rs, S2S("trackVrSpanPulse"));
                    for (int p = 0; p < N_PULSES; p++)
                        q->trackVrSpanPulse[p] = r && r->rows * r->cols == N_PULSES ? r->data[p] : q->trackVrSpan;
                }
#undef S2S
                if (q->cpiLength > cfg->maxCpiLength) cfg->maxCpiLength = q->cpiLength;
                if (q->nfft > cfg->maxNfft) cfg->maxNfft = q->nfft;
                if (q->rowLen > cfg->maxRowLen) cfg->maxRowLen = q->rowLen;
            }
            if (!rs.failed) {                              /* room for the largest set, PRF 1 in use */
                float *w = realloc(cfg->dopWindow, sizeof(float) * (size_t)cfg->maxRowLen);
                if (w) cfg->dopWindow = w;
                float *g = realloc(cfg->noiseGain, sizeof(float) * (size_t)cfg->maxNfft);
                if (g) cfg->noiseGain = g;
                float *gb = realloc(cfg->noiseGainBypass, sizeof(float) * (size_t)cfg->maxNfft);
                if (gb) cfg->noiseGainBypass = gb;
                double *f = realloc(cfg->dopFreq_Hz, sizeof(double) * (size_t)cfg->maxNfft);
                if (f) cfg->dopFreq_Hz = f;
                if (!w || !g || !gb || !f) set_error(&rs, "out of memory");
                else {
                    cfg->prfIndex = -1;
                    radar_config_select_prf(cfg, 0);
                }
            }
        }
    }
    free_records(&rs);
    if (!ok || rs.failed) {
        radar_config_free(cfg);
        return -1;
    }
    return 0;
}

void radar_config_free(RadarConfig *cfg)
{
    free(cfg->wRe);  free(cfg->wIm);  free(cfg->beamU);  free(cfg->chDbf);  free(cfg->chSlc);
    for (int p = 0; p < N_PULSES; p++) {
        PulseConfig *pc = &cfg->pulse[p];
        free(pc->tapsRe);  free(pc->tapsIm);  free(pc->range_m);  free(pc->delay_s);
        free(pc->pulseRe);  free(pc->pulseIm);  free(pc->beamU);
    }
    free(cfg->mtiCoeffs);  free(cfg->dopWindow);  free(cfg->noiseGain);  free(cfg->dopFreq_Hz);
    free(cfg->noiseGainBypass);  free(cfg->nufftARe);  free(cfg->nufftAIm);  free(cfg->nufftBypassGain);
    free(cfg->ceLogZ);  free(cfg->ceLogG);  free(cfg->priSequence_s);
    for (int j = 0; j < cfg->nPrf && cfg->prf; j++) {
        PrfProfile *q = &cfg->prf[j];
        free(q->dopWindow);  free(q->noiseGain);  free(q->noiseGainBypass);  free(q->dopFreq_Hz);
    }
    free(cfg->prf);
    memset(cfg, 0, sizeof(*cfg));
}

int radar_config_select_prf(RadarConfig *cfg, int k)
{
    if (!cfg->scan2scan || k < 0 || k >= cfg->nPrf || k == cfg->prfIndex) return 0;
    const PrfProfile *q = &cfg->prf[k];
    cfg->cpiLength = q->cpiLength;
    cfg->rowLen = q->rowLen;
    cfg->nfft = q->nfft;
    cfg->zeroBin = q->nfft / 2;
    cfg->notchBins = q->notchBins;
    cfg->minHits = q->minHits;
    cfg->meanPri_s = q->pri_s;
    memcpy(cfg->dopWindow, q->dopWindow, sizeof(float) * (size_t)q->rowLen);
    memcpy(cfg->noiseGain, q->noiseGain, sizeof(float) * (size_t)q->nfft);
    memcpy(cfg->noiseGainBypass, q->noiseGainBypass, sizeof(float) * (size_t)q->nfft);
    memcpy(cfg->dopFreq_Hz, q->dopFreq_Hz, sizeof(double) * (size_t)q->nfft);
    cfg->trackVrSpan = q->trackVrSpan;
    for (int p = 0; p < N_PULSES; p++) cfg->pulse[p].vrSpan_mps = q->trackVrSpanPulse[p];
    cfg->prfIndex = k;
    return 1;
}

const char *cfar_method_name(int method)
{
    return method == CFAR_RANGE ? "1-D range" : method == CFAR_DOPPLER ? "1-D Doppler" : "2-D";
}
