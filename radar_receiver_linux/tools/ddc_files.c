/*
 * ddc_files.c - reading the DDC files of the simulator and splitting a PRI
 * into the datagrams of the live stream (see ddc_files.h).
 */
#if defined(_WIN32)
#  ifndef _CRT_SECURE_NO_WARNINGS
#    define _CRT_SECURE_NO_WARNINGS
#  endif
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
#else
#  include <dirent.h>
#endif

#include "ddc_files.h"
#include "mat_file.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define RDDC_MAGIC   0x52444443u
#define HEADER_BYTES 64

static void set_err(char *err, size_t errLen, const char *fmt, ...)
{
    va_list ap;
    if (!err || errLen == 0)
        return;
    va_start(ap, fmt);
    vsnprintf(err, errLen, fmt, ap);
    va_end(ap);
}

/* ------------------------------------------------------------------------ */
/* File list                                                                 */
/* ------------------------------------------------------------------------ */

static int is_ddc_name(const char *name)
{
    const size_t n = strlen(name);
    return n > 8 && !strncmp(name, "ddc_", 4) && !strcmp(name + n - 4, ".mat");
}

static int cmp_str(const void *a, const void *b)
{
    return strcmp(*(char *const *)a, *(char *const *)b);
}

static int add_path(char ***paths, int *n, int *cap, const char *folder, const char *name)
{
    if (*n == *cap) {
        int newCap = *cap ? 2 * *cap : 256;
        char **p = realloc(*paths, (size_t)newCap * sizeof *p);
        if (!p) return -1;
        *paths = p;
        *cap = newCap;
    }
    const size_t len = strlen(folder) + strlen(name) + 2;
    char *s = malloc(len);
    if (!s) return -1;
    snprintf(s, len, "%s/%s", folder, name);
    (*paths)[(*n)++] = s;
    return 0;
}

int ddc_list_files(const char *folder, char ***paths, char *err, size_t errLen)
{
    int n = 0, cap = 0, failed = 0;
    *paths = NULL;
#ifdef _WIN32
    char pattern[4096];
    WIN32_FIND_DATAA fd;
    snprintf(pattern, sizeof pattern, "%s\\ddc_*.mat", folder);
    HANDLE h = FindFirstFileA(pattern, &fd);
    if (h == INVALID_HANDLE_VALUE) {
        set_err(err, errLen, "no ddc_*.mat files in %s", folder);
        return -1;
    }
    do {
        if (!(fd.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) && is_ddc_name(fd.cFileName))
            failed |= add_path(paths, &n, &cap, folder, fd.cFileName);
    } while (!failed && FindNextFileA(h, &fd));
    FindClose(h);
#else
    DIR *d = opendir(folder);
    struct dirent *e;
    if (!d) {
        set_err(err, errLen, "cannot open the folder %s", folder);
        return -1;
    }
    while (!failed && (e = readdir(d)) != NULL)
        if (is_ddc_name(e->d_name))
            failed |= add_path(paths, &n, &cap, folder, e->d_name);
    closedir(d);
#endif
    if (failed) {
        ddc_free_list(*paths, n);
        *paths = NULL;
        set_err(err, errLen, "out of memory");
        return -1;
    }
    if (n == 0) {
        free(*paths);
        *paths = NULL;
        set_err(err, errLen, "no ddc_*.mat files in %s", folder);
        return -1;
    }
    qsort(*paths, (size_t)n, sizeof **paths, cmp_str);    /* zero-padded numbers: name order = pulse order */
    return n;
}

void ddc_free_list(char **paths, int n)
{
    for (int i = 0; i < n; i++)
        free(paths[i]);
    free(paths);
}

/* ------------------------------------------------------------------------ */
/* One file                                                                  */
/* ------------------------------------------------------------------------ */

/* MATLAB's conversion of a double to an integer type: round half away from
 * zero, saturate, NaN -> 0. */
static double to_int(double x, double lo, double hi)
{
    if (x != x) return 0;
    x = round(x);
    return x < lo ? lo : x > hi ? hi : x;
}

static int scalar(const MatVar *hdr, const char *name, double *v, int count, char *err, size_t errLen)
{
    const MatVar *f = mat_field(hdr, name);
    if (!f || !f->re || f->numel < (size_t)count) {
        set_err(err, errLen, "hdr.%s is missing", name);
        return -1;
    }
    for (int i = 0; i < count; i++)
        v[i] = f->re[i];
    return 0;
}

/* Keep a malformed optional register invalid until playback chooses TVR.
 * Old IQ-only files may only specify the carrier in Hz. */
static int tvr_word(const MatVar *field, int fallback, int carrierHz)
{
    if (!field) return fallback;
    if (!field->re || field->im || field->numel != 1) return -1;
    const double v = carrierHz ? field->re[0] / 1e6 - 150 : field->re[0];
    return v >= 0 && v <= 65535 && v == floor(v) ? (int)v : -1;
}

int ddc_load(const char *path, DdcPri *p, char *err, size_t errLen)
{
    MatFile mf;
    char why[256];
    double v[2];
    int r = -1;

    if (mat_load(path, &mf, why, sizeof why)) {
        set_err(err, errLen, "%s: %s", path, why);
        return -1;
    }
    const MatVar *I = mat_get(&mf, "I"), *Q = mat_get(&mf, "Q"), *hdr = mat_get(&mf, "hdr");
    if (!I || !Q || !hdr || hdr->mxClass != MAT_CLASS_STRUCT) {
        set_err(err, errLen, "%s: the variables I, Q and hdr are needed", path);
        goto done;
    }
    if (!I->re || !Q->re || I->rows != Q->rows || I->cols != Q->cols || I->rows > 0xFFFFFFFFu || I->cols > 0xFFFFu) {
        set_err(err, errLen, "%s: I and Q must be numeric matrices of the same size", path);
        goto done;
    }

#define GET(name, n) if (scalar(hdr, name, v, n, why, sizeof why)) { set_err(err, errLen, "%s: %s", path, why); goto done; }
    GET("pulseNumber", 1)
    if (!isfinite(v[0]) || v[0] < 0 || floor(v[0]) != v[0]) {
        set_err(err, errLen, "%s: hdr.pulseNumber must be a nonnegative integer", path);
        goto done;
    }
    p->pulseNumber = (uint32_t)fmod(v[0], 4294967296.0);
    GET("scanNumber", 1)    p->scanNumber   = (uint32_t)to_int(v[0], 0, 4294967295.0);
    GET("antennaAz_deg", 1) p->az_deg       = v[0];
    GET("staggerIndex", 1)  p->staggerIndex = (uint16_t)to_int(v[0], 0, 65535.0);
    GET("time_s", 1)        p->time_s       = v[0];
    GET("pri_s", 1)         p->pri_s        = v[0];
    GET("ddcFs_Hz", 1)      p->ddcFs_Hz     = (float)v[0];
    GET("ddcT0_s", 1)       p->ddcT0_s      = (float)v[0];
    GET("shortDdcIdx", 2)   p->shortIdx[0]  = (uint32_t)to_int(v[0], 0, 4294967295.0);
                            p->shortIdx[1]  = (uint32_t)to_int(v[1], 0, 4294967295.0);
    GET("longDdcIdx", 2)    p->longIdx[0]   = (uint32_t)to_int(v[0], 0, 4294967295.0);
                            p->longIdx[1]   = (uint32_t)to_int(v[1], 0, 4294967295.0);
#undef GET
    p->prevPri_s = p->pri_s;                          /* optional (VBDR: the previous PRT) */
    if (scalar(hdr, "prevPri_s", v, 1, why, sizeof why) == 0) p->prevPri_s = v[0];

    {
        const size_t n = I->numel;                    /* complex samples */
        if (2 * n > p->capacity) {
            int16_t *q = realloc(p->iq, 2 * n * sizeof *q);
            if (!q) {
                set_err(err, errLen, "out of memory");
                goto done;
            }
            p->iq = q;
            p->capacity = 2 * n;
        }
        for (size_t k = 0; k < n; k++) {              /* column-major: sample after sample, then channel */
            p->iq[2 * k]     = (int16_t)to_int(I->re[k], -32768.0, 32767.0);
            p->iq[2 * k + 1] = (int16_t)to_int(Q->re[k], -32768.0, 32767.0);
        }
        p->nSamples = (int)I->rows;
        p->nCh = (int)I->cols;
    }
    /* Older recordings have neither TVR system parameters nor a spectrum
     * channel. Reinitialise optional data even when the DdcPri is reused. */
    p->codeIndex = 0;
    p->prtIndex = 0;
    p->rfIndex = 0;
    p->nSpectrum = 0;
    p->prfNumber = (uint16_t)p->pulseNumber;
    if (vbdr_spectrum_count(p->nSamples)) {
        const MatVar *fc = mat_field(hdr, "longFc_Hz");
        if (!fc) fc = mat_field(hdr, "fc_Hz");
        p->codeIndex = tvr_word(mat_field(hdr, "codeIndex"), 0, 0);
        p->prtIndex = tvr_word(mat_field(hdr, "prtIndex"), 0, 0);
        p->rfIndex = tvr_word(mat_field(hdr, "rfIndex"), tvr_word(fc, 25, 1), 0);
        p->prfNumber = tvr_word(mat_field(hdr, "prfNumber"), p->prfNumber, 0);
        const MatVar *spec = mat_field(hdr, "spectrum");
        if (spec && spec->numel) {
            if (!spec->re || spec->im || (spec->rows != 1 && spec->cols != 1) ||
                spec->numel != (size_t)vbdr_spectrum_count(p->nSamples))
                p->nSpectrum = -1;                    /* reject only for TVR playback */
            else {
                p->nSpectrum = (int)spec->numel;
                for (int k = 0; k < p->nSpectrum; k++)
                    p->spectrum[k] = (int16_t)to_int(spec->re[k], -32768, 32767);
            }
        }
    }
    r = 0;
done:
    mat_free(&mf);
    return r;
}

void ddc_free(DdcPri *p)
{
    free(p->iq);
    memset(p, 0, sizeof *p);
}

/* ------------------------------------------------------------------------ */
/* Datagrams                                                                 */
/* ------------------------------------------------------------------------ */

static unsigned char *put_u16(unsigned char *p, uint16_t v) { p[0] = v & 255; p[1] = v >> 8; return p + 2; }
static unsigned char *put_u32(unsigned char *p, uint32_t v)
{
    p[0] = v & 255; p[1] = v >> 8 & 255; p[2] = v >> 16 & 255; p[3] = v >> 24;
    return p + 4;
}
static unsigned char *put_f32(unsigned char *p, float v) { uint32_t u; memcpy(&u, &v, 4); return put_u32(p, u); }
static unsigned char *put_f64(unsigned char *p, double v) { memcpy(p, &v, 8); return p + 8; }   /* little-endian host */

static size_t per_packet(int payloadBytes)
{
    size_t n = 4 * (size_t)(payloadBytes / 4);        /* whole complex samples */
    return n ? n : 4;
}

int ddc_datagram_count(const DdcPri *p, int payloadBytes, size_t *totalBytes)
{
    const size_t bytes = 4 * (size_t)p->nSamples * (size_t)p->nCh;
    const size_t per = per_packet(payloadBytes);
    const int n = (int)((bytes + per - 1) / per);
    if (totalBytes) *totalBytes = bytes + (size_t)n * HEADER_BYTES;
    return n;
}

int ddc_make_datagrams(const DdcPri *p, int payloadBytes, unsigned char *out, uint32_t *len)
{
    const size_t bytes = 4 * (size_t)p->nSamples * (size_t)p->nCh;
    const size_t per = per_packet(payloadBytes);
    const int n = ddc_datagram_count(p, payloadBytes, NULL);
    const unsigned char *samples = (const unsigned char *)p->iq;   /* int16 little-endian */

    for (int i = 0; i < n; i++) {
        const size_t first = (size_t)i * per;
        const size_t payload = first + per <= bytes ? per : bytes - first;
        unsigned char *h = out;
        h = put_u32(h, RDDC_MAGIC);
        h = put_u32(h, p->pulseNumber);
        h = put_u32(h, p->scanNumber);
        h = put_f32(h, (float)p->az_deg);
        h = put_u16(h, (uint16_t)i);
        h = put_u16(h, (uint16_t)n);
        h = put_u16(h, (uint16_t)p->nCh);
        h = put_u16(h, p->staggerIndex);
        h = put_u32(h, (uint32_t)p->nSamples);
        h = put_u32(h, (uint32_t)(first / 4));
        h = put_f64(h, p->time_s);
        h = put_f32(h, p->ddcFs_Hz);
        h = put_f32(h, p->ddcT0_s);
        h = put_u32(h, p->shortIdx[0]);
        h = put_u32(h, p->shortIdx[1]);
        h = put_u32(h, p->longIdx[0]);
        h = put_u32(h, p->longIdx[1]);
        memcpy(h, samples + first, payload);
        len[i] = (uint32_t)(HEADER_BYTES + payload);
        out += len[i];
    }
    return n;
}

/* ------------------------------------------------------------------------ */
/* VBDR stream                                                               */
/* ------------------------------------------------------------------------ */

int ddc_vbdr_count(int nSamples, size_t *totalBytes)
{
    const int nIF = vbdr_spectrum_count(nSamples);
    if (totalBytes) *totalBytes = nIF ? 2 * VBDR_HEADER_BYTES + 4u * nSamples + 2u * nIF : 0;
    return nIF ? 2 : 0;
}

int ddc_make_vbdr(const DdcPri *p, unsigned char *out, uint32_t *len)
{
    const int nIF = vbdr_spectrum_count(p->nSamples);
    if (!vbdr_ddc_ok(p->nSamples, p->ddcFs_Hz, p->ddcT0_s) || !p->iq || p->nCh < 1 ||
        (p->nSpectrum && p->nSpectrum != nIF) || p->prtIndex < 0 || p->prtIndex > 3 ||
        p->prfNumber < 0 || p->prfNumber > 65535 ||
        !isfinite(p->prevPri_s) || p->prevPri_s < 0 || round(p->prevPri_s * 1e6) > 65535 ||
        p->codeIndex < 0 || p->codeIndex > 3 || p->rfIndex < 0 || p->rfIndex > 50 || !isfinite(p->az_deg))
        return 0;
    double az = fmod(p->az_deg, 360.0);
    if (az < 0) az += 360.0;
    const uint16_t azWord = (uint16_t)lround(az / 360.0 * 65536.0);
    const uint16_t prev = (uint16_t)to_int(p->prevPri_s * 1e6, 0, 65535);
    for (int sub = 0; sub < 2; sub++) {
        const int n = sub ? nIF : p->nSamples;
        const int words = sub ? n : 2 * n;
        len[sub] = VBDR_HEADER_BYTES + 2u * words;
        memset(out, 0, VBDR_HEADER_BYTES);             /* test and reserved words */
        vbdr_put32(out, p->pulseNumber);
        vbdr_put16(out + 8, 1);                        /* CHANNEL_ID */
        vbdr_put16(out + 10, (uint16_t)sub);
        vbdr_put16(out + 12, (uint16_t)n);
        vbdr_put16(out + 14, (uint16_t)len[sub]);
        vbdr_put16(out + 16, (uint16_t)p->prfNumber);
        vbdr_put16(out + 18, azWord);
        vbdr_put16(out + 22, 0x5555);
        vbdr_put16(out + 24, prev);
        vbdr_put16(out + 32, (uint16_t)p->codeIndex);
        vbdr_put16(out + 34, (uint16_t)p->rfIndex);
        out += VBDR_HEADER_BYTES;
        for (int i = 0; i < words; i++) {
            const int16_t value = sub ? (p->nSpectrum ? p->spectrum[i] : 0) : p->iq[i];
            out = put_u16(out, (uint16_t)value);
        }
    }
    return 2;
}
