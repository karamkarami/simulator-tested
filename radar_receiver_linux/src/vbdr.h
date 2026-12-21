/* TVR VBDR wire format. Both datagrams are little-endian, including the
 * 16-byte metadata and 64-byte system parameters before the sample data. */
#ifndef RADAR_VBDR_H
#define RADAR_VBDR_H

#include <math.h>
#include <stddef.h>
#include <stdint.h>

enum {
    VBDR_PORT = 7121,
    VBDR_HEADER_BYTES = 80,
    VBDR_DUAL_IQ = 1939, VBDR_SINGLE_IQ = 2240,
    VBDR_DUAL_SPECTRUM_US = 1000, VBDR_SINGLE_SPECTRUM_US = 1128,
    VBDR_SPECTRUM_DURATION_US = 102, VBDR_NOISE_DURATION_US = 25,
    VBDR_IF = (VBDR_SPECTRUM_DURATION_US + VBDR_NOISE_DURATION_US) * 120
};

/* Both modes send the full spectrum and noise gates in one 120 MHz IF packet. */
static inline int vbdr_spectrum_start_us(int nDdc)
{
    return nDdc == VBDR_DUAL_IQ ? VBDR_DUAL_SPECTRUM_US : VBDR_SINGLE_SPECTRUM_US;
}

static inline double vbdr_noise_end_s(int nDdc)
{
    return (vbdr_spectrum_start_us(nDdc) + VBDR_SPECTRUM_DURATION_US + VBDR_NOISE_DURATION_US) * 1e-6;
}

static inline int vbdr_spectrum_count(int nDdc)
{
    return nDdc == VBDR_DUAL_IQ || nDdc == VBDR_SINGLE_IQ ? VBDR_IF : 0;
}

/* The 2 MHz DDC samples are centred half a sample after the represented
 * delay. Zero delay is sample 127/487 (dual), or 87 (single), one-based. */
static inline int vbdr_ddc_ok(int nDdc, double fs, double t0)
{
    const double first = nDdc == VBDR_DUAL_IQ ? -62.75e-6 : -42.75e-6;
    /* The FIR centre is rounded to the nearest 120 MHz ADC sample. */
    return vbdr_spectrum_count(nDdc) != 0 && fs == 2e6 && fabs(t0 - first) <= 0.5 / 120e6 + 1e-12;
}

static inline uint16_t vbdr_get16(const uint8_t *p)
{
    return (uint16_t)(p[0] | (uint16_t)p[1] << 8);
}

static inline uint32_t vbdr_get32(const uint8_t *p)
{
    return (uint32_t)vbdr_get16(p) | (uint32_t)vbdr_get16(p + 2) << 16;
}

static inline void vbdr_put16(uint8_t *p, uint16_t value)
{
    p[0] = (uint8_t)value;
    p[1] = (uint8_t)(value >> 8);
}

static inline void vbdr_put32(uint8_t *p, uint32_t value)
{
    vbdr_put16(p, (uint16_t)value);
    vbdr_put16(p + 2, (uint16_t)(value >> 16));
}

/* Test and reserved fields are unspecified, so ignore them. A zero previous
 * PRT is allowed at startup. The length includes the header, in bytes. */
static inline int vbdr_valid(const uint8_t *d, size_t len)
{
    if (len < VBDR_HEADER_BYTES || vbdr_get16(d + 8) != 1 || vbdr_get16(d + 14) != len ||
        vbdr_get16(d + 22) != 0x5555 || vbdr_get16(d + 32) > 3 || vbdr_get16(d + 34) > 50)
        return 0;
    const int sub = vbdr_get16(d + 10), n = vbdr_get16(d + 12);
    if (sub == 0) return vbdr_spectrum_count(n) != 0 && len == VBDR_HEADER_BYTES + 4u * n;
    return sub == 1 && n == VBDR_IF && len == VBDR_HEADER_BYTES + 2u * n;
}

#endif
