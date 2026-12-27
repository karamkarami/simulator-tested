/* Human-readable diagnostics for the UDP payload, before PRI reassembly. */
#include "udp_dump_format.h"
#include "radar_rx.h"
#include "vbdr.h"

#include <string.h>

/* Hex is the largest part of the dump. Write whole blocks of rows at once. */
static void raw_bytes(FILE *f, const uint8_t *d, size_t len)
{
    static const char digits[] = "0123456789ABCDEF";
    enum { ROW_BYTES = 16, ROW_CHARS = 10 + 3 * ROW_BYTES };
    char block[64 * ROW_CHARS];
    char *p = block;
    fputs("Raw bytes (hex, zero-based offsets)\n", f);
    for (size_t offset = 0; offset < len; offset += ROW_BYTES) {
        const size_t count = len - offset < ROW_BYTES ? len - offset : ROW_BYTES;
        for (int shift = 28; shift >= 0; shift -= 4)
            *p++ = digits[(offset >> shift) & 15];
        *p++ = ' ';
        for (size_t i = 0; i < count; ++i) {
            unsigned b = d[offset + i];
            *p++ = ' ';
            *p++ = digits[b >> 4];
            *p++ = digits[b & 15];
        }
        *p++ = '\n';
        if (p == block + sizeof block) {
            if (fwrite(block, 1, sizeof block, f) != sizeof block) return;
            p = block;
        }
    }
    if (p != block) fwrite(block, 1, (size_t)(p - block), f);
}

/* Never use a count from the wire to decide how many bytes to read. */
static void preview(FILE *f, const uint8_t *p, size_t bytes, unsigned first, int isIF)
{
    const unsigned stride = isIF ? 2 : 4;
    const unsigned count = (unsigned)(bytes / stride);
    const unsigned shown = count < 8 ? count : 8;
    fprintf(f, "Payload: %u bytes, %u complete %s samples, showing %u (signed int16, zero-based)\n",
            (unsigned)bytes, count, isIF ? "IF" : "IQ", shown);
    for (unsigned i = 0; i < shown; ++i, p += stride) {
        const unsigned long long index = (unsigned long long)first + i;
        const int value = (int16_t)vbdr_get16(p);
        if (isIF)
            fprintf(f, "  [%llu] IF=%d\n", index, value);
        else
            fprintf(f, "  [%llu] I=%d Q=%d\n", index, value, (int16_t)vbdr_get16(p + 2));
    }
}

static float read_f32(const uint8_t *p)
{
    uint32_t bits = vbdr_get32(p);
    float value;
    memcpy(&value, &bits, sizeof value);
    return value;
}

static double read_f64(const uint8_t *p)
{
    uint64_t bits = vbdr_get32(p) | (uint64_t)vbdr_get32(p + 4) << 32;
    double value;
    memcpy(&value, &bits, sizeof value);
    return value;
}

/* Decode even a partial header up to the last complete field. */
static void rddc(FILE *f, const uint8_t *d, size_t len)
{
    if (len < 4) return;
    const unsigned magic = vbdr_get32(d);
    fprintf(f, "  00  magic=0x%08X\n", magic);
    if (magic != RDDC_MAGIC)
        fprintf(f, "ERROR: magic=0x%08X expected=0x%08X\n", magic, RDDC_MAGIC);
    if (len < 8) return;
    fprintf(f, "  04  pulseNumber=%u\n", (unsigned)vbdr_get32(d + 4));
    if (len < 12) return;
    fprintf(f, "  08  scanNumber=%u\n", (unsigned)vbdr_get32(d + 8));
    if (len < 16) return;
    fprintf(f, "  12  antennaAz_deg=%.9g\n", read_f32(d + 12));
    if (len < 18) return;
    const unsigned packet = vbdr_get16(d + 16);
    fprintf(f, "  16  packetIndex=%u (zero-based)\n", packet);
    if (len < 20) return;
    const unsigned count = vbdr_get16(d + 18);
    fprintf(f, "  18  packetCount=%u\n", count);
    if (!count)
        fputs("ERROR: packetCount=0 expected>=1\n", f);
    else if (packet >= count)
        fprintf(f, "ERROR: packetIndex=%u expected<%u\n", packet, count);
    if (len < 22) return;
    const unsigned channels = vbdr_get16(d + 20);
    fprintf(f, "  20  nChannels=%u\n", channels);
    if (!channels) fputs("ERROR: nChannels=0 expected>=1\n", f);
    if (len < 24) return;
    fprintf(f, "  22  staggerIndex=%u\n", (unsigned)vbdr_get16(d + 22));
    if (len < 28) return;
    const unsigned samples = vbdr_get32(d + 24);
    fprintf(f, "  24  nSamples=%u (per channel)\n", samples);
    if (!samples) fputs("ERROR: nSamples=0 expected>=1\n", f);
    const unsigned long long priBytes = 4ull * samples * channels;
    if (priBytes > RDDC_MAX_PRI_BYTES)
        fprintf(f, "ERROR: PRI payload bytes=%llu expected<=%llu\n",
                priBytes, (unsigned long long)RDDC_MAX_PRI_BYTES);
    if (len < 32) return;
    const unsigned first = vbdr_get32(d + 28);
    fprintf(f, "  28  firstSample=%u (zero-based, channel after channel)\n", first);
    if (len < 40) return;
    fprintf(f, "  32  time_s=%.17g\n", read_f64(d + 32));
    if (len < 44) return;
    fprintf(f, "  40  ddcFs_Hz=%.9g\n", read_f32(d + 40));
    if (len < 48) return;
    fprintf(f, "  44  ddcT0_s=%.9g\n", read_f32(d + 44));
    static const char *const names[] = {"shortFirst", "shortLast", "longFirst", "longLast"};
    for (unsigned i = 0; i < 4; ++i) {
        const unsigned offset = 48 + 4 * i;
        if (len < offset + 4) return;
        fprintf(f, "  %02u  %s=%u (one-based)\n", offset, names[i], (unsigned)vbdr_get32(d + offset));
    }

    const size_t payload = len - RDDC_HEADER_BYTES;
    if (!payload) fputs("ERROR: empty IQ payload\n", f);
    if (payload % 4)
        fprintf(f, "ERROR: payload bytes=%u expected a multiple of 4\n", (unsigned)payload);
    if (4ull * first + payload > priBytes)
        fprintf(f, "ERROR: payload end byte (exclusive)=%llu expected<=%llu\n",
                4ull * first + payload, priBytes);
    preview(f, d + RDDC_HEADER_BYTES, payload, first, 0);
}

static void vbdr(FILE *f, const uint8_t *d, size_t len)
{
    if (len < 4) return;
    fprintf(f, "  00  frameNumber=%u\n", (unsigned)vbdr_get32(d));
    for (unsigned offset = 4; offset <= 6; offset += 2) {
        if (len < offset + 2) return;
        fprintf(f, "  %02u  test=0x%04X\n", offset, (unsigned)vbdr_get16(d + offset));
    }
    if (len < 10) return;
    const unsigned channel = vbdr_get16(d + 8);
    fprintf(f, "  08  channel=%u\n", channel);
    if (channel != 1) fprintf(f, "ERROR: channel=%u expected=1\n", channel);
    if (len < 12) return;
    const unsigned sub = vbdr_get16(d + 10);
    fprintf(f, "  10  subchannel=%u (%s)\n", sub, sub == 0 ? "IQ" : sub == 1 ? "IF" : "unknown");
    if (sub > 1) fprintf(f, "ERROR: subchannel=%u expected=0 or 1\n", sub);
    if (len < 14) return;
    const unsigned samples = vbdr_get16(d + 12);
    fprintf(f, "  12  sampleCount=%u\n", samples);
    if (sub <= 1) {
        const unsigned dual = sub ? VBDR_DUAL_IF : VBDR_DUAL_IQ;
        const unsigned single = sub ? VBDR_SINGLE_IF : VBDR_SINGLE_IQ;
        if (samples != dual && samples != single)
            fprintf(f, "ERROR: sampleCount=%u expected=%u or %u\n", samples, dual, single);
        else
            fprintf(f, "      mode=%d (from sample count)\n", samples == single);
        const unsigned expected = VBDR_HEADER_BYTES + samples * (sub ? 2 : 4);
        if (len != expected)
            fprintf(f, "ERROR: datagram bytes=%u expected=%u from sampleCount\n", (unsigned)len, expected);
    }
    if (len < 16) return;
    const unsigned total = vbdr_get16(d + 14);
    fprintf(f, "  14  totalBytes=%u\n", total);
    if (total != len) fprintf(f, "ERROR: totalBytes=%u expected=%u\n", total, (unsigned)len);
    if (len < 18) return;
    fprintf(f, "  16  prfNumber=%u\n", (unsigned)vbdr_get16(d + 16));
    if (len < 20) return;
    const unsigned az = vbdr_get16(d + 18);
    fprintf(f, "  18  azimuthRaw=%u antennaAz_deg=%.9g\n", az, az * (360.0 / 65536.0));
    if (len < 22) return;
    fprintf(f, "  20  test=0x%04X\n", (unsigned)vbdr_get16(d + 20));
    if (len < 24) return;
    const unsigned marker = vbdr_get16(d + 22);
    fprintf(f, "  22  marker=0x%04X\n", marker);
    if (marker != 0x5555) fprintf(f, "ERROR: marker=0x%04X expected=0x5555\n", marker);
    if (len < 26) return;
    fprintf(f, "  24  prevPrt_us=%u\n", (unsigned)vbdr_get16(d + 24));
    for (unsigned offset = 26; offset <= 30; offset += 2) {
        if (len < offset + 2) return;
        fprintf(f, "  %02u  test=0x%04X\n", offset, (unsigned)vbdr_get16(d + offset));
    }
    if (len < 34) return;
    const unsigned code = vbdr_get16(d + 32);
    fprintf(f, "  32  codeIndex=%u\n", code);
    if (code > 3) fprintf(f, "ERROR: codeIndex=%u expected=0..3\n", code);
    if (len < 36) return;
    const unsigned rf = vbdr_get16(d + 34);
    fprintf(f, "  34  rfIndex=%u\n", rf);
    if (rf > 50) fprintf(f, "ERROR: rfIndex=%u expected=0..50\n", rf);
    if (len < VBDR_HEADER_BYTES) return;
    fputs("  36-79  reserved (see raw bytes)\n", f);
    if (sub <= 1)
        preview(f, d + VBDR_HEADER_BYTES, len - VBDR_HEADER_BYTES, 0, sub == 1);
}

void udp_dump_format(FILE *f, int format, const uint8_t *d, size_t len,
                     uint64_t sequence, const char *status)
{
    const int isVbdr = format == UDP_FORMAT_VBDR;
    const unsigned header = isVbdr ? VBDR_HEADER_BYTES : RDDC_HEADER_BYTES;
    fprintf(f, "Datagram sequence=%llu protocol=%s bytes=%u status=%s\n",
            (unsigned long long)sequence, isVbdr ? "VBDR" : "RDDC", (unsigned)len, status);
    fprintf(f, "Header (%u bytes, little-endian, decimal byte offsets)\n", header);
    if (len < header)
        fprintf(f, "ERROR: truncated header: bytes=%u expected>=%u\n", (unsigned)len, header);
    if (isVbdr) vbdr(f, d, len);
    else rddc(f, d, len);
    raw_bytes(f, d, len);
    fputc('\n', f);
}
