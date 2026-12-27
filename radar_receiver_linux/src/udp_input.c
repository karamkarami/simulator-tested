/*
 * udp_input.c - reception of the DDC output over UDP (or from a record file)
 * and reassembly of the datagrams of every PRI.
 *
 * Datagram = 64-byte header + int16 (I, Q) pairs (little-endian):
 *    0  uint32 magic 0x52444443 ('RDDC')    4  uint32 pulse number
 *    8  uint32 scan number                  12 float  antenna azimuth [deg]
 *   16  uint16 packet index (0-based)       18 uint16 packet count
 *   20  uint16 number of channels           22 uint16 stagger index (1-based)
 *   24  uint32 samples per channel          28 uint32 first complex sample of this packet
 *   32  double PRI start time [s]           40 float  DDC sample rate [Hz]
 *   44  float  time of the first DDC sample 48 uint32 x4 short/long first/last sample
 *   64  int16  I, Q, I, Q, ... channel after channel
 *
 * TVR VBDR: two little-endian UDP datagrams per PRF, each with an 80-byte
 * header (see vbdr.h). Subchannel 0 contains I,Q pairs and subchannel 1
 * contains real IF samples for spectroscopy. Only the IQ samples go to the
 * radar processing chain. Either subchannel can arrive first.
 *
 * Record file: every datagram as [uint32 length (little-endian)][bytes]; it
 * is created (truncated) by udp_input_open.
 *
 * udp_input_next(timeout_ms): 0 does not wait (only the queued datagrams are
 * read), a negative timeout waits forever.
 *
 * Received samples are assembled in an internal buffer. When a PRI is
 * complete, that buffer is handed to the caller's PriData and the caller's
 * previous buffer becomes the new assembly buffer (no copy).
 */
#if defined(_WIN32)
#  ifndef _CRT_SECURE_NO_WARNINGS
#    define _CRT_SECURE_NO_WARNINGS
#  endif
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <winsock2.h>
#  include <ws2tcpip.h>
#else
#  ifndef _POSIX_C_SOURCE
#    define _POSIX_C_SOURCE 200809L
#  endif
#  include <arpa/inet.h>
#  include <errno.h>
#  include <fcntl.h>
#  include <netinet/in.h>
#  include <sys/select.h>
#  include <sys/socket.h>
#  include <sys/types.h>
#  include <unistd.h>
#endif

#include <math.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "radar_rx.h"
#include "vbdr.h"
#include "udp_dump.h"

#ifdef _WIN32
typedef SOCKET sock_t;
#  define BAD_SOCKET   INVALID_SOCKET
#  define close_socket closesocket
#else
typedef int sock_t;
#  define BAD_SOCKET   (-1)
#  define close_socket close
#endif

#define MAX_DATAGRAM    65536                  /* receive buffer per datagram          */
#define RCVBUF_BYTES    (32 << 20)             /* wanted socket receive buffer         */
#define FILE_BUF_BYTES  (1 << 20)              /* stdio buffer of record/replay files  */
/* After this many consecutive datagrams of older pulses the sender is assumed
 * to have been restarted (pulse numbers start again) and they are accepted. */
#define RESYNC_AFTER    64
/* Deadline check interval (datagrams) while data keeps arriving. */
#define DEADLINE_EVERY  64

enum { RECV_ERROR = -1, RECV_EMPTY = -2 };

typedef struct {
    uint32_t magic, pulse, scan;
    float    az;
    uint16_t pktIdx, pktCount, nCh, stagger;
    uint32_t nSamples, first;
    double   time;
    float    fs, t0;
    uint32_t idx[4];
    uint16_t nSpectrum, prfNumber, prevPrt_us, codeIndex, rfIndex;   /* TVR only */
} PacketHeader;

typedef struct { uint32_t first, end; } SampleRange;   /* exclusive end, complex samples */

struct UdpInput {
    sock_t       sock;           /* BAD_SOCKET in replay mode                       */
    FILE        *record;         /* may be NULL                                     */
    FILE        *replay;         /* NULL in network mode                            */
    UdpStats     stats;
    UdpDump     *dump;           /* optional per-PRI text writer                    */
#ifdef _WIN32
    int          wsaStarted;
#endif

    /* PRI being assembled */
    int          havePulse;      /* hdr.pulse holds the current pulse number        */
    int          active;         /* the current PRI is still being received         */
    PacketHeader hdr;            /* header of the first packet of the current PRI   */
    uint32_t     nReceived;      /* distinct packets received                       */
    uint64_t     bytesReceived;  /* payload bytes of the distinct packets           */
    uint64_t     priBytes;       /* expected payload bytes, including IF for TVR    */
    SampleRange *ranges;         /* RDDC sample coverage by packet index            */
    unsigned     rangeCap;
    int          olderRun;       /* consecutive datagrams of older pulse numbers    */
    int16_t     *buf;            /* assembly buffer                                 */
    size_t       bufCap;         /* allocated int16 values in buf                   */
    uint8_t      got[65536];     /* got[i] = 1 when packet i has been received      */
    int          format;         /* UDP_FORMAT_RDDC or UDP_FORMAT_VBDR              */
    uint8_t      dgram[MAX_DATAGRAM];
};

/* ------------------------------------------------------------------------ */
/* Small helpers                                                             */
/* ------------------------------------------------------------------------ */

static void set_err(char *err, size_t errLen, const char *fmt, ...)
{
    va_list ap;
    if (!err || errLen == 0)
        return;
    va_start(ap, fmt);
    vsnprintf(err, errLen, fmt, ap);
    va_end(ap);
}

static int last_socket_error(void)
{
#ifdef _WIN32
    return WSAGetLastError();
#else
    return errno;
#endif
}

static const char *socket_error_text(int code)
{
#ifdef _WIN32
    (void)code;
    return "winsock error";
#else
    return strerror(code);
#endif
}

static uint16_t get_u16(const uint8_t *p) { uint16_t v; memcpy(&v, p, sizeof v); return v; }
static uint32_t get_u32(const uint8_t *p) { uint32_t v; memcpy(&v, p, sizeof v); return v; }
static float    get_f32(const uint8_t *p) { float v;    memcpy(&v, p, sizeof v); return v; }
static double   get_f64(const uint8_t *p) { double v;   memcpy(&v, p, sizeof v); return v; }

/* Explicit little-endian length prefix of the record file. */
static void put_le32(uint8_t *p, uint32_t v)
{
    p[0] = (uint8_t)v;
    p[1] = (uint8_t)(v >> 8);
    p[2] = (uint8_t)(v >> 16);
    p[3] = (uint8_t)(v >> 24);
}

static uint32_t get_le32(const uint8_t *p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

/* ------------------------------------------------------------------------ */
/* Datagram parsing and PRI reassembly                                      */
/* ------------------------------------------------------------------------ */

static void parse_header(const uint8_t *d, PacketHeader *h)
{
    int i;
    h->magic    = get_u32(d + 0);
    h->pulse    = get_u32(d + 4);
    h->scan     = get_u32(d + 8);
    h->az       = get_f32(d + 12);
    h->pktIdx   = get_u16(d + 16);
    h->pktCount = get_u16(d + 18);
    h->nCh      = get_u16(d + 20);
    h->stagger  = get_u16(d + 22);
    h->nSamples = get_u32(d + 24);
    h->first    = get_u32(d + 28);
    h->time     = get_f64(d + 32);
    h->fs       = get_f32(d + 40);
    h->t0       = get_f32(d + 44);
    for (i = 0; i < 4; i++)
        h->idx[i] = get_u32(d + 48 + 4 * i);
}

/* Parses a datagram; returns 0 when it is foreign (bad magic, size or layout). */
static int parse_valid(const uint8_t *d, size_t len, PacketHeader *h)
{
    uint64_t payload, priBytes;
    if (len < RDDC_HEADER_BYTES)
        return 0;
    parse_header(d, h);
    payload = len - RDDC_HEADER_BYTES;
    if (h->magic != RDDC_MAGIC || !payload || payload % 4 != 0)
        return 0;
    if (h->pktCount == 0 || h->pktIdx >= h->pktCount || h->nCh == 0 || h->nSamples == 0)
        return 0;
    priBytes = (uint64_t)h->nSamples * h->nCh * 4;
    if (priBytes > RDDC_MAX_PRI_BYTES)
        return 0;
    return (uint64_t)h->first * 4 + payload <= priBytes;
}

/* Normalize TVR metadata to the same assembly layout as RDDC. The sample
 * count identifies the mode even when the IF packet arrives before IQ. */
static int parse_vbdr(const uint8_t *d, size_t len, PacketHeader *h)
{
    if (!vbdr_valid(d, len)) return 0;
    h->pulse = vbdr_get32(d);
    h->pktIdx = vbdr_get16(d + 10);
    h->pktCount = 2;
    h->nCh = 1;
    const int n = vbdr_get16(d + 12);
    h->nSamples = h->pktIdx == 0 ? n : (n == VBDR_DUAL_IF ? VBDR_DUAL_IQ : VBDR_SINGLE_IQ);
    h->nSpectrum = (uint16_t)vbdr_spectrum_count((int)h->nSamples);
    h->first = h->pktIdx == 0 ? 0 : h->nSamples;   /* store IF after the I,Q pairs */
    h->prfNumber = vbdr_get16(d + 16);
    h->az = (float)(vbdr_get16(d + 18) * (360.0 / 65536.0));
    h->prevPrt_us = vbdr_get16(d + 24);
    h->codeIndex = vbdr_get16(d + 32);
    h->rfIndex = vbdr_get16(d + 34);
    h->stagger = 1;                                 /* completed by vbdr_complete_pri() */
    return 1;
}

static int same_layout(const PacketHeader *a, const PacketHeader *b)
{
    if (!a->nSpectrum && (a->scan != b->scan || a->az != b->az || a->stagger != b->stagger ||
        a->time != b->time || a->fs != b->fs || a->t0 != b->t0 || memcmp(a->idx, b->idx, sizeof a->idx)))
        return 0;                                     /* conflicting RDDC header */
    if (a->nSpectrum && (a->prfNumber != b->prfNumber || a->az != b->az ||
        a->prevPrt_us != b->prevPrt_us || a->codeIndex != b->codeIndex || a->rfIndex != b->rfIndex))
        return 0;                                     /* conflicting TVR system parameters */
    return a->pktCount == b->pktCount && a->nSamples == b->nSamples && a->nCh == b->nCh;
}

/* Starts the reception of a new PRI. Returns 0 if its buffer cannot be allocated. */
static int start_pri(UdpInput *in, const PacketHeader *h)
{
    size_t need = (size_t)h->nSamples * h->nCh * 2 + h->nSpectrum;   /* int16 values */

    in->hdr = *h;
    in->havePulse = 1;
    in->active = 0;
    if (!h->nSpectrum && h->pktCount > in->rangeCap) {
        SampleRange *p = realloc(in->ranges, h->pktCount * sizeof *p);
        if (!p) {
            in->stats.prisIncomplete++;
            return 0;
        }
        in->ranges = p;
        in->rangeCap = h->pktCount;
    }
    if (need > in->bufCap) {
        int16_t *p = (int16_t *)realloc(in->buf, need * sizeof *p);
        if (!p) {
            in->stats.prisIncomplete++;   /* this PRI is lost */
            return 0;
        }
        in->buf = p;
        in->bufCap = need;
    }
    memset(in->got, 0, h->pktCount);
    in->nReceived = 0;
    in->bytesReceived = 0;
    in->priBytes = need * sizeof *in->buf;
    in->active = 1;
    return 1;
}

static void report_incomplete(UdpInput *in)
{
    if (in->dump)
        udp_dump_incomplete(in->dump, in->format, in->hdr.pulse, in->nReceived, in->hdr.pktCount, in->got);
}

/* NULL accepts the packet for assembly. Otherwise return its disposition
 * for the diagnostic record, without losing the raw datagram. */
static const char *check_pulse(UdpInput *in, const PacketHeader *h)
{
    int32_t age = in->havePulse ? (int32_t)(h->pulse - in->hdr.pulse) : 1;

    if (age < 0 && ++in->olderRun <= RESYNC_AFTER) {
        in->stats.foreign++;
        return "late";
    }
    if (age == 0) {
        in->olderRun = 0;
        if (!in->active)
            return "duplicate (already delivered or discarded)";
        if (!same_layout(&in->hdr, h)) {
            in->stats.foreign++;
            return "inconsistent header";
        }
        return in->got[h->pktIdx] ? "duplicate" : NULL;
    }
    /* newer pulse, or a long run of older ones (the sender was restarted) */
    in->olderRun = 0;
    if (in->active) {
        report_incomplete(in);
        in->stats.prisIncomplete++;
    }
    return start_pri(in, h) ? NULL : "rejected (out of memory)";
}

/* Fills 'pri' with the completed PRI and swaps the sample buffers. */
static void deliver(UdpInput *in, PriData *pri)
{
    const PacketHeader *h = &in->hdr;
    int16_t *oldIq = pri->iq;
    size_t oldCap = pri->capacity;

    pri->pulseNumber  = h->pulse;
    pri->scanNumber   = h->scan;
    pri->az_deg       = h->az;
    pri->staggerIndex = h->stagger;
    pri->time_s       = h->time;
    pri->ddcFs_Hz     = h->fs;
    pri->ddcT0_s      = h->t0;
    pri->shortIdx[0]  = h->idx[0];
    pri->shortIdx[1]  = h->idx[1];
    pri->longIdx[0]   = h->idx[2];
    pri->longIdx[1]   = h->idx[3];
    pri->nSamples     = (int)h->nSamples;
    pri->nCh          = (int)h->nCh;
    pri->format       = in->format;
    pri->prfNumber    = h->prfNumber;
    pri->prevPrt_s    = h->prevPrt_us * 1e-6;
    pri->curPrt_s     = 0;
    pri->codeIndex    = h->codeIndex;
    pri->rfIndex      = h->rfIndex;
    pri->nSpectrum    = h->nSpectrum;
    pri->spectrum     = h->nSpectrum ? in->buf + 2 * h->nSamples : NULL;
    pri->iq           = in->buf;
    pri->capacity     = in->bufCap;

    in->buf = oldIq;               /* reused (and grown if needed) for the next PRI */
    in->bufCap = oldIq ? oldCap : 0;
    in->stats.prisComplete++;
}

static int by_first_sample(const void *a, const void *b)
{
    uint32_t x = ((const SampleRange *)a)->first, y = ((const SampleRange *)b)->first;
    return (x > y) - (x < y);
}

/* Equal byte totals can conceal a gap and an overlap of the same size.
 * The sender normally numbers packets in sample order regardless of their
 * arrival order. Only sort if the numbering itself is out of order. */
static int covers_pri(SampleRange *ranges, unsigned count)
{
    for (unsigned i = 1; i < count; ++i) {
        if (ranges[i].first < ranges[i - 1].first) {
            qsort(ranges, count, sizeof *ranges, by_first_sample);
            break;
        }
    }
    if (ranges[0].first != 0) return 0;
    for (unsigned i = 1; i < count; ++i)
        if (ranges[i].first != ranges[i - 1].end) return 0;
    return 1;   /* caller checked total size and bounds */
}

/* Stores the payload of a packet of the current PRI. Returns 1 when the PRI
 * is complete and has been delivered in 'pri'. */
static int add_packet(UdpInput *in, const PacketHeader *h, size_t len, PriData *pri)
{
    const int tvr = in->format == UDP_FORMAT_VBDR;
    size_t payload = len - (tvr ? VBDR_HEADER_BYTES : RDDC_HEADER_BYTES);

    in->got[h->pktIdx] = 1;
    int16_t *out = in->buf + 2 * (size_t)h->first;
    if (tvr) {
        const uint8_t *p = in->dgram + VBDR_HEADER_BYTES;
        for (size_t k = 0; k < payload / 2; k++) out[k] = (int16_t)vbdr_get16(p + 2 * k);
    } else {
        in->ranges[h->pktIdx].first = h->first;
        in->ranges[h->pktIdx].end = h->first + (uint32_t)(payload / 4);
        memcpy(out, in->dgram + RDDC_HEADER_BYTES, payload);
    }
    in->nReceived++;
    in->bytesReceived += payload;
    if (in->nReceived < in->hdr.pktCount)
        return 0;

    in->active = 0;
    if (in->bytesReceived != in->priBytes || (!tvr && !covers_pri(in->ranges, in->nReceived))) {
        in->stats.prisIncomplete++;
        return 0;
    }
    deliver(in, pri);
    return 1;
}

/* ------------------------------------------------------------------------ */
/* Recording and dispatch                                                    */
/* ------------------------------------------------------------------------ */

static void record_datagram(UdpInput *in, size_t len)
{
    uint8_t prefix[4];
    if (!in->record)
        return;
    put_le32(prefix, (uint32_t)len);
    if (fwrite(prefix, 1, 4, in->record) != 4 || fwrite(in->dgram, 1, len, in->record) != len) {
        fprintf(stderr, "udp_input: write error on the record file, recording stopped\n");
        fclose(in->record);
        in->record = NULL;
    }
}

/* Handles the datagram in in->dgram. Returns 1 when a PRI was delivered. */
static int handle_datagram(UdpInput *in, size_t len, PriData *pri)
{
    PacketHeader h = {0};

    in->stats.datagrams++;
    record_datagram(in, len);
    const int valid = in->format == UDP_FORMAT_VBDR ? parse_vbdr(in->dgram, len, &h)
                                                     : parse_valid(in->dgram, len, &h);
    int delivered = 0;
    DumpEvent event = in->active ? DUMP_UNRELATED : DUMP_PACKET;
    const char *status = "rejected";
    if (!valid) {
        in->stats.foreign++;
    } else {
        status = check_pulse(in, &h);
        if (!status) {
            delivered = add_packet(in, &h, len, pri);
            event = in->active ? DUMP_PACKET : DUMP_PRI_END;
            status = delivered ? "complete" : in->active ? "accepted" : "incomplete (gap or overlap in sample ranges)";
        }
    }
    if (in->dump)
        udp_dump_packet(in->dump, in->format, in->dgram, len, in->stats.datagrams, status, event);
    return delivered;
}

/* ------------------------------------------------------------------------ */
/* Network                                                                   */
/* ------------------------------------------------------------------------ */

static void set_receive_buffer(sock_t s)
{
    int want = RCVBUF_BYTES, got = 0, forced = 0;
    socklen_t len = (socklen_t)sizeof got;

#ifdef SO_RCVBUFFORCE
    /* Linux: exceeds net.core.rmem_max when the process has CAP_NET_ADMIN */
    forced = setsockopt(s, SOL_SOCKET, SO_RCVBUFFORCE, &want, sizeof want) == 0;
#endif
    if (!forced)
        setsockopt(s, SOL_SOCKET, SO_RCVBUF, (const char *)&want, (socklen_t)sizeof want);

    if (getsockopt(s, SOL_SOCKET, SO_RCVBUF, (char *)&got, &len) != 0)
        return;
#ifdef __linux__
    got /= 2;                     /* Linux reports twice the size it was given */
#endif
    if (got < want)
        fprintf(stderr, "udp_input: warning: UDP receive buffer is %d KB instead of %d KB, "
                        "packets may be lost (Linux: sysctl -w net.core.rmem_max=%d)\n",
                got / 1024, want / 1024, want);
}

static int set_nonblocking(sock_t s)
{
#ifdef _WIN32
    u_long on = 1;
    return ioctlsocket(s, FIONBIO, &on) == 0;
#else
    int flags = fcntl(s, F_GETFL, 0);
    return flags >= 0 && fcntl(s, F_SETFL, flags | O_NONBLOCK) == 0;
#endif
}

static int open_socket(UdpInput *in, int port, char *err, size_t errLen)
{
    struct sockaddr_in addr;

#ifdef _WIN32
    WSADATA wsa;
    if (WSAStartup(MAKEWORD(2, 2), &wsa) != 0) {
        set_err(err, errLen, "WSAStartup failed");
        return 0;
    }
    in->wsaStarted = 1;
#endif
    in->sock = socket(AF_INET, SOCK_DGRAM, IPPROTO_UDP);
    if (in->sock == BAD_SOCKET) {
        int e = last_socket_error();
        set_err(err, errLen, "socket(): %s (%d)", socket_error_text(e), e);
        return 0;
    }
#ifndef _WIN32
    if (in->sock >= FD_SETSIZE) {
        set_err(err, errLen, "socket descriptor %d too large for select()", in->sock);
        return 0;
    }
#endif
    set_receive_buffer(in->sock);

    memset(&addr, 0, sizeof addr);
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_ANY);
    addr.sin_port = htons((uint16_t)port);
    if (bind(in->sock, (struct sockaddr *)&addr, (socklen_t)sizeof addr) != 0) {
        int e = last_socket_error();
        set_err(err, errLen, "bind() to UDP port %d: %s (%d)", port, socket_error_text(e), e);
        return 0;
    }
    if (!set_nonblocking(in->sock)) {
        set_err(err, errLen, "cannot make the UDP socket non-blocking");
        return 0;
    }
    return 1;
}

/* Reads one datagram into in->dgram without waiting. Returns its length,
 * RECV_EMPTY when none is queued or RECV_ERROR. */
static long recv_datagram(UdpInput *in)
{
    for (;;) {
#ifdef _WIN32
        int n = recv(in->sock, (char *)in->dgram, MAX_DATAGRAM, 0);
        int e;
        if (n >= 0)
            return n;
        e = WSAGetLastError();
        if (e == WSAEWOULDBLOCK)
            return RECV_EMPTY;
        if (e == WSAEMSGSIZE) {          /* truncated datagram: not ours */
            in->stats.datagrams++;
            in->stats.foreign++;
            continue;
        }
        if (e == WSAECONNRESET || e == WSAEINTR)
            continue;
        return RECV_ERROR;
#else
        ssize_t n = recv(in->sock, in->dgram, MAX_DATAGRAM, 0);
        if (n >= 0)
            return (long)n;
        if (errno == EAGAIN || errno == EWOULDBLOCK)
            return RECV_EMPTY;
        if (errno == EINTR || errno == ECONNREFUSED)
            continue;
        return RECV_ERROR;
#endif
    }
}

/* Waits until the socket is readable. ms < 0 waits forever.
 * Returns 1 when readable (or interrupted), 0 on timeout, -1 on error. */
static int wait_readable(sock_t s, double ms)
{
    fd_set set;
    struct timeval tv, *ptv = NULL;
    int r;

    FD_ZERO(&set);
    FD_SET(s, &set);
    if (ms >= 0) {
        long sec = (long)(ms / 1000.0);
        tv.tv_sec = sec;
        tv.tv_usec = (long)((ms - 1000.0 * (double)sec) * 1000.0);
        ptv = &tv;
    }
#ifdef _WIN32
    r = select(0, &set, NULL, NULL, ptv);
    if (r == SOCKET_ERROR)
        return WSAGetLastError() == WSAEINTR ? 1 : -1;
#else
    r = select(s + 1, &set, NULL, NULL, ptv);
    if (r < 0)
        return errno == EINTR ? 1 : -1;
#endif
    return r > 0 ? 1 : 0;
}

static int next_from_network(UdpInput *in, PriData *pri, int timeout_ms)
{
    double deadline = now_seconds() + 1e-3 * timeout_ms;
    unsigned handled = 0;

    for (;;) {
        long n = recv_datagram(in);
        if (n == RECV_ERROR)
            return -1;
        if (n == RECV_EMPTY) {
            double left_ms = timeout_ms < 0 ? -1.0 : 1e3 * (deadline - now_seconds());
            int r;
            if (timeout_ms >= 0 && left_ms <= 0)
                return 0;
            r = wait_readable(in->sock, left_ms);
            if (r < 0)
                return -1;
            /* readable, or select() timed out: the deadline is checked again
             * above, so an early wake-up (Windows timer ticks) waits on */
            continue;
        }
        if (handle_datagram(in, (size_t)n, pri))
            return 1;
        /* keep the timeout even when foreign datagrams keep arriving */
        if (timeout_ms >= 0 && ++handled % DEADLINE_EVERY == 0 && now_seconds() >= deadline)
            return 0;
    }
}

/* ------------------------------------------------------------------------ */
/* Replay                                                                    */
/* ------------------------------------------------------------------------ */

/* Reads the next datagram of the replay file into in->dgram. Returns its
 * length, or -1 at the end of the file (or when the file is corrupted). */
static long read_replay(UdpInput *in)
{
    uint8_t prefix[4];
    uint32_t len;

    if (fread(prefix, 1, 4, in->replay) != 4)
        return -1;
    len = get_le32(prefix);
    if (len > MAX_DATAGRAM)
        return -1;
    if (len > 0 && fread(in->dgram, 1, len, in->replay) != len)
        return -1;
    return (long)len;
}

static int next_from_replay(UdpInput *in, PriData *pri)
{
    for (;;) {
        long n = read_replay(in);
        if (n < 0) {
            if (in->active) {   /* the last PRI never completed */
                report_incomplete(in);
                in->stats.prisIncomplete++;
                in->active = 0;
            }
            return -1;
        }
        if (handle_datagram(in, (size_t)n, pri))
            return 1;
    }
}

/* ------------------------------------------------------------------------ */
/* Public functions                                                          */
/* ------------------------------------------------------------------------ */

UdpInput *udp_input_open(int port, const char *recordPath, const char *replayPath, char *err, size_t errLen)
{
    UdpInput *in;

    set_err(err, errLen, "%s", "");
    if (!replayPath && (port < 0 || port > 65535)) {
        set_err(err, errLen, "invalid UDP port %d", port);
        return NULL;
    }
    if (recordPath && replayPath && strcmp(recordPath, replayPath) == 0) {
        set_err(err, errLen, "the record and the replay file must differ");
        return NULL;
    }
    in = (UdpInput *)calloc(1, sizeof *in);
    if (!in) {
        set_err(err, errLen, "out of memory");
        return NULL;
    }
    in->sock = BAD_SOCKET;

    if (replayPath) {
        in->replay = fopen(replayPath, "rb");
        if (!in->replay) {
            set_err(err, errLen, "cannot open the replay file '%s'", replayPath);
            goto fail;
        }
        setvbuf(in->replay, NULL, _IOFBF, FILE_BUF_BYTES);
    } else if (!open_socket(in, port, err, errLen)) {
        goto fail;
    }

    if (recordPath) {
        in->record = fopen(recordPath, "wb");
        if (!in->record) {
            set_err(err, errLen, "cannot create the record file '%s'", recordPath);
            goto fail;
        }
        setvbuf(in->record, NULL, _IOFBF, FILE_BUF_BYTES);
    }
    return in;

fail:
    udp_input_close(in);
    return NULL;
}

int udp_input_next(UdpInput *in, PriData *pri, int timeout_ms)
{
    if (!in || !pri)
        return -1;
    if (in->replay)
        return next_from_replay(in, pri);
    return next_from_network(in, pri, timeout_ms);
}

void udp_input_stats(const UdpInput *in, UdpStats *stats)
{
    if (!stats)
        return;
    if (in)
        *stats = in->stats;
    else
        memset(stats, 0, sizeof *stats);
}

void udp_input_close(UdpInput *in)
{
    if (!in)
        return;
    if (in->sock != BAD_SOCKET)
        close_socket(in->sock);
#ifdef _WIN32
    if (in->wsaStarted)
        WSACleanup();
#endif
    if (in->record)
        fclose(in->record);
    if (in->replay)
        fclose(in->replay);
    if (in->active) report_incomplete(in);
    udp_dump_close(in->dump);
    free(in->ranges);
    free(in->buf);
    free(in);
}

void udp_input_set_format(UdpInput *in, int format)
{
    if (in) in->format = format == UDP_FORMAT_VBDR ? UDP_FORMAT_VBDR : UDP_FORMAT_RDDC;
}

const char *udp_input_set_dump(UdpInput *in, const char *folder, char *err, size_t errLen)
{
    return udp_input_set_dump_limit(in, folder, -1, err, errLen);
}

const char *udp_input_set_dump_limit(UdpInput *in, const char *folder, int maxPris, char *err, size_t errLen)
{
    set_err(err, errLen, "%s", "");
    if (maxPris < -1) {
        set_err(err, errLen, "UDP text capture limit must be -1 or a nonnegative integer");
        return NULL;
    }
    if (!in || in->dump || in->stats.datagrams) {
        set_err(err, errLen, "capture must be enabled once, before reading UDP");
        return NULL;
    }
    if (!maxPris) return NULL;
    return udp_dump_open(&in->dump, folder, maxPris, err, err ? errLen : 0);
}

void pri_data_free(PriData *pri)
{
    if (!pri)
        return;
    free(pri->iq);
    memset(pri, 0, sizeof *pri);
}

/* ------------------------------------------------------------------------ */
/* VBDR: the fields of a PRI the stream does not carry                       */
/* ------------------------------------------------------------------------ */

/* Stagger position (1-based) of a PRT: the expected next position when it fits, else the closest
 * PRI of the sequence (within 1 us: the PRT is sent in whole us); 'expected' when none fits. */
static int stagger_of(const double *seq, int n, double prt, int expected)
{
    const double tol = 1.0e-6;
    if (expected >= 1 && expected <= n && fabs(seq[expected - 1] - prt) <= tol) return expected;
    int best = 0;
    double bestErr = tol;
    for (int k = 0; k < n; k++) {
        const double e = fabs(seq[k] - prt);
        if (e <= bestErr) { bestErr = e; best = k + 1; if (e == 0) break; }
    }
    return best ? best : expected;
}

int vbdr_matches_config(const RadarConfig *cfg, const PriData *pri)
{
    /* During a board change the queue can still contain the previous mode.
     * TVR has no per-frame receive windows, so using the new ones would
     * silently mislabel these samples in the DDC log and on the display. */
    if (pri->nSamples != cfg->nDdc) return 0;
    for (int i = 0; i < N_PULSES; ++i) {
        const PulseConfig *p = &cfg->pulse[i];
        if (!p->enable) continue;
        if (p->fc_Hz > 0 && fabs(p->fc_Hz - (150.0 + pri->rfIndex) * 1e6) > 0.5) return 0;
        if (cfg->codeIndex[i] > 0 && cfg->codeIndex[i] != pri->codeIndex + 1) return 0;
    }
    return 1;
}

void vbdr_complete_pri(VbdrTiming *st, const RadarConfig *cfg, PriData *pri)
{
    /* layout of the DDC record (the configuration of the mode) */
    pri->ddcFs_Hz = (float)cfg->fsOut_Hz;
    pri->ddcT0_s = (float)cfg->ddcT0_s;
    const PulseConfig *ps = &cfg->pulse[PULSE_SHORT], *pl = &cfg->pulse[PULSE_LONG];
    pri->shortIdx[0] = ps->enable && ps->rxCount > 0 ? (uint32_t)ps->rxFirst + 1 : 0;
    pri->shortIdx[1] = ps->enable && ps->rxCount > 0 ? (uint32_t)(ps->rxFirst + ps->rxCount) : 0;
    pri->longIdx[0]  = pl->enable && pl->rxCount > 0 ? (uint32_t)pl->rxFirst + 1 : 0;
    pri->longIdx[1]  = pl->enable && pl->rxCount > 0 ? (uint32_t)(pl->rxFirst + pl->rxCount) : 0;

    const int32_t gap = st->have ? (int32_t)(pri->pulseNumber - st->lastStream) : 1;
    const int nSeq = cfg->nPriSequence;
    const double meanPrt = cfg->meanPri_s > 0 ? cfg->meanPri_s : pri->prevPrt_s;
    const int wrap = st->have && pri->az_deg < st->lastAz_deg - 180.0f;

    /* TVR carries only the previous PRT. Advance that position in the
     * configured sequence. Test / reserved words never contain a current PRT. */
    int stagger = 1;
    pri->curPrt_s = meanPrt;
    if (cfg->scan2scan && cfg->nPrf > 0) {
        stagger = st->have && st->lastStagger <= cfg->nPrf ? st->lastStagger : 1;
        double bestErr = 1.0e-6;
        for (int j = 0; j < cfg->nPrf; j++) {
            const double e = fabs(cfg->prf[j].pri_s - pri->prevPrt_s);
            if (e <= bestErr) { bestErr = e; stagger = j + 1; }
        }
        if (wrap) stagger = stagger % cfg->nPrf + 1;
        pri->curPrt_s = cfg->prf[stagger - 1].pri_s;
    } else if (cfg->staggered && nSeq > 1) {
        if (st->have && gap > 0) {
            const int expectedPrev = (int)((st->lastStagger - 1 + (int64_t)gap - 1) % nSeq) + 1;
            stagger = stagger_of(cfg->priSequence_s, nSeq, pri->prevPrt_s, expectedPrev) % nSeq + 1;
        } else if (pri->pulseNumber > 1) {
            /* The simulator numbers frames from 1. On frame 1 the previous
             * PRT is unavailable and may repeat the first one. */
            const int expectedPrev = (int)((pri->pulseNumber - 2) % (uint32_t)nSeq) + 1;
            stagger = stagger_of(cfg->priSequence_s, nSeq, pri->prevPrt_s, expectedPrev) % nSeq + 1;
        }
        pri->curPrt_s = cfg->priSequence_s[stagger - 1];
    }
    pri->staggerIndex = (uint16_t)stagger;

    /* PRI start time: the sum of the PRTs (the first PRI at 0) */
    double t = 0;
    if (st->have) {
        if (gap == 1) {
            t = st->lastTime_s + (pri->prevPrt_s > 0 ? pri->prevPrt_s : st->lastCurPrt_s);
        } else if (gap > 1) {
            /* the last PRI lasted lastCurPrt; the PRIs that never arrived (all but the one just before
             * this, which lasted prevPrt) are estimated: the stagger sequence or the last PRT */
            t = st->lastTime_s + st->lastCurPrt_s;
            const int64_t nUnknown = (int64_t)gap - 2;
            if (cfg->staggered && nSeq > 1 && nUnknown < 1000000) {
                for (int64_t j = 1; j <= nUnknown; j++) t += cfg->priSequence_s[(st->lastStagger - 1 + j) % nSeq];
            } else {
                t += (double)nUnknown * (cfg->staggered ? meanPrt : st->lastCurPrt_s);
            }
            t += pri->prevPrt_s > 0 ? pri->prevPrt_s : st->lastCurPrt_s;
            st->missing += (uint64_t)(gap - 1);
        } else {                                             /* older stream number: the sender restarted */
            t = st->lastTime_s + st->lastCurPrt_s;
        }
    }
    pri->time_s = t;

    /* scan number from the azimuth wrap */
    if (!st->have) st->scan = 1;
    else if (wrap) st->scan++;
    pri->scanNumber = st->scan;

    st->have = 1;
    st->lastStream = pri->pulseNumber;
    st->lastTime_s = t;
    st->lastCurPrt_s = pri->curPrt_s > 0 ? pri->curPrt_s : meanPrt;
    st->lastAz_deg = pri->az_deg;
    st->lastStagger = pri->staggerIndex;
}
