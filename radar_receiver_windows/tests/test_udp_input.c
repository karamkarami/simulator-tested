/*
 * test_udp_input.c - test of the UDP input (udp_input.c) and of now_seconds().
 *
 * Network part: the input is opened on a free localhost port with a record
 * file and datagrams are sent from a second UDP socket of this program:
 *   - PRI A complete (packets shuffled, one duplicated, one late duplicate),
 *   - PRI B with a missing packet (dropped when PRI C starts),
 *   - PRI C complete (shuffled, one duplicated), with another layout,
 *   - foreign datagrams (bad size, magic, layout, older pulse number),
 *   - a restarted sender (pulse numbers start again from 1).
 * Replay part: the record file is replayed and must give the same PRIs and
 * statistics, then -1. Fuzz part: random datagrams are replayed (no crash).
 * VBDR: both TVR modes over loopback and replay. Check the two subchannels,
 * header validation, frame loss and counter wrap, duplicates and timing.
 *
 * Prints PASS or FAIL and returns 0 on success.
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
#  include <direct.h>
#  define rmdir _rmdir
typedef SOCKET sock_t;
#  define BAD_SOCKET   INVALID_SOCKET
#  define close_socket closesocket
#else
#  ifndef _POSIX_C_SOURCE
#    define _POSIX_C_SOURCE 200809L
#  endif
#  include <arpa/inet.h>
#  include <netinet/in.h>
#  include <sys/socket.h>
#  include <unistd.h>
typedef int sock_t;
#  define BAD_SOCKET   (-1)
#  define close_socket close
#endif

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "radar_rx.h"

#define RECORD_FILE "test_udp_input.rec"
#define FUZZ_FILE   "test_udp_input_fuzz.rec"
#define VBDR_FILE   "test_udp_input_vbdr.rec"
#define MAGIC       0x52444443u
#define RESYNC_RUN  64          /* RESYNC_AFTER of udp_input.c */

static int g_failures = 0;

#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);           \
            g_failures++;                                                    \
        }                                                                    \
    } while (0)

/* Description of a test PRI. */
typedef struct {
    uint32_t pulse, scan;
    float    az;
    uint16_t nCh, stagger;
    uint32_t nSamples;
    double   time;
    float    fs, t0;
    uint32_t idx[4];
    uint32_t perPacket;          /* payload bytes per packet (multiple of 4) */
} TestPri;

/* ------------------------------------------------------------------------ */
/* Datagram construction                                                    */
/* ------------------------------------------------------------------------ */

static uint32_t g_rand = 12345u;
static uint32_t rnd(void)
{
    g_rand = g_rand * 1664525u + 1013904223u;
    return g_rand >> 8;
}

/* Deterministic sample value (I: q = 0, Q: q = 1), covering the int16 range. */
static int16_t sample_value(const TestPri *p, uint32_t ch, uint32_t n, uint32_t q)
{
    uint32_t x = p->pulse * 2654435761u ^ (ch * 40503u + n * 2u + q) * 2246822519u;
    x ^= x >> 15;
    x *= 0x2C1B3C6Du;
    x ^= x >> 12;
    return (int16_t)((int32_t)(x & 0xFFFFu) - 32768);
}

static uint32_t pri_bytes(const TestPri *p) { return 4u * p->nSamples * p->nCh; }
static int packet_count(const TestPri *p) { return (int)((pri_bytes(p) + p->perPacket - 1) / p->perPacket); }

static void put16(uint8_t *b, int off, uint16_t v) { memcpy(b + off, &v, sizeof v); }
static void put32(uint8_t *b, int off, uint32_t v) { memcpy(b + off, &v, sizeof v); }
static void putf(uint8_t *b, int off, float v)     { memcpy(b + off, &v, sizeof v); }
static void putd(uint8_t *b, int off, double v)    { memcpy(b + off, &v, sizeof v); }

static void write_header(uint8_t *b, const TestPri *p, uint16_t pktIdx, uint16_t pktCount, uint32_t first)
{
    int i;
    put32(b, 0, MAGIC);
    put32(b, 4, p->pulse);
    put32(b, 8, p->scan);
    putf(b, 12, p->az);
    put16(b, 16, pktIdx);
    put16(b, 18, pktCount);
    put16(b, 20, p->nCh);
    put16(b, 22, p->stagger);
    put32(b, 24, p->nSamples);
    put32(b, 28, first);
    putd(b, 32, p->time);
    putf(b, 40, p->fs);
    putf(b, 44, p->t0);
    for (i = 0; i < 4; i++)
        put32(b, 48 + 4 * i, p->idx[i]);
}

/* Builds packet 'pktIdx' of PRI p in b. Returns the datagram length. */
static size_t make_packet(uint8_t *b, const TestPri *p, int pktIdx)
{
    uint32_t total = p->nSamples * p->nCh;          /* complex samples */
    uint32_t first = (uint32_t)pktIdx * (p->perPacket / 4);
    uint32_t count = total - first < p->perPacket / 4 ? total - first : p->perPacket / 4;
    uint32_t k;

    write_header(b, p, (uint16_t)pktIdx, (uint16_t)packet_count(p), first);
    for (k = 0; k < count; k++) {
        uint32_t flat = first + k, ch = flat / p->nSamples, n = flat % p->nSamples;
        int16_t iq[2];
        iq[0] = sample_value(p, ch, n, 0);
        iq[1] = sample_value(p, ch, n, 1);
        memcpy(b + 64 + 4 * k, iq, 4);
    }
    return 64 + 4 * (size_t)count;
}

/* ------------------------------------------------------------------------ */
/* Sender                                                                    */
/* ------------------------------------------------------------------------ */

typedef struct {
    sock_t s;
    struct sockaddr_in dest;
    int sent;                    /* datagrams sent */
} Sender;

static void send_bytes(Sender *tx, const uint8_t *b, size_t len)
{
#ifdef _WIN32
    int r = sendto(tx->s, (const char *)b, (int)len, 0,
                   (const struct sockaddr *)&tx->dest, (int)sizeof tx->dest);
#else
    int r = (int)sendto(tx->s, b, len, 0, (const struct sockaddr *)&tx->dest, (socklen_t)sizeof tx->dest);
#endif
    CHECK(r == (int)len);
    tx->sent++;
}

static void send_packet(Sender *tx, const TestPri *p, int pktIdx)
{
    static uint8_t b[65536];
    send_bytes(tx, b, make_packet(b, p, pktIdx));
}

/* Sends the packets of p in a shuffled order with one duplicate in the
 * middle; 'skip' (or -1) is a packet that is not sent. */
static void send_pri(Sender *tx, const TestPri *p, int skip)
{
    int order[1024], n = packet_count(p), i;
    for (i = 0; i < n; i++)
        order[i] = i;
    for (i = n - 1; i > 0; i--) {
        int j = (int)(rnd() % (uint32_t)(i + 1)), t = order[i];
        order[i] = order[j];
        order[j] = t;
    }
    for (i = 0; i < n; i++) {
        if (order[i] != skip)
            send_packet(tx, p, order[i]);
        if (i == n / 2 && order[0] != skip)
            send_packet(tx, p, order[0]);              /* duplicate */
    }
}

static int sender_open(Sender *tx, int port)
{
    memset(tx, 0, sizeof *tx);
    tx->s = socket(AF_INET, SOCK_DGRAM, IPPROTO_UDP);
    tx->dest.sin_family = AF_INET;
    tx->dest.sin_port = htons((uint16_t)port);
    tx->dest.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    return tx->s != BAD_SOCKET;
}

/* Returns a UDP port that is currently free. */
static int free_port(void)
{
    struct sockaddr_in a;
    socklen_t len = (socklen_t)sizeof a;
    sock_t s = socket(AF_INET, SOCK_DGRAM, IPPROTO_UDP);
    int port = -1;

    memset(&a, 0, sizeof a);
    a.sin_family = AF_INET;
    a.sin_addr.s_addr = htonl(INADDR_ANY);
    a.sin_port = 0;
    if (s != BAD_SOCKET && bind(s, (struct sockaddr *)&a, len) == 0 &&
        getsockname(s, (struct sockaddr *)&a, &len) == 0)
        port = ntohs(a.sin_port);
    if (s != BAD_SOCKET)
        close_socket(s);
    return port;
}

/* ------------------------------------------------------------------------ */
/* Checks                                                                    */
/* ------------------------------------------------------------------------ */

static void check_pri(const PriData *d, const TestPri *p)
{
    uint32_t ch, n;
    long bad = 0;

    CHECK(d->pulseNumber == p->pulse);
    CHECK(d->scanNumber == p->scan);
    CHECK(d->az_deg == p->az);
    CHECK(d->staggerIndex == p->stagger);
    CHECK(d->time_s == p->time);
    CHECK(d->ddcFs_Hz == p->fs);
    CHECK(d->ddcT0_s == p->t0);
    CHECK(d->shortIdx[0] == p->idx[0] && d->shortIdx[1] == p->idx[1]);
    CHECK(d->longIdx[0] == p->idx[2] && d->longIdx[1] == p->idx[3]);
    CHECK(d->nSamples == (int)p->nSamples);
    CHECK(d->nCh == (int)p->nCh);
    CHECK(d->iq != NULL);
    CHECK(d->capacity >= 2 * (size_t)p->nSamples * p->nCh);
    if (!d->iq || d->nSamples != (int)p->nSamples || d->nCh != (int)p->nCh)
        return;
    for (ch = 0; ch < p->nCh; ch++)
        for (n = 0; n < p->nSamples; n++) {
            size_t k = 2 * ((size_t)ch * p->nSamples + n);
            bad += d->iq[k] != sample_value(p, ch, n, 0);
            bad += d->iq[k + 1] != sample_value(p, ch, n, 1);
        }
    if (bad)
        printf("  pulse %u: %ld wrong sample values\n", (unsigned)p->pulse, bad);
    CHECK(bad == 0);
}

static void check_stats(const UdpStats *s, uint64_t datagrams, uint64_t foreign,
                        uint64_t complete, uint64_t incomplete)
{
    printf("  stats: datagrams %llu, foreign %llu, complete %llu, incomplete %llu\n",
           (unsigned long long)s->datagrams, (unsigned long long)s->foreign,
           (unsigned long long)s->prisComplete, (unsigned long long)s->prisIncomplete);
    CHECK(s->datagrams == datagrams);
    CHECK(s->foreign == foreign);
    CHECK(s->prisComplete == complete);
    CHECK(s->prisIncomplete == incomplete);
}

/* ------------------------------------------------------------------------ */
/* Test PRIs                                                                 */
/* ------------------------------------------------------------------------ */

static TestPri g_a, g_b, g_c, g_restart[RESYNC_RUN + 1];

static void make_test_pris(void)
{
    TestPri a = { 100, 3, 12.5f, 4, 2, 1500, 1.25, 5.0e6f, 1.0e-6f, { 1, 10, 20, 300 }, 3500 };
    TestPri c = { 102, 3, 12.75f, 2, 3, 777, 1.2534567890123, 2.5e6f, 2.0e-6f, { 5, 50, 60, 700 }, 1000 };
    int i;

    g_a = a;                       /* 24000 bytes: 7 packets, the last one shorter */
    g_b = a;
    g_b.pulse = 101;
    g_b.time = 1.251;
    g_c = c;                       /* 6216 bytes: 7 packets */
    for (i = 0; i <= RESYNC_RUN; i++) {
        TestPri r = { (uint32_t)(i + 1), 0, 1.0f, 1, 1, 16, 0.001 * i, 1.0e6f, 0.0f, { 1, 2, 3, 4 }, 64 };
        g_restart[i] = r;          /* single-packet PRIs of a restarted sender */
    }
}

/* ------------------------------------------------------------------------ */
/* Network part                                                              */
/* ------------------------------------------------------------------------ */

/* Sends the foreign datagrams. Returns how many of them must be counted as foreign. */
static int send_foreign(Sender *tx)
{
    static uint8_t b[65536];
    TestPri p = g_c;
    size_t len;
    int sent0 = tx->sent;

    memset(b, 0x5A, 10);                                 /* too short */
    send_bytes(tx, b, 10);

    p.pulse = 103;
    len = make_packet(b, &p, 0);
    put32(b, 0, 0x12345678u);                            /* wrong magic */
    send_bytes(tx, b, len);

    make_packet(b, &p, 0);                               /* payload not a multiple of 4 */
    send_bytes(tx, b, 64 + 6);

    make_packet(b, &p, 0);                               /* payload does not fit */
    put32(b, 28, p.nSamples * p.nCh - 1);
    send_bytes(tx, b, 64 + 8);

    len = make_packet(b, &p, 0);                         /* packet index >= packet count */
    put16(b, 16, (uint16_t)packet_count(&p));
    send_bytes(tx, b, len);

    len = make_packet(b, &p, 0);                         /* no channel */
    put16(b, 20, 0);
    send_bytes(tx, b, len);

    len = make_packet(b, &p, 0);                         /* absurd size */
    put32(b, 24, 0x7FFFFFFFu);
    put16(b, 20, 48);
    send_bytes(tx, b, len);

    send_packet(tx, &g_b, 0);                            /* older pulse number */

    send_packet(tx, &g_c, 1);                            /* late duplicate: ignored, not foreign */
    return tx->sent - sent0 - 1;
}

static void test_network(int port, UdpStats *finalStats)
{
    char err[256];
    PriData pri;
    UdpStats st;
    Sender tx;
    UdpInput *in;
    int foreign, r, i;
    double t0, dt;

    memset(&pri, 0, sizeof pri);
    in = udp_input_open(port, RECORD_FILE, NULL, err, sizeof err);
    if (!in) {
        printf("FAIL udp_input_open: %s\n", err);
        g_failures++;
        return;
    }
    CHECK(sender_open(&tx, port));

    /* nothing sent yet: timeout */
    t0 = now_seconds();
    CHECK(udp_input_next(in, &pri, 50) == 0);
    dt = now_seconds() - t0;
    CHECK(dt >= 0.045 && dt < 2.0);

    /* PRI A */
    send_pri(&tx, &g_a, -1);
    r = udp_input_next(in, &pri, 2000);
    CHECK(r == 1);
    if (r == 1)
        check_pri(&pri, &g_a);
    send_packet(&tx, &g_a, 0);                           /* late duplicate */

    /* PRI B (incomplete), then PRI C */
    send_pri(&tx, &g_b, 3);
    send_pri(&tx, &g_c, -1);
    r = udp_input_next(in, &pri, 2000);
    CHECK(r == 1);
    if (r == 1)
        check_pri(&pri, &g_c);

    /* foreign datagrams: nothing is delivered, the call times out */
    foreign = send_foreign(&tx);
    t0 = now_seconds();
    CHECK(udp_input_next(in, &pri, 300) == 0);
    dt = now_seconds() - t0;
    printf("  timeout of 300 ms took %.1f ms\n", 1e3 * dt);
    CHECK(dt >= 0.29 && dt < 2.0);
    udp_input_stats(in, &st);
    check_stats(&st, (uint64_t)tx.sent, (uint64_t)foreign, 2, 1);

    /* restarted sender: older pulse numbers are foreign until RESYNC_RUN of them */
    for (i = 0; i <= RESYNC_RUN; i++)
        send_packet(&tx, &g_restart[i], 0);
    r = udp_input_next(in, &pri, 2000);
    CHECK(r == 1);
    if (r == 1)
        check_pri(&pri, &g_restart[RESYNC_RUN]);
    CHECK(udp_input_next(in, &pri, 100) == 0);
    udp_input_stats(in, &st);
    check_stats(&st, (uint64_t)tx.sent, (uint64_t)(foreign + RESYNC_RUN), 3, 1);
    *finalStats = st;

    close_socket(tx.s);
    udp_input_close(in);
    pri_data_free(&pri);
    CHECK(pri.iq == NULL && pri.capacity == 0);
}

/* ------------------------------------------------------------------------ */
/* Replay part                                                               */
/* ------------------------------------------------------------------------ */

static void test_replay(const UdpStats *expected)
{
    char err[256];
    PriData pri;
    UdpStats st;
    UdpInput *in;
    int r;

    memset(&pri, 0, sizeof pri);
    in = udp_input_open(0, NULL, RECORD_FILE, err, sizeof err);
    if (!in) {
        printf("FAIL udp_input_open (replay): %s\n", err);
        g_failures++;
        return;
    }
    r = udp_input_next(in, &pri, 0);
    CHECK(r == 1);
    if (r == 1)
        check_pri(&pri, &g_a);
    r = udp_input_next(in, &pri, 0);
    CHECK(r == 1);
    if (r == 1)
        check_pri(&pri, &g_c);
    r = udp_input_next(in, &pri, 0);
    CHECK(r == 1);
    if (r == 1)
        check_pri(&pri, &g_restart[RESYNC_RUN]);
    CHECK(udp_input_next(in, &pri, 0) == -1);
    CHECK(udp_input_next(in, &pri, 0) == -1);
    udp_input_stats(in, &st);
    check_stats(&st, expected->datagrams, expected->foreign,
                expected->prisComplete, expected->prisIncomplete);
    udp_input_close(in);
    pri_data_free(&pri);
}

/* ------------------------------------------------------------------------ */
/* Fuzz part: random datagrams in a replay file must never crash            */
/* ------------------------------------------------------------------------ */

static void write_record(FILE *f, const uint8_t *b, uint32_t len)
{
    uint8_t prefix[4] = { (uint8_t)len, (uint8_t)(len >> 8), (uint8_t)(len >> 16), (uint8_t)(len >> 24) };
    fwrite(prefix, 1, 4, f);
    fwrite(b, 1, len, f);
}

/* Random PRIs whose datagrams are sometimes dropped, duplicated or damaged,
 * with junk datagrams in between, written to a replay file. A PRI without
 * any lost or damaged datagram ("intact") must be delivered with its exact
 * samples; for the others the input just must not crash. */
enum { FUZZ_PRIS = 1500, FUZZ_BASE = 100000 };

typedef struct {
    TestPri pri[FUZZ_PRIS];
    int     intact[FUZZ_PRIS];
    int     delivered[FUZZ_PRIS];
    uint32_t records;
} Fuzz;

static void fuzz_layout(TestPri *p, int k)
{
    TestPri t = { (uint32_t)(FUZZ_BASE + k), 7, 0.5f * (float)k, 1, 1, 1, 0.001 * k,
                  4.0e6f, 1.0e-6f, { 1, 2, 3, 4 }, 4 };
    t.nCh = (uint16_t)(1 + rnd() % 3);
    t.nSamples = 1 + rnd() % 200;
    t.stagger = (uint16_t)(1 + k % 3);
    t.perPacket = 4 * (8 + rnd() % 64);
    *p = t;
}

/* Damages a datagram; never gives it the pulse number of another test PRI. */
static uint32_t fuzz_damage(uint8_t *b, uint32_t len, uint32_t pulse)
{
    uint32_t off;
    switch (rnd() % 4) {
    case 0:  return rnd() % len;                               /* truncated */
    case 1:  put32(b, 4, pulse - 10000 - rnd() % 1000); break; /* old pulse */
    case 2:  put32(b, 0, rnd()); break;                        /* magic     */
    default:
        do off = rnd() % 64; while (off >= 4 && off < 8);
        b[off] = (uint8_t)rnd();                               /* header    */
        break;
    }
    return len;
}

static void fuzz_record(FILE *f, Fuzz *z, const uint8_t *b, uint32_t len)
{
    write_record(f, b, len);
    z->records++;
}

static void fuzz_write_pri(FILE *f, Fuzz *z, int k)
{
    static uint8_t b[65536];
    const TestPri *p = &z->pri[k];
    int n = packet_count(p), i, order[1024];

    z->intact[k] = 1;
    for (i = 0; i < n; i++)
        order[i] = i;
    for (i = n - 1; i > 0; i--) {
        int j = (int)(rnd() % (uint32_t)(i + 1)), t = order[i];
        order[i] = order[j];
        order[j] = t;
    }
    for (i = 0; i < n; i++) {
        uint32_t len = (uint32_t)make_packet(b, p, order[i]), r = rnd() % 100, j;
        if (r < 1) {                                           /* lost      */
            z->intact[k] = 0;
            continue;
        }
        if (r < 3) {                                           /* damaged   */
            z->intact[k] = 0;
            fuzz_record(f, z, b, fuzz_damage(b, len, p->pulse));
            len = (uint32_t)make_packet(b, p, order[i]);
        }
        if (r >= 3 && r < 5)                                   /* duplicated */
            fuzz_record(f, z, b, len);
        if (r >= 5 && r < 6) {                                 /* junk      */
            uint32_t junk = rnd() % 300;
            static uint8_t jb[300];
            for (j = 0; j < junk; j++)
                jb[j] = (uint8_t)rnd();
            fuzz_record(f, z, jb, junk);
        }
        fuzz_record(f, z, b, len);
    }
}

static void fuzz_check(Fuzz *z, const PriData *pri)
{
    uint32_t k = pri->pulseNumber - FUZZ_BASE;
    CHECK(pri->iq != NULL && pri->nSamples > 0 && pri->nCh > 0);
    CHECK(pri->capacity >= 2 * (size_t)pri->nSamples * (size_t)pri->nCh);
    if (k >= FUZZ_PRIS) {
        CHECK(k < FUZZ_PRIS);
        return;
    }
    z->delivered[k]++;
    if (z->intact[k])
        check_pri(pri, &z->pri[k]);
}

static void test_fuzz(void)
{
    static Fuzz z;
    char err[256];
    PriData pri;
    UdpStats st;
    UdpInput *in;
    FILE *f = fopen(FUZZ_FILE, "wb");
    int k, r, nIntact = 0, missing = 0, twice = 0;
    const uint8_t corrupt[8] = { 0x70, 0x11, 0x01, 0x00, 1, 2, 3, 4 };

    CHECK(f != NULL);
    if (!f)
        return;
    for (k = 0; k < FUZZ_PRIS; k++) {
        fuzz_layout(&z.pri[k], k);
        fuzz_write_pri(f, &z, k);
    }
    fwrite(corrupt, 1, sizeof corrupt, f);               /* length 70000: corrupted, end */
    fclose(f);

    memset(&pri, 0, sizeof pri);
    in = udp_input_open(0, NULL, FUZZ_FILE, err, sizeof err);
    CHECK(in != NULL);
    if (!in)
        return;
    while ((r = udp_input_next(in, &pri, 0)) == 1)
        fuzz_check(&z, &pri);
    CHECK(r == -1);
    for (k = 0; k < FUZZ_PRIS; k++) {
        nIntact += z.intact[k];
        missing += z.intact[k] && z.delivered[k] != 1;
        twice += z.delivered[k] > 1;
    }
    udp_input_stats(in, &st);
    printf("  fuzz: %u datagrams, %llu foreign, %llu PRIs delivered (%d intact), %llu incomplete\n",
           (unsigned)z.records, (unsigned long long)st.foreign, (unsigned long long)st.prisComplete,
           nIntact, (unsigned long long)st.prisIncomplete);
    CHECK(st.datagrams == z.records);
    CHECK(missing == 0);
    CHECK(twice == 0);
    CHECK(nIntact > FUZZ_PRIS / 4);
    udp_input_close(in);
    pri_data_free(&pri);
    remove(FUZZ_FILE);
}

/* ------------------------------------------------------------------------ */

static void test_open_errors(void)
{
    char err[256];
    UdpInput *in = udp_input_open(0, NULL, "does/not/exist.rec", err, sizeof err);
    CHECK(in == NULL && err[0] != '\0');
    in = udp_input_open(70000, NULL, NULL, err, sizeof err);
    CHECK(in == NULL && err[0] != '\0');
    udp_input_close(NULL);
    pri_data_free(NULL);
}

/* ------------------------------------------------------------------------ */
/* VBDR stream                                                               */
/* ------------------------------------------------------------------------ */

/* Construct TVR packets independently of the sender and parser. */
static uint16_t vbdr_sample(uint32_t frame, int sub, int i)
{
    if (i == 0) return 0x8000;
    if (i == 1) return 0x7fff;
    return (uint16_t)(frame * 131u + (uint32_t)sub * 7919u + (uint32_t)i * 97u);
}

static uint32_t vbdr_packet(uint8_t *d, uint32_t frame, int single, int sub, uint16_t az, uint16_t prev)
{
    const int n = sub ? (single ? 600 : 1200) : (single ? 2144 : 1812);
    const int words = sub ? n : 2 * n;
    const uint16_t bytes = (uint16_t)(80 + 2 * words);
    memset(d, 0, 80);
    put32(d, 0, frame);
    put16(d, 8, 1);          /* CHANNEL_ID */
    put16(d, 10, (uint16_t)sub);
    put16(d, 12, (uint16_t)n);
    put16(d, 14, bytes);
    put16(d, 16, 123);       /* PRF number independent of the frame counter */
    put16(d, 18, az);
    put16(d, 22, 0x5555);
    put16(d, 24, prev);
    put16(d, 26, 9876);      /* N/A (Test), not a current PRT */
    put16(d, 32, 3);         /* code index */
    put16(d, 34, 50);        /* RF index */
    for (int i = 0; i < words; i++) put16(d, 80 + 2 * i, vbdr_sample(frame, sub, i));
    return bytes;
}

static void check_vbdr_samples(const PriData *d, uint32_t frame, int single)
{
    const int iq = single ? 2144 : 1812, spectrum = single ? 600 : 1200;
    CHECK(d->nCh == 1 && d->format == UDP_FORMAT_VBDR && d->pulseNumber == frame);
    CHECK(d->nSamples == iq && d->nSpectrum == spectrum && d->iq && d->spectrum);
    CHECK(d->prfNumber == 123 && d->codeIndex == 3 && d->rfIndex == 50);
    if (!d->iq || d->nSamples != iq || !d->spectrum || d->nSpectrum != spectrum) return;
    int bad = 0;
    for (int i = 0; i < 2 * iq; i++) bad += d->iq[i] != (int16_t)vbdr_sample(frame, 0, i);
    for (int i = 0; i < spectrum; i++) bad += d->spectrum[i] != (int16_t)vbdr_sample(frame, 1, i);
    CHECK(bad == 0);
}

/* Both arrival orders, frame counter wrap, real spectrum separate from I,Q. */
static void test_vbdr_network(int port)
{
    char err[256];
    Sender tx;
    UdpInput *in = udp_input_open(port, NULL, NULL, err, sizeof err);
    CHECK(in != NULL);
    if (!in) return;
    udp_input_set_format(in, UDP_FORMAT_VBDR);
    CHECK(sender_open(&tx, port));
    uint8_t d[9000];
    PriData pri = {0};
    VbdrTiming vt = {0};
    RadarConfig cfg = {0};
    cfg.meanPri_s = 1185e-6;
    for (int k = 0; k < 4; k++) {
        const uint32_t frame = UINT32_MAX - 1 + (uint32_t)k;
        const int single = k % 2;
        for (int j = 0; j < 2; j++) {
            const int sub = j ^ single;
            const uint32_t len = vbdr_packet(d, frame, single, sub, 0, k ? 1185 : 0);
            CHECK(len == (sub ? (single ? 1280u : 2480u) : (single ? 8656u : 7328u)));
            send_bytes(&tx, d, len);
        }
        CHECK(udp_input_next(in, &pri, 1000) == 1);
        check_vbdr_samples(&pri, frame, single);
        vbdr_complete_pri(&vt, &cfg, &pri);
        CHECK(fabs(pri.time_s - k * cfg.meanPri_s) < 1e-12 && vt.missing == 0);
    }
    UdpStats st;
    udp_input_stats(in, &st);
    check_stats(&st, 8, 0, 4, 0);
    close_socket(tx.s);
    udp_input_close(in);
    pri_data_free(&pri);
    CHECK(!pri.iq && !pri.spectrum);
}

static void test_vbdr(void)
{
    uint8_t d[80 + 4 * 2231];
    FILE *f = fopen(VBDR_FILE, "wb");
    CHECK(f != NULL);
    if (!f) return;
    /* Frame 10, with a duplicate and a late duplicate. */
    uint32_t len = vbdr_packet(d, 10, 0, 1, 65000, 1250);
    write_record(f, d, len);
    write_record(f, d, len);
    len = vbdr_packet(d, 10, 0, 0, 65000, 1250);
    write_record(f, d, len);
    write_record(f, d, len);
    /* Frame 11 has no spectrum packet. Frame 13 is entirely missing. */
    len = vbdr_packet(d, 11, 0, 0, 65300, 1000);
    write_record(f, d, len);
    len = vbdr_packet(d, 12, 0, 0, 100, 1100);
    write_record(f, d, len);
    len = vbdr_packet(d, 12, 1, 1, 100, 1100);     /* mismatched mode */
    write_record(f, d, len);
    len = vbdr_packet(d, 12, 0, 1, 101, 1100);     /* conflicting system parameters */
    write_record(f, d, len);
    len = vbdr_packet(d, 12, 0, 1, 100, 1100);
    write_record(f, d, len);
    len = vbdr_packet(d, 11, 0, 1, 65300, 1000);   /* too late */
    write_record(f, d, len);
    for (int sub = 0; sub <= 1; sub++) {
        len = vbdr_packet(d, 14, 0, sub, 400, 1000);
        write_record(f, d, len);
    }
    /* Malformed packets and an incomplete frame at EOF. */
    const int offsets[] = {8, 10, 12, 14, 22, 32, 34};
    const uint16_t invalid[] = {2, 2, 1811, 7327, 0, 4, 51};
    for (int i = 0; i < 7; i++) {
        len = vbdr_packet(d, 15, 0, 0, 500, 1100);
        put16(d, offsets[i], invalid[i]);
        write_record(f, d, len);
    }
    /* Reject the old padded records and the biased end index even when
     * the length field and the payload size agree with the sample count. */
    const uint16_t padded[] = {1939, 2221, 2231};
    for (size_t i = 0; i < sizeof padded / sizeof padded[0]; i++) {
        len = vbdr_packet(d, 15, 0, 0, 500, 1100);
        const uint16_t bytes = (uint16_t)(80 + 4 * padded[i]);
        put16(d, 12, padded[i]);
        put16(d, 14, bytes);
        memset(d + len, 0, bytes - len);
        write_record(f, d, bytes);
    }
    len = vbdr_packet(d, 15, 0, 0, 500, 1100);
    write_record(f, d, 79);
    write_record(f, d, len - 1);
    put16(d, 14, (uint16_t)(len - 2));             /* length field fits, payload too short */
    write_record(f, d, len - 2);
    len = vbdr_packet(d, 15, 0, 1, 500, 1100);
    write_record(f, d, len);
    fclose(f);

    char err[256];
    UdpInput *in = udp_input_open(0, NULL, VBDR_FILE, err, sizeof err);
    CHECK(in != NULL);
    if (!in) return;
    udp_input_set_format(in, UDP_FORMAT_VBDR);
    RadarConfig cfg = {0};
    double seq[3] = { 1000e-6, 1100e-6, 1250e-6 };
    cfg.fsOut_Hz = 2e6; cfg.ddcT0_s = 0.25e-6; cfg.staggered = 1; cfg.nStagger = 3; cfg.nPriSequence = 3;
    cfg.priSequence_s = seq; cfg.meanPri_s = (seq[0] + seq[1] + seq[2]) / 3;
    cfg.pulse[PULSE_SHORT].enable = 1; cfg.pulse[PULSE_SHORT].rxFirst = 36; cfg.pulse[PULSE_SHORT].rxCount = 116;
    cfg.pulse[PULSE_LONG].enable = 1; cfg.pulse[PULSE_LONG].rxFirst = 486; cfg.pulse[PULSE_LONG].rxCount = 1324;
    VbdrTiming vt = {0};
    PriData pri = {0};
    CHECK(udp_input_next(in, &pri, 0) == 1);
    check_vbdr_samples(&pri, 10, 0);
    cfg.nDdc = 1812;
    cfg.pulse[PULSE_LONG].fc_Hz = 200e6;
    cfg.codeIndex[PULSE_SHORT] = 4;
    CHECK(vbdr_matches_config(&cfg, &pri));
    cfg.nDdc = 2144;
    CHECK(!vbdr_matches_config(&cfg, &pri));          /* old mode in the queue */
    cfg.nDdc = 1812;
    cfg.pulse[PULSE_LONG].fc_Hz = 178e6;
    CHECK(!vbdr_matches_config(&cfg, &pri));          /* old RF, same layout */
    cfg.pulse[PULSE_LONG].fc_Hz = 200e6;
    cfg.codeIndex[PULSE_SHORT] = 2;
    CHECK(!vbdr_matches_config(&cfg, &pri));          /* old code, same layout */
    cfg.codeIndex[PULSE_SHORT] = 4;
    CHECK(fabs(pri.az_deg - 65000 * 360.0 / 65536) < 1e-3);
    CHECK(fabs(pri.prevPrt_s - 1250e-6) < 1e-12 && pri.curPrt_s == 0);
    vbdr_complete_pri(&vt, &cfg, &pri);
    CHECK(pri.time_s == 0 && pri.scanNumber == 1 && pri.staggerIndex == 1 && pri.curPrt_s == seq[0]);
    CHECK(pri.ddcFs_Hz == 2e6f && pri.ddcT0_s == 0.25e-6f);
    CHECK(pri.shortIdx[0] == 37 && pri.shortIdx[1] == 152 && pri.longIdx[0] == 487 && pri.longIdx[1] == 1810);

    CHECK(udp_input_next(in, &pri, 0) == 1);
    check_vbdr_samples(&pri, 12, 0);
    vbdr_complete_pri(&vt, &cfg, &pri);
    CHECK(fabs(pri.time_s - 2100e-6) < 1e-12 && pri.scanNumber == 2 && pri.staggerIndex == 3);

    CHECK(udp_input_next(in, &pri, 0) == 1);
    check_vbdr_samples(&pri, 14, 0);
    vbdr_complete_pri(&vt, &cfg, &pri);
    CHECK(fabs(pri.time_s - 4350e-6) < 1e-12 && pri.scanNumber == 2 && pri.staggerIndex == 2);
    CHECK(vt.missing == 2);

    CHECK(udp_input_next(in, &pri, 0) == -1);
    CHECK(udp_input_next(in, &pri, 0) == -1);
    UdpStats st;
    udp_input_stats(in, &st);
    check_stats(&st, 26, 16, 3, 2);
    udp_input_close(in);
    pri_data_free(&pri);
    remove(VBDR_FILE);
}

/* Frame 1 has no preceding PRI. A scan change is inferred from azimuth
 * wrap because TVR does not send the current PRT or scan number. */
static void test_vbdr_prt(void)
{
    double seq[3] = { 1185e-6, 1250e-6, 1300e-6 };
    RadarConfig cfg = {0};
    cfg.staggered = 1;
    cfg.priSequence_s = seq;
    cfg.nPriSequence = 3;
    VbdrTiming vt = {0};
    PriData d = {0};
    d.pulseNumber = 1; d.prevPrt_s = seq[0];
    vbdr_complete_pri(&vt, &cfg, &d);
    CHECK(d.staggerIndex == 1 && d.curPrt_s == seq[0]);
    d.pulseNumber = 2;
    vbdr_complete_pri(&vt, &cfg, &d);
    CHECK(d.staggerIndex == 2 && d.curPrt_s == seq[1] && d.time_s == seq[0]);
    d.pulseNumber = 5; d.prevPrt_s = seq[0];
    vbdr_complete_pri(&vt, &cfg, &d);
    CHECK(vt.missing == 2 && d.staggerIndex == 2 && fabs(d.time_s - 4920e-6) < 1e-12);

    memset(&vt, 0, sizeof vt);
    PrfProfile profiles[2] = {0};
    profiles[0].pri_s = seq[0];
    profiles[1].pri_s = seq[1];
    cfg.staggered = 0; cfg.scan2scan = 1; cfg.nPrf = 2; cfg.prf = profiles;
    d.pulseNumber = 1; d.az_deg = 359; d.prevPrt_s = 0;
    vbdr_complete_pri(&vt, &cfg, &d);
    CHECK(d.scanNumber == 1 && d.staggerIndex == 1 && d.curPrt_s == seq[0]);
    d.pulseNumber = 2; d.az_deg = 1; d.prevPrt_s = seq[0];
    vbdr_complete_pri(&vt, &cfg, &d);
    CHECK(d.scanNumber == 2 && d.staggerIndex == 2 && d.curPrt_s == seq[1]);
    d.pulseNumber = 3; d.az_deg = 2; d.prevPrt_s = seq[1];
    vbdr_complete_pri(&vt, &cfg, &d);
    CHECK(d.scanNumber == 2 && d.staggerIndex == 2 && fabs(d.time_s - 2435e-6) < 1e-12);
}

/* Each dump must be fully readable immediately after closing the input.
 * Exercise the same dispatch and validation path as real UDP. */
static const char *read_dump(const char *session, const char *name)
{
    char path[512];
    static char text[100000];
    snprintf(path, sizeof path, "%s/%s", session, name);
    FILE *f = fopen(path, "rb");
    CHECK(f != NULL);
    if (!f) return "";
    size_t n = fread(text, 1, sizeof text - 1, f);
    text[n] = 0;
    CHECK(feof(f) && n > 0);
    CHECK(!strstr(text, "Raw bytes") && !strstr(text, "00000000  "));
    fclose(f);
    CHECK(remove(path) == 0);
    return text;
}

/* Compare every line, including the last sample, with the original UDP
 * payload. A blank line must follow exactly floor(len/2) decimal words. */
static const char *check_ddc_data(const char *text, const uint8_t *payload, size_t len)
{
    const char *heading = "\nDDC data\n";
    const char *p = strstr(text, heading);
    CHECK(p != NULL);
    if (!p) return "";
    p += strlen(heading);
    for (size_t i = 0; i + 1 < len; i += 2) {
        int value = payload[i] | (payload[i + 1] << 8);
        if (value >= 32768) value -= 65536;
        char line[16];
        snprintf(line, sizeof line, "%d\n", value);
        if (strncmp(p, line, strlen(line))) {
            printf("Wrong DDC word at payload byte %u (expected %d)\n", (unsigned)i, value);
            CHECK(0);
            return "";
        }
        p += strlen(line);
    }
    CHECK(*p == '\n');
    return *p ? p + 1 : "";
}

static void test_text_capture(void)
{
    const char *root = "udp text test/pri";
    const uint8_t first[] = {0, 0x80, 0xff, 0x7f, 0, 0, 0xff, 0xff};
    const uint8_t second[] = {0x34, 0x12, 0xdc, 0xfe, 1, 0, 0xab, 0x34};
    uint8_t bytes[10000];
    char dir[2][256], err[256];
    for (int v = 0; v <= 1; ++v) {
        FILE *f = fopen(RECORD_FILE, "wb");
        CHECK(f != NULL);
        if (!f) return;
        write_record(f, (const uint8_t *)"ABC", 3);
        if (!v) {
            TestPri p = g_a;
            p.nCh = 1;
            p.nSamples = 4;
            p.perPacket = 8;
            uint32_t n = (uint32_t)make_packet(bytes, &p, 1);
            memcpy(bytes + 64, second, sizeof second);
            put32(bytes, 0, 0);
            write_record(f, bytes, n);   /* bad magic */
            put32(bytes, 0, MAGIC);
            write_record(f, bytes, n - 1);
            write_record(f, bytes, n);
            write_record(f, bytes, n);   /* duplicate */
            make_packet(bytes, &p, 0);
            memcpy(bytes + 64, first, sizeof first);
            write_record(f, bytes, n);
            put32(bytes, 4, 101);
            write_record(f, bytes, n);
            put32(bytes, 4, 102);         /* 101 lost packet 1 */
            write_record(f, bytes, n);
            put32(bytes, 4, 100);
            write_record(f, bytes, n);    /* late */
            put32(bytes, 4, 103);
            write_record(f, bytes, n);    /* 102 incomplete */
            put16(bytes, 16, 1);
            write_record(f, bytes, n);    /* equal byte totals, but overlapping samples */
            put32(bytes, 4, 104);
            write_record(f, bytes, n);    /* 104 incomplete at EOF */
        } else {
            for (int mode = 0; mode <= 1; ++mode) {
                uint32_t id = 200 + mode;
                uint32_t n = vbdr_packet(bytes, id, mode, 1, 50, 1200);
                bytes[36] = 0xde;
                bytes[37] = 0xad;
                bytes[79] = 0xef;
                put16(bytes, 22, 0);
                write_record(f, bytes, n);
                put16(bytes, 22, 0x5555);
                write_record(f, bytes, n);    /* IF first */
                n = vbdr_packet(bytes, id, mode, 0, 51, 1200);
                write_record(f, bytes, n);    /* conflicting azimuth */
                put16(bytes, 18, 50);
                write_record(f, bytes, n);
            }
        }
        fclose(f);
        UdpInput *in = udp_input_open(0, NULL, RECORD_FILE, err, sizeof err);
        CHECK(in != NULL);
        if (!in) return;
        udp_input_set_format(in, v ? UDP_FORMAT_VBDR : UDP_FORMAT_RDDC);
        CHECK(!udp_input_set_dump(in, RECORD_FILE, err, sizeof err) && err[0]);
        const char *session = udp_input_set_dump(in, root, err, sizeof err);
        CHECK(session && strlen(session) < sizeof dir[v]);
        if (!session || strlen(session) >= sizeof dir[v]) { udp_input_close(in); return; }
        strcpy(dir[v], session);
        PriData pri = {0};
        CHECK(udp_input_next(in, &pri, 0) == 1 && pri.pulseNumber == (v ? 200u : 100u));
        if (v) CHECK(udp_input_next(in, &pri, 0) == 1 && pri.pulseNumber == 201);
        CHECK(udp_input_next(in, &pri, 0) == -1);
        udp_input_close(in);
        pri_data_free(&pri);
        remove(RECORD_FILE);
    }
    CHECK(strcmp(dir[0], dir[1]) != 0);
    for (int v = 0; v <= 1; ++v) {
        const char *text = read_dump(dir[v], "unknown_0000000001.txt");
        CHECK(strstr(text, "ERROR: truncated header") && strstr(text, "Partial header: 41 42 43\n"));
        CHECK(!*check_ddc_data(text, NULL, 0));
    }
    const char *text = read_dump(dir[0], "unknown_0000000002.txt");
    CHECK(strstr(text, "ERROR: magic=0x00000000"));
    CHECK(!*check_ddc_data(text, second, sizeof second));
    text = read_dump(dir[0], "rddc_pri_0000000100.txt");
    CHECK(strstr(text, "ERROR: payload bytes=7") && strstr(text, "status=duplicate"));
    CHECK(strstr(text, "status=late") && strstr(text, "sequence=6 protocol=RDDC bytes=72 status=complete"));
    CHECK(strstr(text, "pulseNumber=100") && strstr(text, "[0] I=-32768 Q=32767"));
    CHECK(strstr(text, "DDC data\n-32768\n32767\n0\n-1\n\n"));
    const char *odd = strstr(text, "ERROR: trailing payload byte=0xAB (incomplete int16)");
    const char *heading = strstr(text, "\nDDC data\n");
    CHECK(odd && heading && odd < heading);
    text = check_ddc_data(text, second, sizeof second - 1);   /* rejected odd length */
    text = check_ddc_data(text, second, sizeof second);
    text = check_ddc_data(text, second, sizeof second);       /* duplicate */
    text = check_ddc_data(text, first, sizeof first);         /* packet 0 arrived last */
    CHECK(!*check_ddc_data(text, first, sizeof first));       /* late */
    for (int i = 1; i <= 2; ++i) {
        text = read_dump(dir[0], i == 1 ? "rddc_pri_0000000101.txt" : "rddc_pri_0000000102.txt");
        CHECK(strstr(text, "received=1 expected=2 missing indices (zero-based): 1"));
    }
    CHECK(strstr(read_dump(dir[0], "rddc_pri_0000000103.txt"), "gap or overlap"));
    CHECK(strstr(read_dump(dir[0], "rddc_pri_0000000104.txt"), "missing indices (zero-based): 0"));
    for (int m = 0; m <= 1; ++m) {
        text = read_dump(dir[1], m ? "vbdr_pri_0000000201.txt" : "vbdr_pri_0000000200.txt");
        CHECK(strstr(text, "ERROR: marker=0x0000 expected=0x5555") && strstr(text, "status=complete"));
        CHECK(strstr(text, "status=inconsistent header") && strstr(text, "subchannel=1 (IF)"));
        CHECK(strstr(text, "[0] IF=-32768") && strstr(text, "[0] I=-32768 Q=32767"));
        CHECK(strstr(text, "  36-79  reserved: DE AD ") && strstr(text, " 00 EF\n"));
        for (int sub = 1; sub >= 0; --sub) {  /* IF first, then interleaved I and Q */
            uint32_t n = vbdr_packet(bytes, 200 + m, m, sub, 50, 1200);
            text = check_ddc_data(text, bytes + 80, n - 80);  /* rejected */
            text = check_ddc_data(text, bytes + 80, n - 80);  /* accepted */
        }
        CHECK(!*text);
    }
    for (int v = 0; v <= 1; ++v) CHECK(rmdir(dir[v]) == 0);
    rmdir(root);
    rmdir("udp text test");
}

/* Two packets per PRI in both formats. A negative index is a datagram
 * without enough bytes to identify the PRI. */
static uint32_t limit_packet(uint8_t *d, int format, uint32_t id, int index)
{
    if (index < 0) {
        memcpy(d, "ABC", 3);
        return 3;
    }
    if (format == UDP_FORMAT_VBDR) return vbdr_packet(d, id, 1, index, 50, 1200);
    TestPri p = g_a;
    p.pulse = id;
    p.nCh = 1;
    p.nSamples = 4;
    p.perPacket = 8;
    return (uint32_t)make_packet(d, &p, index);
}

static void test_text_capture_limit(int format)
{
    /* Limit 1 ends on an incomplete PRI. Limit 2 must stop on completion
     * of 103 before its late duplicate. Limit 3 also tests the independent
     * cap on unknown datagrams, a late repeat of 100 and an unseen late
     * PRI 104 between the two packets of the final PRI 105. */
    static const struct { uint32_t id; int index; } packets[] = {
        {0, -1}, {100, 1}, {100, 1}, {103, 1}, {103, 1}, {103, 0}, {103, 0},
        {0, -1}, {0, -1}, {0, -1}, {100, 0}, {105, 0}, {104, 0}, {105, 1}
    };
    const char *root = "udp limited test";
    const int vbdr = format == UDP_FORMAT_VBDR;
    const unsigned header = vbdr ? 80 : 64;
    uint8_t bytes[9000];
    FILE *f = fopen(RECORD_FILE, "wb");
    CHECK(f != NULL);
    if (!f) return;
    for (size_t i = 0; i < sizeof packets / sizeof packets[0]; ++i) {
        uint32_t n = limit_packet(bytes, format, packets[i].id, packets[i].index);
        write_record(f, bytes, n);
    }
    fclose(f);
    for (int limit = 1; limit <= 3; ++limit) {
        char dir[256], err[256] = "";
        UdpInput *in = udp_input_open(0, NULL, RECORD_FILE, err, sizeof err);
        CHECK(in != NULL);
        if (!in) break;
        udp_input_set_format(in, format);
        CHECK(!udp_input_set_dump_limit(in, root, -2, err, sizeof err) && err[0]);
        CHECK(!udp_input_set_dump_limit(in, root, 0, err, sizeof err) && !err[0]);
        CHECK(rmdir(root) == -1 && errno == ENOENT);
        const char *session = udp_input_set_dump_limit(in, root, limit, err, sizeof err);
        CHECK(session && strlen(session) < sizeof dir);
        if (!session || strlen(session) >= sizeof dir) { udp_input_close(in); break; }
        strcpy(dir, session);

        PriData pri = {0};
        UdpStats stats;
        CHECK(udp_input_next(in, &pri, 0) == 1 && pri.pulseNumber == 103);
        CHECK(udp_input_next(in, &pri, 0) == 1 && pri.pulseNumber == 105);
        CHECK(udp_input_next(in, &pri, 0) == -1);
        udp_input_stats(in, &stats);
        check_stats(&stats, 14, 6, 2, 1);
        udp_input_close(in);
        pri_data_free(&pri);

        CHECK(strstr(read_dump(dir, "unknown_0000000001.txt"), "truncated header"));
        if (limit == 3) {
            CHECK(strstr(read_dump(dir, "unknown_0000000008.txt"), "truncated header"));
            CHECK(strstr(read_dump(dir, "unknown_0000000009.txt"), "truncated header"));
        }
        const char *text = read_dump(dir, vbdr ? "vbdr_pri_0000000100.txt" : "rddc_pri_0000000100.txt");
        CHECK(strstr(text, "status=duplicate"));
        CHECK(strstr(text, "received=1 expected=2 missing indices (zero-based): 0"));
        if (limit < 3) CHECK(!strstr(text, "status=late"));
        if (limit >= 2) {
            text = read_dump(dir, vbdr ? "vbdr_pri_0000000103.txt" : "rddc_pri_0000000103.txt");
            CHECK(strstr(text, "status=duplicate") && strstr(text, "status=complete"));
            for (int i = 3; i <= (limit == 2 ? 5 : 6); ++i) {
                uint32_t n = limit_packet(bytes, format, packets[i].id, packets[i].index);
                text = check_ddc_data(text, bytes + header, n - header);
            }
            CHECK(!*text);
        }
        if (limit == 3) {
            text = read_dump(dir, vbdr ? "vbdr_pri_0000000105.txt" : "rddc_pri_0000000105.txt");
            CHECK(strstr(text, "status=complete"));
            for (int i = 0; i < 2; ++i) {
                uint32_t n = limit_packet(bytes, format, 105, i);
                text = check_ddc_data(text, bytes + header, n - header);
            }
            CHECK(!*text);
        }
        /* read_dump removed exactly the expected files. Any additional
         * PRI or unknown file beyond the limit leaves the directory nonempty. */
        CHECK(rmdir(dir) == 0);
        CHECK(rmdir(root) == 0);
    }
    remove(RECORD_FILE);
}

int main(void)
{
    UdpStats netStats;
    double t1, t2;
    int port;

#ifdef _WIN32
    WSADATA wsa;
    if (WSAStartup(MAKEWORD(2, 2), &wsa) != 0) {
        printf("FAIL WSAStartup\n");
        return 1;
    }
#endif
    t1 = now_seconds();
    t2 = now_seconds();
    CHECK(t2 >= t1);

    make_test_pris();
    memset(&netStats, 0, sizeof netStats);
    port = free_port();
    CHECK(port > 0);
    printf("network test on UDP port %d\n", port);
    if (port > 0)
        test_network(port, &netStats);
    printf("replay test\n");
    test_replay(&netStats);
    printf("fuzz test\n");
    test_fuzz();
    test_open_errors();
    remove(RECORD_FILE);
    printf("VBDR test\n");
    if (port > 0) test_vbdr_network(port);
    test_vbdr();
    test_vbdr_prt();
    test_text_capture();
    test_text_capture_limit(UDP_FORMAT_RDDC);
    test_text_capture_limit(UDP_FORMAT_VBDR);

#ifdef _WIN32
    WSACleanup();
#endif
    if (g_failures) {
        printf("FAIL (%d checks failed)\n", g_failures);
        return 1;
    }
    printf("PASS\n");
    return 0;
}
