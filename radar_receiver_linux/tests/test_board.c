/*
 * test_board.c - the RDDC and VBDR board commands and the Radar Settings (board_link.c, radar_settings.c,
 * board_control.c):
 *   1) the texts of the commands and answers (the slides) and their parsing
 *   2) RDDC over TCP: raw stream framing, reconnects and the client (board_link_*) over localhost
 *   3) the settings of the modes of radar_config.m (argv[1])
 *   4) the control thread with the simulated board: check at the start, a phase code, a mode
 *      change (new receiver configuration), memory of a mode, export / import, reset, and a
 *      board that does not answer; grouped auxiliary STC/gain with per-register feedback
 *   5) TVR over TCP: raw stream framing, reconnects and the control thread
 * Prints PASS or FAIL and returns 0 on success.
 */
#if defined(_WIN32)
#  ifndef _CRT_SECURE_NO_WARNINGS
#    define _CRT_SECURE_NO_WARNINGS
#  endif
#  include <winsock2.h>
#  include <windows.h>
typedef SOCKET TestSocket;
#  define BAD_SOCKET INVALID_SOCKET
#  define close_socket closesocket
static void sleep_ms(int ms) { Sleep((DWORD)ms); }
#else
#  ifndef _POSIX_C_SOURCE
#    define _POSIX_C_SOURCE 200809L
#  endif
#  include <arpa/inet.h>
#  include <sys/select.h>
#  include <sys/socket.h>
#  include <time.h>
#  include <unistd.h>
typedef int TestSocket;
#  define BAD_SOCKET (-1)
#  define close_socket close
static void sleep_ms(int ms)
{
    struct timespec ts = { ms / 1000, (long)(ms % 1000) * 1000000L };
    nanosleep(&ts, NULL);
}
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "radar_rx.h"

static int g_failures = 0;
#define CHECK(cond)                                                              \
    do {                                                                         \
        if (!(cond)) {                                                           \
            printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);               \
            g_failures++;                                                        \
        }                                                                        \
    } while (0)

/* Observe the control thread's exchanges and inject a fault at a specific
 * register. Successful requests still run through the network client and board.
 * The test sets and reads this trace only while the control thread is idle. */
static int g_writes[256], g_reads[256], g_commands, g_sequence[12];
static int g_timeoutAddr = -1, g_heldAddr = -1;
static int test_exchange(BoardLink *link, int write, int address, int value,
                         double timeout, int retries, uint32_t *returned)
{
    if (g_commands < 12) g_sequence[g_commands] = write ? address : -address;
    g_commands++;
    if (write) {
        g_writes[address]++;
        if (address == g_timeoutAddr) return 0;
        if (address == g_heldAddr) value = 1;   /* this register stays at 1 */
    } else {
        g_reads[address]++;
    }
    return board_link_exchange(link, write, address, value, timeout, retries, returned);
}
#define board_link_exchange test_exchange
#include "../src/board_control.c"
#undef board_link_exchange

static BoardSim *g_sim;
static int g_simOn = 1;

/* Speak TCP directly, independently of BoardLink. The open simulator also
 * keeps Winsock initialized on Windows. */
static TestSocket tcp_connect(int port)
{
    TestSocket sock = socket(AF_INET, SOCK_STREAM, IPPROTO_TCP);
    if (sock == BAD_SOCKET) return BAD_SOCKET;
    struct sockaddr_in addr;
    memset(&addr, 0, sizeof addr);
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = htons((uint16_t)port);
    if (connect(sock, (const struct sockaddr *)&addr, sizeof addr) != 0) {
        close_socket(sock);
        return BAD_SOCKET;
    }
    return sock;
}

/* Poll the simulator on this same thread. Neither send nor recv is
 * guaranteed to transfer a whole frame. An empty expectation checks silence. */
static int tcp_exchange(TestSocket sock, const char *data, int len, const char *expected, uint32_t *written)
{
    while (len > 0) {
#ifdef MSG_NOSIGNAL
        const int n = (int)send(sock, data, len, MSG_NOSIGNAL);
#else
        const int n = (int)send(sock, data, len, 0);
#endif
        if (n <= 0) return 0;
        data += n;
        len -= n;
    }
    char reply[2 * 44 + 1];  /* include room for a stray trailing newline or NUL */
    const int want = (int)strlen(expected);
    int got = 0;
    const double deadline = now_seconds() + (want ? 2.0 : 0.05);
    do {
        board_sim_poll(g_sim, 2, written);
        fd_set readSet;
        FD_ZERO(&readSet);
        FD_SET(sock, &readSet);
        struct timeval tv = {0, 0};
#ifdef _WIN32
        const int ready = select(0, &readSet, NULL, NULL, &tv);
#else
        const int ready = select(sock + 1, &readSet, NULL, NULL, &tv);
#endif
        if (ready < 0) return 0;
        if (!ready) continue;
        const int n = (int)recv(sock, reply + got, (int)sizeof reply - got, 0);
        if (n <= 0) return 0;
        got += n;
        if (got > want || memcmp(reply, expected, (size_t)got) != 0) return 0;
        if (got == want) return 1;
    } while (now_seconds() < deadline);
    return want == 0;
}

static void check_tcp_stream(int port, int tvr)
{
    TestSocket sock = tcp_connect(port);
    CHECK(sock != BAD_SOCKET);
    if (sock == BAD_SOCKET) return;
    uint32_t written[8] = {0};
    /* A 15-byte prefix ending in one hex digit must not be executed. */
    CHECK(tcp_exchange(sock, "CNTL W 0x02 0x1", 15, "", written));
    CHECK(written[0] == 0 && board_sim_register(g_sim, 2) == 20);
    /* A second connection can read while the first command is incomplete. */
    TestSocket other = tcp_connect(port);
    CHECK(other != BAD_SOCKET);
    if (other != BAD_SOCKET) {
        CHECK(tcp_exchange(other, "CNTL R 0x02 0x00", 16,
                           "CNTL R 0x02 0x00 Returned Value = 0x00000014", written));
        close_socket(other);
    }
    CHECK(tcp_exchange(sock, "C", 1, "CNTL W 0x02 0x1C Returned Value = 0x00000000", written));
    CHECK(written[0] == (1u << 2) && board_sim_register(g_sim, 2) == 28);
    /* Multiple bare requests in one write give consecutive 44-byte replies. */
    written[0] = 0;
    CHECK(tcp_exchange(sock, "CNTL R 0x02 0x00CNTL R 0x28 0x00", 32,
                       "CNTL R 0x02 0x00 Returned Value = 0x0000001C"
                       "CNTL R 0x28 0x00 Returned Value = 0x00000001", written));
    /* Both protocols require two hex digits per field. The next valid read
     * must still work after malformed commands and optional separators. */
    static const char batch[] = "badCNTL X 0x02 0x11CNTL W 0x02 0x1 CNTL W 0x2  0x01"
                                "\r\nCNTL R 0x02 0x00\0CNTL R 0x00 0x00";
    CHECK(tcp_exchange(sock, batch, (int)sizeof batch - 1,
                       "CNTL R 0x02 0x00 Returned Value = 0x0000001C"
                       "CNTL R 0x00 0x00 Returned Value = 0x00000000", written));
    CHECK(written[0] == 0 && board_sim_register(g_sim, 2) == 28);
    if (tvr) {
        /* No F2 register or RF above 200 MHz in TVR. */
        CHECK(tcp_exchange(sock, "CNTL W 0x03 0x01CNTL W 0x02 0x33", 32, "", written));
        CHECK(written[0] == 0 && board_sim_register(g_sim, 3) == 0);
    } else {
        /* RDDC keeps the independent F2 register and the full 8-bit map. */
        CHECK(tcp_exchange(sock, "CNTL W 0x03 0x19CNTL R 0x03 0x00", 32,
                           "CNTL W 0x03 0x19 Returned Value = 0x00000000"
                           "CNTL R 0x03 0x00 Returned Value = 0x00000019", written));
        CHECK(written[0] == (1u << 3) && board_sim_register(g_sim, 3) == 25);
        CHECK(tcp_exchange(sock, "CNTL W 0xff 0xfFCNTL R 0xff 0x00", 32,
                           "CNTL W 0xff 0xfF Returned Value = 0x00000000"
                           "CNTL R 0xff 0x00 Returned Value = 0x000000FF", written));
        CHECK(written[7] == (1u << 31) && board_sim_register(g_sim, 255) == 255);
        memset(written, 0, sizeof written);
    }
    CHECK(tcp_exchange(sock, "CNTL W 0", 8, "", written));
    close_socket(sock);
    board_sim_poll(g_sim, 10, NULL);

    /* Connection-local partial bytes are forgotten, board registers persist.
     * Restore the default RF for the following control thread test. */
    sock = tcp_connect(port);
    CHECK(sock != BAD_SOCKET);
    if (sock == BAD_SOCKET) return;
    CHECK(tcp_exchange(sock, "CNTL R 0x02 0x00CNTL W 0x02 0x14", 32,
                       "CNTL R 0x02 0x00 Returned Value = 0x0000001C"
                       "CNTL W 0x02 0x14 Returned Value = 0x00000000", written));
    CHECK(written[0] == (1u << 2) && board_sim_register(g_sim, 2) == 20);
    close_socket(sock);
    board_sim_poll(g_sim, 10, NULL);
}

/* Waits until the control thread is idle (the simulated board answering meanwhile). */
static void wait_idle(BoardControl *bc, BoardState *st)
{
    for (int i = 0; i < 2000; i++) {
        if (g_simOn) board_sim_poll(g_sim, 5, NULL);
        else sleep_ms(5);
        board_control_state(bc, st);
        if (!st->busy) return;
    }
    printf("timeout of the board control\n");
    g_failures++;
}

static void set_aux(BoardControl *bc, BoardState *st, int item, double value, int expectedWrites)
{
    memset(g_writes, 0, sizeof g_writes);
    memset(g_reads, 0, sizeof g_reads);
    g_commands = 0;
    CHECK(board_control_request(bc, BOARD_REQ_SET_AUX, item, value, NULL) == 0);
    wait_idle(bc, st);
    int expectedCommands = 0;
    for (int k = 0; k < 3; k++) {
        const int addr = board_item_address(item + k);
        const int expectedReads = expectedWrites && addr != g_timeoutAddr;
        CHECK(g_writes[addr] == expectedWrites && g_reads[addr] == expectedReads);
        expectedCommands += expectedWrites + expectedReads;
    }
    CHECK(g_commands == expectedCommands);             /* no command to Main or the other group */
}

static void check_channels(const int state[4], int mainItem, int j1, int j2, int j3)
{
    const int expected[] = {j1, j2, j3};
    for (int k = 1; k <= 3; k++) {
        CHECK(state[k] == expected[k - 1]);
        CHECK(board_sim_register(g_sim, board_item_address(mainItem + k)) == expected[k - 1]);
    }
}

/* The hardware index bias is absent from both the IQ payload and the
 * zero-based receive windows. The FIR centre can round by half an ADC tick. */
static void check_tvr_timing(const RadarConfig *cfg, int single)
{
    const double tol = 0.5 / 120e6 + 1e-12;
    const PulseConfig *f1 = &cfg->pulse[PULSE_SHORT], *f2 = &cfg->pulse[PULSE_LONG];
    CHECK(cfg->nDdc == (single ? 2144 : 1812) && cfg->fsOut_Hz == 2e6);
    CHECK(fabs(cfg->ddcT0_s - 0.25e-6) <= tol && fabs(cfg->meanPri_s - 1185e-6) < 1e-12);
    CHECK(f1->enable == !single && f2->enable);
    if (!single) {
        CHECK(f1->rxFirst == 36 && f1->rxCount == 116);
        CHECK(f1->delay_s && fabs(f1->delay_s[0] - 18e-6) <= tol);
    }
    CHECK(f2->rxFirst == (single ? 152 : 486) && f2->rxCount == (single ? 1990 : 1324));
    /* First and last complete echoes, relative to the F2 transmission. */
    CHECK(f2->delay_s && fabs(f2->delay_s[0] - (single ? 76e-6 : 63e-6)) <= tol);
    CHECK(f2->delay_s && f2->nRange > 0 &&
          fabs(f2->delay_s[f2->nRange - 1] - (single ? 1000e-6 : 667e-6)) <= tol);
}

int main(int argc, char **argv)
{
    const char *mPath = argc > 1 ? argv[1] : "../radar_config.m";
    char buf[160], err[1024];
    int w, a, v;
    uint32_t r;

    /* 1) texts */
    board_format_command(buf, sizeof buf, 1, 0x02, 0x1C);
    CHECK(!strcmp(buf, "CNTL W 0x02 0x1C"));
    board_format_command(buf, sizeof buf, 0, 0x02, 0x55);
    CHECK(!strcmp(buf, "CNTL R 0x02 0x00"));
    board_format_reply(buf, sizeof buf, 1, 0x02, 0x1C, 0);
    CHECK(!strcmp(buf, "CNTL W 0x02 0x1C Returned Value = 0x00000000"));
    board_format_reply(buf, sizeof buf, 0, 0x02, 0, 0x1C);
    CHECK(!strcmp(buf, "CNTL R 0x02 0x00 Returned Value = 0x0000001C"));
    CHECK(board_parse_reply(buf, 0, 0x02, 0, &r) && r == 0x1C);
    CHECK(!board_parse_reply(buf, 0, 0x03, 0, &r));
    CHECK(board_parse_command("CNTL W 0x2D 0x03", &w, &a, &v) && w == 1 && a == 0x2D && v == 3);
    CHECK(board_parse_command(" CNTL R 0x00 0x00\r\n", &w, &a, &v) && w == 0 && a == 0);
    CHECK(!board_parse_command("CNTL X 0x00 0x00", &w, &a, &v));
    CHECK(!board_parse_command("CNTL W 0x00", &w, &a, &v));
    CHECK(!board_parse_command("CNTL W 0x00 0x01 junk", &w, &a, &v));
    CHECK(!board_parse_command("CNTL W 0x00 0x100", &w, &a, &v));
    CHECK(!board_parse_command("CNTL R 0x00 0x01", &w, &a, &v));
    CHECK(!board_parse_reply("CNTL R 0x02 0x00 Returned Value = 0x0000001C junk", 0, 0x02, 0, &r));
    CHECK(board_item_address(BOARD_STAGGER) == 0x05 && board_item_address(BOARD_OPMODE) == 0x28 &&
          board_item_address(BOARD_GAIN_J3) == 0x30 && board_item_address(BOARD_RPM) == 0x32);
    CHECK(!strcmp(board_item_name(BOARD_STAGGER), "Stagger Pattern") && !strcmp(board_item_name(BOARD_STC_MAIN), "STC Main"));

    /* 2) RDDC over TCP */
    const int boardPort = 50211;
    uint8_t regs[256] = { 0 };
    regs[0x02] = 20;
    regs[0x28] = 1;
    g_sim = board_sim_open(boardPort, 0, regs, 0, err, sizeof err);
    CHECK(g_sim != NULL);
    if (!g_sim) { printf("board_sim_open: %s\nFAIL\n", err); return 1; }
    check_tcp_stream(boardPort, 0);
    {
        BoardLink *l = board_link_open_tcp("127.0.0.1", boardPort, err, sizeof err);
        CHECK(l != NULL);
        if (!l) return 1;
        /* Withhold replies until both the original request and one retry time out. */
        CHECK(board_link_exchange(l, 1, 0x2D, 3, 0.05, 1, &r) == 0);
        int processed = 0;
        for (int i = 0; i < 20 && processed < 2; i++) processed += board_sim_poll(g_sim, 10, NULL);
        CHECK(processed == 2 && board_sim_register(g_sim, 0x2D) == 3);
        board_link_close(l);
    }

    /* 3) the modes of radar_config.m */
    BoardInfo bi;
    const char *sets[2] = { "cfg.board.host = '127.0.0.1';", "cfg.board.port = 50211;" };
    if (board_info_load(mPath, sets, 2, &bi, err, sizeof err) != 0) {
        printf("board_info_load: %s\nFAIL\n", err);
        return 1;
    }
    CHECK(!bi.tvr && bi.nModes == 3 && bi.modes[0].mode == 0 && bi.modes[2].mode == 2 && bi.port == 50211);
    CHECK(bi.fcMin_MHz == 150 && bi.fcMax_MHz == 200 && bi.nOperationModes == 4);
    const ModeInfo *m0 = board_mode_info(&bi, 0), *m1 = board_mode_info(&bi, 1);
    CHECK(m0 && m0->nCodes == 4 && m0->defaults.code == 1 && m0->defaults.f1_MHz == 170 && m0->nRpm == 2);
    CHECK(m1 && m1->nCodes == 0 && m1->defaults.code == 0);           /* LFM: no phase code */
    CHECK(m0 && m0->stcOptions[0] == 4 && m0->defaults.gain[3] == 1);
    ModeSettings s = m0->defaults;
    CHECK(board_settings_valid(&bi, 0, &s, err, sizeof err));
    s.code = 9;
    CHECK(!board_settings_valid(&bi, 0, &s, err, sizeof err));
    s = m0->defaults;
    s.f1_MHz = 220;
    CHECK(!board_settings_valid(&bi, 0, &s, err, sizeof err));

    /* RDDC readback at startup includes overrides, while reset uses mode defaults. */
    {
        BoardInfo overridden;
        const char *args[] = {
            "cfg.wave.short.fc_Hz=165e6; cfg.wave.long.fc_Hz=178e6; cfg.wave.short.codeIndex=4;",
            "cfg.ant.rpm=12; cfg.board.stc=[4 3 2 1]; cfg.board.gain=[2 3 4 1]; cfg.board.operationMode=4;",
            "cfg.prf.mode='staggered'; cfg.prf.staggerSet=3;"
        };
        uint8_t values[256];
        CHECK(board_info_load(mPath, args, 3, &overridden, err, sizeof err) == 0);
        board_initial_registers(&overridden, &overridden.initial, values);
        CHECK(values[0] == 0 && values[1] == 4 && values[2] == 15 && values[3] == 28 && values[5] == 3);
        CHECK(values[0x28] == 4 && values[0x29] == 4 && values[0x2F] == 4 && values[0x32] == 12);
        CHECK(overridden.modes[0].defaults.f1_MHz == 170 && overridden.modes[0].defaults.rpm == 6);
        const char *single[] = { "cfg.modes.active=1; cfg=apply_radar_mode(cfg);" };
        CHECK(board_info_load(mPath, single, 1, &overridden, err, sizeof err) == 0);
        board_initial_registers(&overridden, &overridden.initial, values);
        CHECK(values[0] == 1 && values[1] == 0 && values[2] == 0 && values[3] == 20 && values[5] == 0);
    }

    /* A mode change re-exports radar_config.m and loads the binary receiver configuration.
     * Preserve spaces and UTF-8 bytes in the dump folder for both UDP formats. */
    {
        const char *args[] = { "cfg.udp.dump.enable=true; cfg.udp.dump.folder='PRI logs/\xD9\xBE';" };
        BoardInfo capture;
        CHECK(board_info_load(mPath, args, 1, &capture, err, sizeof err) == 0);
        const int limits[] = {-1, 0, 1, INT32_MAX};
        const int slot = capture.nSets++;
        for (int tvr = 0; tvr <= 1; tvr++) {
            capture.tvr = tvr;
            for (size_t i = 0; i < sizeof limits / sizeof limits[0]; i++) {
                RadarConfig cfg = {0};
                snprintf(capture.sets[slot], sizeof capture.sets[slot], "cfg.udp.dump.maxPris=%d;", limits[i]);
                CHECK(board_build_config(&capture, 1, &m1->defaults, &cfg, err, sizeof err) == 0);
                CHECK(cfg.udpFormat == (tvr ? UDP_FORMAT_VBDR : UDP_FORMAT_RDDC));
                CHECK(cfg.udpDumpMaxPris == limits[i]);
                CHECK(!strcmp(cfg.udpDumpFolder, limits[i] ? "PRI logs/\xD9\xBE" : ""));
                radar_config_free(&cfg);
            }
        }
        const char *invalid[] = {"-2", "0.5", "2147483648", "NaN", "Inf", "[]", "[1 2]", "'1'"};
        for (size_t i = 0; i < sizeof invalid / sizeof invalid[0]; i++) {
            RadarConfig cfg = {0};
            snprintf(capture.sets[slot], sizeof capture.sets[slot], "cfg.udp.dump.maxPris=%s;", invalid[i]);
            CHECK(board_build_config(&capture, 1, &m1->defaults, &cfg, err, sizeof err) != 0);
            CHECK(strstr(err, "cfg.udp.dump.maxPris") != NULL);
            radar_config_free(&cfg);
        }
    }

    /* 4) the control thread */
    RadarConfig cfg0;
    memset(&cfg0, 0, sizeof cfg0);
    CHECK(board_build_config(&bi, 0, &m0->defaults, &cfg0, err, sizeof err) == 0);
    CHECK(cfg0.udpDumpFolder[0] == '\0' && cfg0.udpDumpMaxPris == -1);  /* no dump records */
    ModeSettings cur;
    board_settings_of_config(&bi, &cfg0, &cur);
    CHECK(cur.code == 1 && cur.f1_MHz == 170 && cur.f2_MHz == 170 && fabs(cur.rpm - 6) < 1e-9);
    bi.modes[0].stcOptions[2] = 2;    /* J1 and J3 accept 3, J2 does not */
    BoardControl *bc = board_control_start(&bi, 0, &cur, err, sizeof err);
    CHECK(bc != NULL);
    if (!bc) { printf("board_control_start: %s\nFAIL\n", err); return 1; }
    BoardState st;
    RadarConfig next;
    int mode;
    char text[300];

    board_sim_set_register(g_sim, 0x01, 1);              /* the board as the receiver, but STC Main 2 */
    board_sim_set_register(g_sim, 0x02, 20);
    board_sim_set_register(g_sim, 0x03, 20);
    board_sim_set_register(g_sim, 0x29, 2);
    for (int k = 0x2A; k <= 0x30; k++) board_sim_set_register(g_sim, k, 1);
    board_control_request(bc, BOARD_REQ_CHECK, 0, 0, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 1 && strstr(st.status, "STC Main: board 2, receiver 1"));
    CHECK(!board_control_take_config(bc, &next, &mode, NULL));    /* the check sends nothing */

    board_control_request(bc, BOARD_REQ_SET, BOARD_CODE, 3, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 0 && st.cur.code == 3 && board_sim_register(g_sim, 0x01) == 3);
    CHECK(board_control_take_config(bc, &next, &mode, NULL) && mode == 0 && next.codeIndex[0] == 3);
    radar_config_free(&next);

    const double invalid[] = {3, 1.5, NAN, 256};
    for (size_t i = 0; i < sizeof invalid / sizeof invalid[0]; i++) {
        set_aux(bc, &st, BOARD_STC_J1, invalid[i], 0);
        CHECK(st.level == 2);
    }
    check_channels(st.cur.stc, BOARD_STC_MAIN, 1, 1, 1);

    g_timeoutAddr = board_item_address(BOARD_STC_J1);
    set_aux(bc, &st, BOARD_STC_J1, 2, 1);
    CHECK(st.level == 2 && strstr(st.status, "STC J1"));
    check_channels(st.cur.stc, BOARD_STC_MAIN, 1, 2, 2);
    g_timeoutAddr = -1;
    set_aux(bc, &st, BOARD_STC_J1, 2, 1);
    CHECK(st.level == 0);
    check_channels(st.cur.stc, BOARD_STC_MAIN, 2, 2, 2);
    check_channels(st.cur.gain, BOARD_GAIN_MAIN, 1, 1, 1);

    g_commands = 0;
    CHECK(board_control_request(bc, BOARD_REQ_SET_AUX, BOARD_STC_J1, 2, NULL) == 0);
    CHECK(board_control_request(bc, BOARD_REQ_SET_AUX, BOARD_GAIN_J1, 2, NULL) == 0);
    wait_idle(bc, &st);
    CHECK(st.level == 0 && g_commands == 12);
    for (int i = 0; i < 6; i++) {
        const int first = i < 3 ? BOARD_STC_J1 : BOARD_GAIN_J1;
        const int addr = board_item_address(first + i % 3);
        CHECK(g_sequence[2 * i] == addr && g_sequence[2 * i + 1] == -addr);
    }
    check_channels(st.cur.gain, BOARD_GAIN_MAIN, 2, 2, 2);
    g_heldAddr = board_item_address(BOARD_GAIN_J2);
    set_aux(bc, &st, BOARD_GAIN_J1, 3, 1);
    CHECK(st.level == 2 && strstr(st.status, "Gain J2"));
    check_channels(st.cur.gain, BOARD_GAIN_MAIN, 3, 1, 3);      /* observed J2 differs from both 2 and 3 */
    g_heldAddr = -1;
    set_aux(bc, &st, BOARD_GAIN_J1, 3, 1);
    CHECK(st.level == 0);
    check_channels(st.cur.gain, BOARD_GAIN_MAIN, 3, 3, 3);
    check_channels(st.cur.stc, BOARD_STC_MAIN, 2, 2, 2);
    CHECK(st.cur.stc[0] == 1 && board_sim_register(g_sim, 0x29) == 2);
    CHECK(st.cur.gain[0] == 1 && board_sim_register(g_sim, 0x2D) == 1);
    CHECK(!board_control_take_config(bc, &next, &mode, NULL));

    board_control_request(bc, BOARD_REQ_SET, BOARD_GAIN_J2, 4, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 0 && st.cur.gain[2] == 4 && board_sim_register(g_sim, 0x2F) == 4);
    CHECK(!board_control_take_config(bc, &next, &mode, NULL));    /* the processing does not change */

    board_control_request(bc, BOARD_REQ_SET, BOARD_F2, 175, NULL);
    wait_idle(bc, &st);
    CHECK(st.cur.f2_MHz == 175 && board_sim_register(g_sim, 0x03) == 25);
    CHECK(board_control_request(bc, BOARD_REQ_SET, BOARD_F1, 1000, NULL) == -2);   /* above fcMax: refused */
    CHECK(board_control_request(bc, BOARD_REQ_SET, BOARD_F2, 10, NULL) == -2);     /* below fcMin: refused */
    CHECK(board_control_take_config(bc, &next, &mode, NULL) && fabs(next.pulse[PULSE_LONG].fc_Hz - 175e6) < 1);
    radar_config_free(&next);

    board_control_request(bc, BOARD_REQ_SET, BOARD_MODE, 2, NULL);           /* long-range mode */
    wait_idle(bc, &st);
    CHECK(st.mode == 2 && board_sim_register(g_sim, 0x00) == 2 && st.cur.code == 0);
    CHECK(board_control_take_config(bc, &next, &mode, NULL) && mode == 2 && next.radarMode == 2 && next.nDdc == 3556);
    radar_config_free(&next);

    board_control_request(bc, BOARD_REQ_SET, BOARD_MODE, 0, NULL);           /* back: the kept settings */
    wait_idle(bc, &st);
    CHECK(st.mode == 0 && st.cur.code == 3 && st.cur.gain[2] == 4 && st.cur.f2_MHz == 175);
    CHECK(board_sim_register(g_sim, 0x01) == 3);
    check_channels(st.cur.stc, BOARD_STC_MAIN, 2, 2, 2);
    check_channels(st.cur.gain, BOARD_GAIN_MAIN, 3, 4, 3);
    CHECK(board_control_take_config(bc, &next, &mode, NULL) && mode == 0 && next.codeIndex[1] == 3);
    radar_config_free(&next);

    board_control_request(bc, BOARD_REQ_SET, BOARD_OPMODE, 3, NULL);
    wait_idle(bc, &st);
    CHECK(st.opMode == 3 && board_sim_register(g_sim, 0x28) == 3);

    const char *file = "test_board_settings.mat";
    board_control_request(bc, BOARD_REQ_EXPORT, 0, 0, file);
    wait_idle(bc, &st);
    CHECK(st.level == 0);
    board_control_request(bc, BOARD_REQ_RESET_ALL, 0, 0, NULL);
    wait_idle(bc, &st);
    CHECK(st.mode == 0 && st.cur.code == 1 && st.cur.gain[2] == 1 && board_sim_register(g_sim, 0x2F) == 1);
    while (board_control_take_config(bc, &next, &mode, NULL)) radar_config_free(&next);
    board_control_request(bc, BOARD_REQ_IMPORT, 0, 0, file);
    wait_idle(bc, &st);
    CHECK(st.level == 0 && st.cur.code == 3 && st.opMode == 3);
    check_channels(st.cur.stc, BOARD_STC_MAIN, 2, 2, 2);
    check_channels(st.cur.gain, BOARD_GAIN_MAIN, 3, 4, 3);
    while (board_control_take_config(bc, &next, &mode, NULL)) radar_config_free(&next);
    remove(file);
    board_control_request(bc, BOARD_REQ_IMPORT, 0, 0, "no_such_file.mat");
    wait_idle(bc, &st);
    CHECK(st.level == 2 && st.cur.code == 3);

    g_timeoutAddr = board_item_address(BOARD_GAIN_J2);
    board_control_request(bc, BOARD_REQ_RESET_MODE, 0, 0, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 2 && strstr(st.status, "Gain J2"));
    check_channels(st.cur.gain, BOARD_GAIN_MAIN, 1, 4, 1);
    CHECK(board_control_take_config(bc, &next, &mode, &cur));
    CHECK(cur.gain[1] == 1 && cur.gain[2] == 4 && cur.gain[3] == 1);
    radar_config_free(&next);
    g_timeoutAddr = -1;
    board_control_request(bc, BOARD_REQ_SET, BOARD_MODE, 2, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 0 && st.mode == 2);
    board_control_request(bc, BOARD_REQ_SET, BOARD_MODE, 0, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 0 && st.mode == 0);
    check_channels(st.cur.gain, BOARD_GAIN_MAIN, 1, 4, 1);       /* remembered across modes */
    while (board_control_take_config(bc, &next, &mode, NULL)) radar_config_free(&next);

    g_simOn = 0;                                         /* the board does not answer */
    board_control_request(bc, BOARD_REQ_SET, BOARD_STC_J1, 2, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 2 && strstr(st.status, "did not respond") && st.cur.stc[1] == 1);
    board_control_request(bc, BOARD_REQ_SET, BOARD_MODE, 1, NULL);
    wait_idle(bc, &st);
    CHECK(st.mode == 0 && strstr(st.status, "stays in mode 0"));
    CHECK(!board_control_take_config(bc, &next, &mode, NULL));

    /* The same RDDC controller reconnects after the timeouts. */
    g_simOn = 1;
    board_control_request(bc, BOARD_REQ_SET, BOARD_GAIN_MAIN, 2, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 0 && st.cur.gain[0] == 2 && board_sim_register(g_sim, 0x2D) == 2);

    int nNotes = 0;
    while (board_control_take_note(bc, text, sizeof text)) nNotes++;
    CHECK(nNotes >= 6);
    board_control_stop(bc);
    board_sim_close(g_sim);
    radar_config_free(&cfg0);

    /* 5) TVR replies over the same TCP connection and only uses five registers. */
    bi.port = 50212;
    g_sim = board_sim_open(bi.port, 1, regs, 0, err, sizeof err);
    CHECK(g_sim != NULL);
    if (!g_sim) return 1;
    BoardLink *invalidLink = board_link_open_tcp("127.0.0.1", bi.port, err, sizeof err);
    CHECK(invalidLink != NULL);
    if (!invalidLink) return 1;
    /* No simulator poll during an exchange: timeout closes that connection.
     * Ignore the number of frames counted for rejected commands. */
    CHECK(board_link_exchange(invalidLink, 1, 0x03, 1, 0.05, 0, &r) == 0);
    board_sim_poll(g_sim, 10, NULL);
    CHECK(board_link_exchange(invalidLink, 1, 0x02, 51, 0.05, 0, &r) == 0);
    board_link_close(invalidLink);
    board_sim_poll(g_sim, 10, NULL);
    CHECK(board_sim_register(g_sim, 0x03) == 0 && board_sim_register(g_sim, 0x02) == 20);
    check_tcp_stream(bi.port, 1);
    bi.tvr = 1;    /* same override as --format vbdr */
    bi.sendRpm = 1;
    CHECK(!board_mode_info(&bi, 2));
    s = m0->defaults;
    s.f1_MHz++;
    CHECK(!board_settings_valid(&bi, 0, &s, err, sizeof err));
    bc = board_control_start(&bi, 0, &m0->defaults, err, sizeof err);
    CHECK(bc != NULL);
    if (!bc) return 1;
    g_commands = 0;
    memset(g_reads, 0, sizeof g_reads);
    board_control_request(bc, BOARD_REQ_CHECK, 0, 0, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 0 && g_commands == 5 && g_reads[0] && g_reads[1] && g_reads[2] && g_reads[5] && g_reads[40]);
    CHECK(board_control_request(bc, BOARD_REQ_SET, BOARD_F2, 175, NULL) == -2);
    CHECK(board_control_request(bc, BOARD_REQ_SET, BOARD_GAIN_MAIN, 2, NULL) == -2);
    CHECK(board_control_request(bc, BOARD_REQ_SET_AUX, BOARD_STC_J1, 2, NULL) == -2);
    CHECK(board_control_request(bc, BOARD_REQ_SET, BOARD_EXT_TRIG, 1, NULL) == -2);
    CHECK(board_control_request(bc, BOARD_REQ_SET, BOARD_RF, 201, NULL) == -2);
    board_control_request(bc, BOARD_REQ_SET, BOARD_MODE, 2, NULL);
    wait_idle(bc, &st);
    CHECK(st.mode == 0 && st.level == 2 && g_commands == 5);
    board_control_request(bc, BOARD_REQ_SET, BOARD_OPMODE, 0, NULL);
    wait_idle(bc, &st);
    CHECK(st.opMode == 0 && board_sim_register(g_sim, 0x28) == 0);
    board_control_request(bc, BOARD_REQ_SET, BOARD_OPMODE, 2, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 2 && st.opMode == 0 && board_sim_register(g_sim, 0x28) == 0);
    board_control_request(bc, BOARD_REQ_SET, BOARD_CODE, 4, NULL);  /* pair 4 -> index 3 */
    wait_idle(bc, &st);
    CHECK(st.level == 0 && board_sim_register(g_sim, 0x01) == 3);
    CHECK(board_control_take_config(bc, &next, &mode, NULL) && next.udpFormat == UDP_FORMAT_VBDR &&
          next.codeIndex[0] == 4 && next.codeIndex[1] == 4);
    check_tvr_timing(&next, 0);
    radar_config_free(&next);
    board_control_request(bc, BOARD_REQ_SET, BOARD_RF, 178, NULL);
    wait_idle(bc, &st);
    CHECK(st.level == 0 && board_sim_register(g_sim, 0x02) == 0x1C);
    CHECK(board_control_take_config(bc, &next, &mode, NULL) && next.pulse[0].fc_Hz == 178e6 && next.pulse[1].fc_Hz == 178e6);
    radar_config_free(&next);
    g_commands = 0;
    memset(g_writes, 0, sizeof g_writes);
    board_control_request(bc, BOARD_REQ_SET, BOARD_MODE, 1, NULL);
    wait_idle(bc, &st);
    CHECK(st.mode == 1 && g_commands == 8 && g_writes[0] && g_writes[1] && g_writes[2] && g_writes[5]);
    CHECK(board_sim_register(g_sim, 0x01) == 0 && board_sim_register(g_sim, 0x02) == 20);
    CHECK(board_control_take_config(bc, &next, &mode, NULL) && mode == 1);
    check_tvr_timing(&next, 1);
    radar_config_free(&next);
    board_control_request(bc, BOARD_REQ_SET, BOARD_RF, 200, NULL);
    wait_idle(bc, &st);
    CHECK(st.cur.f1_MHz == 0 && st.cur.f2_MHz == 200 && board_sim_register(g_sim, 0x02) == 50);
    board_control_stop(bc);
    board_sim_close(g_sim);
    if (g_failures) {
        printf("FAIL (%d checks failed)\n", g_failures);
        return 1;
    }
    printf("PASS\n");
    return 0;
}
