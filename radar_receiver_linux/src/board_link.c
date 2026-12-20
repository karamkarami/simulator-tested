/*
 * board_link.c - the ASCII commands of the VBDR board over TCP: the client of the receiver
 * (board_link_*) and the simulator acting as the board (board_sim_*), with the text of the
 * commands and answers (README "VBDR stream and board control"):
 *
 *   write:  "CNTL W 0x02 0x1C"  ->  "CNTL W 0x02 0x1C Returned Value = 0x00000000"
 *   read:   "CNTL R 0x02 0x00"  ->  "CNTL R 0x02 0x00 Returned Value = 0x0000001C"
 *
 * The TVR board listens on TCP port 5000. Commands and replies share one stream.
 * The RDDC simulator keeps its UDP commands and separate reply port.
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
typedef SOCKET sock_t;
#  define BAD_SOCKET   INVALID_SOCKET
#  define close_socket closesocket
#else
#  ifndef _POSIX_C_SOURCE
#    define _POSIX_C_SOURCE 200809L
#  endif
#  include <arpa/inet.h>
#  include <errno.h>
#  include <fcntl.h>
#  include <netdb.h>
#  include <netinet/in.h>
#  include <netinet/tcp.h>
#  include <sys/select.h>
#  include <sys/socket.h>
#  include <unistd.h>
typedef int sock_t;
#  define BAD_SOCKET   (-1)
#  define close_socket close
#endif

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "radar_rx.h"

/* ------------------------------------------------------------------------ */
/* Registers and texts                                                       */
/* ------------------------------------------------------------------------ */

static const struct { int address; const char *name, *reg; } g_items[BOARD_N_ITEMS] = {
    { 0x00, "Radar Mode",      "Radar_Mode" },
    { 0x01, "Phase Code",      "Code_index" },
    { 0x02, "F1",              "RF_Frequency" },
    { 0x03, "F2",              "F2_Freq" },
    { 0x05, "Stagger Pattern", "PRT_index" },
    { 0x28, "Operation Mode",  "Operation_Mode" },
    { 0x29, "STC Main",        "STC_Main" },
    { 0x2A, "STC J1",          "STC_J1" },
    { 0x2B, "STC J2",          "STC_J2" },
    { 0x2C, "STC J3",          "STC_J3" },
    { 0x2D, "Gain Main",       "Gain_Main" },
    { 0x2E, "Gain J1",         "Gain_J1" },
    { 0x2F, "Gain J2",         "Gain_J2" },
    { 0x30, "Gain J3",         "Gain_J3" },
    { 0x32, "RPM",             "RPM (simulator)" },
    { 0x02, "RF Frequency",    "RF_Frequency" },
    { 0x31, "Ext Trig",        "Ext_Trig" },
};

int board_item_address(int item)
{
    return item >= 0 && item < BOARD_N_ITEMS ? g_items[item].address : -1;
}

const char *board_item_name(int item)
{
    return item >= 0 && item < BOARD_N_ITEMS ? g_items[item].name : "unknown";
}

const char *board_register_name(int address)
{
    for (int i = 0; i < BOARD_N_ITEMS; i++)
        if (g_items[i].address == address) return g_items[i].reg;
    return "unknown";
}

void board_format_command(char *buf, size_t len, int write, int address, int value)
{
    snprintf(buf, len, "CNTL %c 0x%02X 0x%02X", write ? 'W' : 'R', address & 0xFF, write ? value & 0xFF : 0);
}

void board_format_reply(char *buf, size_t len, int write, int address, int value, uint32_t returned)
{
    char cmd[64];
    board_format_command(cmd, sizeof cmd, write, address, value);
    snprintf(buf, len, "%s Returned Value = 0x%08X", cmd, (unsigned)returned);
}

/* Skips spaces; reads "0x<hex>" (1 ... 8 digits). Returns the position after it, NULL if none. */
static const char *read_hex(const char *p, unsigned long *v, int digits)
{
    while (*p == ' ' || *p == '\t') p++;
    if (p[0] != '0' || (p[1] != 'x' && p[1] != 'X') || !isxdigit((unsigned char)p[2])) return NULL;
    char *end;
    *v = strtoul(p + 2, &end, 16);
    return end - (p + 2) <= digits ? end : NULL;
}

int board_parse_command(const char *text, int *write, int *address, int *value)
{
    const char *p = text;
    while (*p == ' ' || *p == '\t') p++;
    if (strncmp(p, "CNTL", 4) != 0 || (p[4] != ' ' && p[4] != '\t')) return 0;
    p += 4;
    while (*p == ' ' || *p == '\t') p++;
    const char op = (char)toupper((unsigned char)*p);
    if (op != 'W' && op != 'R') return 0;
    p++;
    unsigned long a, v;
    if ((*p != ' ' && *p != '\t') || !(p = read_hex(p, &a, 2)) ||
        (*p != ' ' && *p != '\t') || !(p = read_hex(p, &v, 2)) || (op == 'R' && v)) return 0;
    while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n' || *p == 0) {
        if (*p == 0) {
            *write = op == 'W';
            *address = (int)a;
            *value = (int)(v & 0xFF);
            return 1;
        }
        p++;
    }
    return 0;
}

int board_parse_reply(const char *text, int write, int address, int value, uint32_t *returned)
{
    char cmd[64];
    board_format_command(cmd, sizeof cmd, write, address, value);
    const size_t n = strlen(cmd);
    if (strncmp(text, cmd, n) != 0) return 0;
    const char *p = text + n;
    while (*p == ' ') p++;
    static const char key[] = "Returned Value";
    if (strncmp(p, key, sizeof key - 1) != 0) return 0;
    p += sizeof key - 1;
    while (*p == ' ') p++;
    if (*p != '=') return 0;
    unsigned long r;
    if (!(p = read_hex(p + 1, &r, 8))) return 0;
    while (isspace((unsigned char)*p)) p++;
    if (*p) return 0;
    *returned = (uint32_t)r;
    return 1;
}

/* ------------------------------------------------------------------------ */
/* Sockets                                                                   */
/* ------------------------------------------------------------------------ */

static int net_start(void)
{
#ifdef _WIN32
    WSADATA wsa;
    return WSAStartup(MAKEWORD(2, 2), &wsa) == 0;
#else
    return 1;
#endif
}

static void net_stop(void)
{
#ifdef _WIN32
    WSACleanup();
#endif
}

static int resolve(const char *host, int port, int type, struct sockaddr_in *addr)
{
    memset(addr, 0, sizeof *addr);
    addr->sin_family = AF_INET;
    addr->sin_port = htons((uint16_t)port);
    if (inet_pton(AF_INET, host, &addr->sin_addr) == 1) return 1;
    struct addrinfo hints, *res = NULL;
    memset(&hints, 0, sizeof hints);
    hints.ai_family = AF_INET;
    hints.ai_socktype = type;
    if (getaddrinfo(host, NULL, &hints, &res) != 0 || !res) return 0;
    addr->sin_addr = ((struct sockaddr_in *)res->ai_addr)->sin_addr;
    freeaddrinfo(res);
    return 1;
}

/* TVR uses fixed-width ASCII, without a length prefix or a required terminator. */
enum { COMMAND_BYTES = 16, REPLY_BYTES = 44, MAX_CLIENTS = 8 };

static int nonblocking(sock_t s)
{
#ifdef _WIN32
    u_long on = 1;
    return ioctlsocket(s, FIONBIO, &on) == 0;
#else
    if (s >= FD_SETSIZE) return 0;
    const int flags = fcntl(s, F_GETFL, 0);
    return flags >= 0 && fcntl(s, F_SETFL, flags | O_NONBLOCK) == 0;
#endif
}

static int tcp_prepare(sock_t s)
{
    const int yes = 1;
#ifdef SO_NOSIGPIPE
    if (setsockopt(s, SOL_SOCKET, SO_NOSIGPIPE, &yes, sizeof yes) != 0) return 0;
#endif
    setsockopt(s, IPPROTO_TCP, TCP_NODELAY, (const char *)&yes, sizeof yes);
    return nonblocking(s);
}

static int would_block(void)
{
#ifdef _WIN32
    const int e = WSAGetLastError();
    return e == WSAEWOULDBLOCK || e == WSAEINPROGRESS || e == WSAEINTR;
#else
    return errno == EAGAIN || errno == EWOULDBLOCK || errno == EINPROGRESS || errno == EINTR;
#endif
}

static sock_t bound_socket(int port, int tcp, char *err, size_t errLen)
{
    const char *protocol = tcp ? "TCP" : "UDP";
    sock_t s = socket(AF_INET, tcp ? SOCK_STREAM : SOCK_DGRAM, 0);
    if (s == BAD_SOCKET) {
        snprintf(err, errLen, "cannot create a %s socket", protocol);
        return BAD_SOCKET;
    }
#ifndef _WIN32
    if (tcp) {
        const int yes = 1;
        setsockopt(s, SOL_SOCKET, SO_REUSEADDR, &yes, sizeof yes);
    }
#endif
    struct sockaddr_in a;
    memset(&a, 0, sizeof a);
    a.sin_family = AF_INET;
    a.sin_addr.s_addr = htonl(INADDR_ANY);
    a.sin_port = htons((uint16_t)port);
    if (bind(s, (struct sockaddr *)&a, (socklen_t)sizeof a) != 0 ||
        (tcp && (!nonblocking(s) || listen(s, MAX_CLIENTS) != 0))) {
        snprintf(err, errLen, "cannot bind %s port %d (in use?)", protocol, port);
        close_socket(s);
        return BAD_SOCKET;
    }
    return s;
}

static struct timeval wait_time(double ms)
{
    struct timeval tv;
    if (ms < 0) ms = 0;
    tv.tv_sec = (long)(ms / 1000.0);
    tv.tv_usec = (long)((ms - 1000.0 * (double)tv.tv_sec) * 1000.0);
    return tv;
}

/* Windows reports a failed nonblocking connect in the exception set. */
static int wait_socket(sock_t s, int writing, double ms)
{
    fd_set set, errors;
    FD_ZERO(&set);
    FD_SET(s, &set);
    errors = set;
    struct timeval tv = wait_time(ms);
    const int r = select((int)s + 1, writing ? NULL : &set, writing ? &set : NULL, &errors, &tv);
    return r < 0 || FD_ISSET(s, &errors) ? -1 : r > 0;
}

/* Nonblocking helpers return 1 for a complete frame, 0 when more I/O is
 * needed and -1 on disconnect or error. Never read into the next frame. */
static int tcp_read(sock_t s, char *buf, int size, int *used)
{
    const int n = (int)recv(s, buf + *used, size - *used, 0);
    if (n <= 0) return n < 0 && would_block() ? 0 : -1;
    const int end = *used + n;
    /* Synchronize on the ASCII prefix even after garbage or a delimiter.
     * An incomplete prefix, like the rest of a frame, can span reads. */
    static const char prefix[] = "CNTL ";
    for (int i = *used; i < end; i++) {
        const char c = buf[i];
        if (c == '\r' || c == '\n' || c == '\0') {
            *used = 0;
            continue;
        }
        if (*used < (int)sizeof prefix - 1 && c != prefix[*used]) {
            *used = 0;
            if (c != prefix[0]) continue;
        }
        buf[(*used)++] = c;
    }
    if (*used < size) return 0;
    buf[size] = 0;
    *used = 0;
    return 1;
}

static int tcp_write(sock_t s, const char *buf, int size, int *sent)
{
    int flags = 0;
#ifdef MSG_NOSIGNAL
    flags = MSG_NOSIGNAL;
#endif
    const int n = (int)send(s, buf + *sent, size - *sent, flags);
    if (n <= 0) return n < 0 && would_block() ? 0 : -1;
    *sent += n;
    return *sent == size;
}

/* Receives one datagram as a 0-terminated text (at most len - 1 bytes). Returns its length or -1. */
static int recv_text(sock_t s, char *buf, size_t len)
{
    const int n = (int)recvfrom(s, buf, (int)len - 1, 0, NULL, NULL);
    if (n < 0) return -1;
    buf[n] = 0;
    return n;
}

/* ------------------------------------------------------------------------ */
/* Client                                                                    */
/* ------------------------------------------------------------------------ */

struct BoardLink {
    sock_t             sock;
    struct sockaddr_in board;
    int                tcp;
};

static BoardLink *open_link(const char *host, int port, int replyPort, int tcp, char *err, size_t errLen)
{
    if (!net_start()) {
        snprintf(err, errLen, "WSAStartup failed");
        return NULL;
    }
    BoardLink *l = calloc(1, sizeof *l);
    if (!l) { net_stop(); snprintf(err, errLen, "out of memory"); return NULL; }
    if (!resolve(host, port, tcp ? SOCK_STREAM : SOCK_DGRAM, &l->board)) {
        snprintf(err, errLen, "unknown board address %s", host);
        free(l);
        net_stop();
        return NULL;
    }
    l->tcp = tcp;
    l->sock = BAD_SOCKET;
    if (tcp) return l;   /* connect on the control thread, not the UI thread */
    l->sock = bound_socket(replyPort, 0, err, errLen);
    if (l->sock == BAD_SOCKET) {
        free(l);
        net_stop();
        return NULL;
    }
    return l;
}

BoardLink *board_link_open(const char *host, int port, int replyPort, char *err, size_t errLen)
{
    return open_link(host, port, replyPort, 0, err, errLen);
}

BoardLink *board_link_open_tcp(const char *host, int port, char *err, size_t errLen)
{
    return open_link(host, port, 0, 1, err, errLen);
}

static int tcp_exchange(BoardLink *l, const char *cmd, int write, int address, int value,
                        double deadline, uint32_t *returned)
{
    if (l->sock == BAD_SOCKET) {
        l->sock = socket(AF_INET, SOCK_STREAM, IPPROTO_TCP);
        if (l->sock == BAD_SOCKET || !tcp_prepare(l->sock)) return -1;
        if (connect(l->sock, (struct sockaddr *)&l->board, sizeof l->board) != 0) {
            if (!would_block()) return -1;
            const int ready = wait_socket(l->sock, 1, (deadline - now_seconds()) * 1e3);
            if (ready <= 0) return ready;
            int error = 0;
            socklen_t len = sizeof error;
            if (getsockopt(l->sock, SOL_SOCKET, SO_ERROR, (char *)&error, &len) != 0 || error) return -1;
        }
    }

    char reply[REPLY_BYTES + 1];
    int sent = 0, used = 0;
    for (;;) {
        const double left = deadline - now_seconds();
        if (left <= 0) return 0;
        const int ready = wait_socket(l->sock, sent < COMMAND_BYTES, left * 1e3);
        if (ready <= 0) return ready;
        if (sent < COMMAND_BYTES) {
            if (tcp_write(l->sock, cmd, COMMAND_BYTES, &sent) < 0) return -1;
        } else {
            const int r = tcp_read(l->sock, reply, REPLY_BYTES, &used);
            if (r < 0) return -1;
            if (r && board_parse_reply(reply, write, address, value, returned)) return 1;
        }
    }
}

int board_link_exchange(BoardLink *l, int write, int address, int value, double timeout_s, int retries,
                        uint32_t *returned)
{
    char cmd[64], buf[512];
    board_format_command(cmd, sizeof cmd, write, address, value);
    if (l->tcp) {
        int result = 0;
        for (int attempt = 0; attempt <= retries; attempt++) {
            result = tcp_exchange(l, cmd, write, address, value, now_seconds() + timeout_s, returned);
            if (result == 1) break;
            /* A late or partial answer must never be used by a later command. */
            if (l->sock != BAD_SOCKET) close_socket(l->sock);
            l->sock = BAD_SOCKET;
        }
        return result;
    }
    while (wait_socket(l->sock, 0, 0) > 0 && recv_text(l->sock, buf, sizeof buf) >= 0) {}   /* old answers */
    for (int attempt = 0; attempt <= retries; attempt++) {
        if (sendto(l->sock, cmd, (int)strlen(cmd), 0, (const struct sockaddr *)&l->board, (socklen_t)sizeof l->board) < 0)
            return -1;
        const double deadline = now_seconds() + timeout_s;
        for (;;) {
            const double left_ms = (deadline - now_seconds()) * 1e3;
            if (left_ms <= 0) break;
            const int r = wait_socket(l->sock, 0, left_ms);
            if (r < 0) return -1;
            if (r == 0) continue;
            if (recv_text(l->sock, buf, sizeof buf) < 0) continue;   /* e.g. ICMP unreachable (Windows) */
            if (board_parse_reply(buf, write, address, value, returned)) return 1;
        }
    }
    return 0;
}

void board_link_close(BoardLink *l)
{
    if (!l) return;
    if (l->sock != BAD_SOCKET) close_socket(l->sock);
    free(l);
    net_stop();
}

/* ------------------------------------------------------------------------ */
/* The simulator as the board                                                */
/* ------------------------------------------------------------------------ */

typedef struct {
    sock_t sock;
    char cmd[COMMAND_BYTES + 1], reply[REPLY_BYTES + 1];
    int used, sent, replying;
} BoardClient;

struct BoardSim {
    BoardClient        clients[MAX_CLIENTS];
    sock_t             sock;
    struct sockaddr_in reply;
    uint8_t            regs[256];
    int                verbose, tvr;
};

/* Table of control registers in the TVR protocol. Unsupported requests leave the board unchanged. */
static int tvr_command_valid(const char *cmd, int address, int value)
{
    /* The shared parser also accepts short hex fields for RDDC. In the
     * 16-byte TVR frame both fields must have exactly two digits. */
    if (cmd[6] != ' ' || cmd[11] != ' ' ||
        !isxdigit((unsigned char)cmd[9]) || !isxdigit((unsigned char)cmd[10]) ||
        !isxdigit((unsigned char)cmd[14]) || !isxdigit((unsigned char)cmd[15])) return 0;
    switch (address) {
    case 0x00: case 0x28: return value <= 1;
    case 0x01: case 0x05: return value <= 3;
    case 0x02:            return value <= 50;    /* 150 ... 200 MHz */
    default:              return 0;
    }
}

BoardSim *board_sim_open(int port, const char *replyHost, int replyPort, const uint8_t *regs, int verbose,
                         char *err, size_t errLen)
{
    if (!net_start()) {
        snprintf(err, errLen, "WSAStartup failed");
        return NULL;
    }
    BoardSim *b = calloc(1, sizeof *b);
    if (!b) { net_stop(); snprintf(err, errLen, "out of memory"); return NULL; }
    b->tvr = replyHost == NULL;
    if (!b->tvr && !resolve(replyHost, replyPort, SOCK_DGRAM, &b->reply)) {
        snprintf(err, errLen, "unknown address %s of the receiver PC", replyHost);
        free(b);
        net_stop();
        return NULL;
    }
    for (int i = 0; i < MAX_CLIENTS; i++) b->clients[i].sock = BAD_SOCKET;
    b->sock = bound_socket(port, b->tvr, err, errLen);
    if (b->sock == BAD_SOCKET) {
        free(b);
        net_stop();
        return NULL;
    }
    if (regs) memcpy(b->regs, regs, sizeof b->regs);
    b->verbose = verbose;
    if (verbose && b->tvr)
        fprintf(stderr, "TVR board commands: listening on TCP port %d\n", port);
    else if (verbose)
        fprintf(stderr, "Board commands: listening on UDP port %d, answers to %s:%d\n", port, replyHost, replyPort);
    return b;
}

static int answer(BoardSim *b, char *cmd, char *reply, size_t len, uint32_t *written)
{
    int write, address, value;
    if (!board_parse_command(cmd, &write, &address, &value) || (b->tvr && !tvr_command_valid(cmd, address, value))) {
        if (b->verbose) fprintf(stderr, "board command: unknown \"%.80s\"\n", cmd);
        return 0;
    }
    if (write) {
        b->regs[address] = (uint8_t)value;
        if (written) written[address / 32] |= 1u << (address % 32);
        if (b->verbose) fprintf(stderr, "board command: write %s (0x%02X) = %d\n", board_register_name(address), address, value);
    } else if (b->verbose) {
        fprintf(stderr, "board command: read  %s (0x%02X) -> %d\n", board_register_name(address), address, b->regs[address]);
    }
    /* Echo the exact command, including the spelling of hexadecimal digits. */
    cmd[strcspn(cmd, "\r\n")] = 0;
    snprintf(reply, len, "%s Returned Value = 0x%08X", cmd, write ? 0u : (unsigned)b->regs[address]);
    return 1;
}

/* Keep incomplete reads and unsent replies per connection. A slow peer must
 * never stall the simulator or prevent another receiver from connecting. */
static int poll_tcp(BoardSim *b, int wait_ms, uint32_t *written)
{
    const double deadline = now_seconds() + wait_ms * 1e-3;
    int count = 0;
    for (int guard = 0; guard < 256; guard++) {
        fd_set reads, writes;
        FD_ZERO(&reads);
        FD_ZERO(&writes);
        FD_SET(b->sock, &reads);
        sock_t highest = b->sock;
        BoardClient *slot = NULL;
        for (int i = 0; i < MAX_CLIENTS; i++) {
            BoardClient *c = &b->clients[i];
            if (c->sock == BAD_SOCKET) { slot = c; continue; }
            if (c->replying) FD_SET(c->sock, &writes);
            else FD_SET(c->sock, &reads);
            if (c->sock > highest) highest = c->sock;
        }
        struct timeval tv = wait_time(count || wait_ms <= 0 ? 0 : (deadline - now_seconds()) * 1e3);
        if (select((int)highest + 1, &reads, &writes, NULL, &tv) <= 0) break;
        if (FD_ISSET(b->sock, &reads)) {
            const sock_t peer = accept(b->sock, NULL, NULL);
            if (peer != BAD_SOCKET) {
                if (!slot || !tcp_prepare(peer)) close_socket(peer);
                else {
                    memset(slot, 0, sizeof *slot);
                    slot->sock = peer;
                }
            }
        }
        for (int i = 0; i < MAX_CLIENTS; i++) {
            BoardClient *c = &b->clients[i];
            if (c->sock == BAD_SOCKET) continue;
            if (c->replying) {
                if (!FD_ISSET(c->sock, &writes)) continue;
            } else {
                if (!FD_ISSET(c->sock, &reads)) continue;
                const int r = tcp_read(c->sock, c->cmd, COMMAND_BYTES, &c->used);
                if (r < 0) goto disconnect;
                if (!r) continue;
                count++;
                if (!answer(b, c->cmd, c->reply, sizeof c->reply, written)) continue;
                c->sent = 0;
            }
            const int r = tcp_write(c->sock, c->reply, REPLY_BYTES, &c->sent);
            if (r < 0) goto disconnect;
            c->replying = !r;
            continue;
disconnect:
            close_socket(c->sock);
            c->sock = BAD_SOCKET;
        }
    }
    return count;
}

int board_sim_poll(BoardSim *b, int wait_ms, uint32_t *written)
{
    if (!b) return 0;
    if (b->tvr) return poll_tcp(b, wait_ms, written);
    int n = 0;
    char buf[512], reply[560];
    for (int guard = 0; guard < 256; guard++) {
        if (wait_socket(b->sock, 0, n == 0 ? wait_ms : 0) <= 0) break;
        if (recv_text(b->sock, buf, sizeof buf) < 0) continue;
        n++;
        if (answer(b, buf, reply, sizeof reply, written))
            sendto(b->sock, reply, (int)strlen(reply), 0, (const struct sockaddr *)&b->reply, (socklen_t)sizeof b->reply);
    }
    return n;
}

uint8_t board_sim_register(const BoardSim *b, int address)
{
    return b && address >= 0 && address < 256 ? b->regs[address] : 0;
}

void board_sim_set_register(BoardSim *b, int address, uint8_t value)
{
    if (b && address >= 0 && address < 256) b->regs[address] = value;
}

void board_sim_close(BoardSim *b)
{
    if (!b) return;
    for (int i = 0; i < MAX_CLIENTS; i++)
        if (b->clients[i].sock != BAD_SOCKET) close_socket(b->clients[i].sock);
    close_socket(b->sock);
    free(b);
    net_stop();
}
