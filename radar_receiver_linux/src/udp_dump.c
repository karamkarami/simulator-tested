/* Optional, ordered per-PRI text capture. The receiver can reuse the socket
 * buffer immediately while the writer formats each datagram, even bad ones. */
#include "thread_compat.h"
#include "udp_dump.h"
#include "udp_dump_format.h"
#include "radar_rx.h"
#include "vbdr.h"

#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#  include <direct.h>
#  include <io.h>
#else
#  include <sys/stat.h>
#  include <unistd.h>
#endif

#define QUEUE_BYTES (32u << 20)
#define PATH_BYTES 1152    /* 1023 UTF-8 bytes from config plus session and filename */

typedef struct Job {
    struct Job *next;
    const char *status;        /* NULL for a missing-packet summary */
    uint64_t sequence;
    size_t len;
    int format;
    uint32_t pulse;
    unsigned received;
    DumpEvent event;
    /* Followed by len bytes of UDP data or the received-index bitmap. */
} Job;

struct UdpDump {
    char session[PATH_BYTES];
    Job *head, *tail;
    size_t pending;
    int stop, warned;
    int inactive;              /* producer only, avoids locking after the writer stops */
    int remaining, unknownRemaining;   /* writer only, -1 for unlimited */
    char finalName[64];
    Mutex lock;
    Cond changed;
#ifdef _WIN32
    HANDLE thread;
#else
    pthread_t thread;
#endif
};

#ifdef _WIN32
static int wide_path(const char *path, wchar_t *wide)
{
    if (MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, wide, PATH_BYTES)) return 1;
    errno = EINVAL;
    return 0;
}

static int make_dir(const char *path)
{
    wchar_t wide[PATH_BYTES];
    return wide_path(path, wide) ? _wmkdir(wide) : -1;
}

static int file_exists(const char *path)
{
    wchar_t wide[PATH_BYTES];
    return wide_path(path, wide) && _waccess(wide, 0) == 0;
}

static FILE *open_file(const char *path)
{
    wchar_t wide[PATH_BYTES];
    return wide_path(path, wide) ? _wfopen(wide, L"ab") : NULL;
}
#else
static int make_dir(const char *path) { return mkdir(path, 0775); }
static int file_exists(const char *path) { return access(path, F_OK) == 0; }
static FILE *open_file(const char *path) { return fopen(path, "ab"); }
#endif

/* Exclusive mkdir also separates simultaneous receivers and later runs. */
static int make_session(char *path, const char *folder)
{
    if (!folder || !*folder || strlen(folder) >= sizeof(((RadarConfig *)0)->udpDumpFolder)) {
        errno = EINVAL;
        return 0;
    }
    strcpy(path, folder);
#ifdef _WIN32
    for (char *p = path; *p; ++p) if (*p == '\\') *p = '/';
#endif
    size_t n = strlen(path);
    if (path[n - 1] != '/') path[n++] = '/';
    path[n] = '\0';
    char *start = path + 1;
#ifdef _WIN32
    if (path[1] == ':') start = path + 2;
    if (path[0] == '/' && path[1] == '/') {  /* skip UNC server and share */
        start = strchr(path + 2, '/');
        if (start) start = strchr(start + 1, '/');
        if (!start) { errno = EINVAL; return 0; }
        ++start;
    }
#endif
    for (char *p = start; *p; ++p) {
        if (*p != '/' || p[-1] == '/' || p[-1] == ':') continue;
        *p = '\0';
        if (make_dir(path) && errno != EEXIST) return 0;
        *p = '/';
    }
    for (unsigned i = 1; i; ++i) {
        snprintf(path + n, PATH_BYTES - n, "capture_%04u", i);
        if (!make_dir(path)) return 1;
        if (errno != EEXIST) return 0;
    }
    return 0;
}

enum WriteResult { WRITE_FAILED, WRITE_OK, LIMIT_REACHED };

/* Count a PRI on its first datagram, even if it is malformed. The session
 * directory is the index of already seen IDs, including late arrivals. Only
 * the writer touches these files, so the queue cannot race this check. */
static enum WriteResult write_job(UdpDump *d, const Job *j, FILE **file, char *last)
{
    const uint8_t *b = (const uint8_t *)(j + 1);
    const int vbdr = j->format == UDP_FORMAT_VBDR;
    char name[64];
    const int unknown = j->status && (vbdr ? j->len < 4 : (j->len < 8 || vbdr_get32(b) != RDDC_MAGIC));
    if (unknown) {
        /* Unknown datagrams must neither consume a PRI nor fill a disk
         * indefinitely if the stream only contains unrecognizable data. */
        if (!d->unknownRemaining) return WRITE_OK;
        if (d->unknownRemaining > 0) --d->unknownRemaining;
        snprintf(name, sizeof name, "unknown_%010" PRIu64 ".txt", j->sequence);
    } else {
        const uint32_t id = j->status ? vbdr_get32(b + (vbdr ? 0 : 4)) : j->pulse;
        snprintf(name, sizeof name, "%s_pri_%010" PRIu32 ".txt", vbdr ? "vbdr" : "rddc", id);
    }
    if (strcmp(name, last)) {
        char path[PATH_BYTES + 64];
        snprintf(path, sizeof path, "%s/%s", d->session, name);
        if (!unknown && d->remaining >= 0 && !file_exists(path)) {
            /* A late or invalid packet for an unseen ID must not truncate
             * the last selected PRI while it is still being assembled. */
            if (!d->remaining) return j->event == DUMP_UNRELATED ? WRITE_OK : LIMIT_REACHED;
            if (--d->remaining == 0) strcpy(d->finalName, name);
        }
        if (*file) fclose(*file);  /* each record is flushed and checked below */
        *file = open_file(path);
        if (!*file) return WRITE_FAILED;
        strcpy(last, name);
    }
    if (j->status) {
        udp_dump_format(*file, j->format, b, j->len, j->sequence, j->status);
    } else {
        fprintf(*file, "PRI incomplete: received=%u expected=%u missing indices (zero-based):",
                j->received, (unsigned)j->len);
        for (unsigned i = 0; i < j->len; ++i) if (!b[i]) fprintf(*file, " %u", i);
        fputs("\n\n", *file);
    }
    if (ferror(*file) || fflush(*file)) return WRITE_FAILED;
    if (j->event == DUMP_PRI_END && !d->remaining && !strcmp(d->finalName, name)) return LIMIT_REACHED;
    return WRITE_OK;
}

static void writer(UdpDump *d)
{
    FILE *file = NULL;
    char last[64] = "";
    for (;;) {
        mutex_lock(&d->lock);
        while (!d->head && !d->stop) cond_wait_ms(&d->changed, &d->lock, 500);
        Job *j = d->head;
        if (!j) { mutex_unlock(&d->lock); break; }
        d->head = j->next;
        if (!d->head) d->tail = NULL;
        d->pending -= sizeof *j + j->len;
        cond_signal(&d->changed);
        mutex_unlock(&d->lock);

        enum WriteResult result = write_job(d, j, &file, last);
        free(j);
        if (result != WRITE_OK) {
            if (result == WRITE_FAILED)
                fprintf(stderr, "UDP text capture stopped: cannot write to %s (%s)\n", d->session, strerror(errno));
            /* The reader can be ahead of the disk. Stop only the writer,
             * release the reader and discard any jobs beyond the cutoff. */
            mutex_lock(&d->lock);
            d->stop = 1;
            cond_signal(&d->changed);
            mutex_unlock(&d->lock);
            break;
        }
    }
    if (file) fclose(file);
    /* Once stop is set the producer never accesses the list again. */
    while (d->head) {
        Job *j = d->head;
        d->head = j->next;
        free(j);
    }
}

#ifdef _WIN32
static DWORD WINAPI writer_main(LPVOID arg) { writer(arg); return 0; }
#else
static void *writer_main(void *arg) { writer(arg); return NULL; }
#endif

const char *udp_dump_open(UdpDump **out, const char *folder, int maxPris, char *err, size_t errLen)
{
    UdpDump *d = calloc(1, sizeof *d);
    if (!d || !make_session(d->session, folder)) {
        snprintf(err, errLen, "cannot create capture directory (%s): %s", strerror(errno), folder ? folder : "");
        free(d);
        return NULL;
    }
    d->remaining = d->unknownRemaining = maxPris;
    mutex_init(&d->lock);
    cond_init(&d->changed);
#ifdef _WIN32
    d->thread = CreateThread(NULL, 0, writer_main, d, 0, NULL);
    const int ok = d->thread != NULL;
#else
    const int ok = pthread_create(&d->thread, NULL, writer_main, d) == 0;
#endif
    if (!ok) {
        snprintf(err, errLen, "cannot start capture thread");
        cond_destroy(&d->changed);
        mutex_destroy(&d->lock);
        free(d);
        return NULL;
    }
    *out = d;
    return d->session;
}

/* Keep captured datagrams in arrival order with a bounded queue, even
 * when replay runs at full speed. */
static void enqueue(UdpDump *d, const Job *item, const uint8_t *bytes)
{
    if (d->inactive) return;
    size_t size = sizeof *item + item->len;
    mutex_lock(&d->lock);
    while (!d->stop && d->pending + size > QUEUE_BYTES) {
        if (!d->warned) {
            fprintf(stderr, "UDP text capture: disk queue full, live UDP packets may be lost\n");
            d->warned = 1;
        }
        cond_wait_ms(&d->changed, &d->lock, 500);
    }
    if (!d->stop) {
        Job *j = malloc(size);
        if (j) {
            *j = *item;
            memcpy(j + 1, bytes, j->len);
            if (d->tail) d->tail->next = j;
            else d->head = j;
            d->tail = j;
            d->pending += size;
        } else {
            d->stop = 1;
            fprintf(stderr, "UDP text capture stopped: out of memory\n");
        }
        cond_signal(&d->changed);
    }
    d->inactive = d->stop;
    mutex_unlock(&d->lock);
}

void udp_dump_packet(UdpDump *d, int format, const uint8_t *bytes, size_t len,
                     uint64_t sequence, const char *status, DumpEvent event)
{
    Job j = {NULL, status, sequence, len, format, 0, 0, event};
    enqueue(d, &j, bytes);
}

void udp_dump_incomplete(UdpDump *d, int format, uint32_t pulse, unsigned received,
                         unsigned count, const uint8_t *got)
{
    Job j = {NULL, NULL, 0, count, format, pulse, received, DUMP_PRI_END};
    enqueue(d, &j, got);
}

void udp_dump_close(UdpDump *d)
{
    if (!d) return;
    mutex_lock(&d->lock);
    d->stop = 1;
    cond_signal(&d->changed);
    mutex_unlock(&d->lock);
#ifdef _WIN32
    WaitForSingleObject(d->thread, INFINITE);
    CloseHandle(d->thread);
#else
    pthread_join(d->thread, NULL);
#endif
    mutex_destroy(&d->lock);
    cond_destroy(&d->changed);
    free(d);
}
