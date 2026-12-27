#ifndef RADAR_UDP_DUMP_H
#define RADAR_UDP_DUMP_H

#include <stddef.h>
#include <stdint.h>

typedef struct UdpDump UdpDump;
typedef enum {
    DUMP_PACKET,
    DUMP_UNRELATED,  /* ignored while another PRI is still being assembled */
    DUMP_PRI_END     /* complete, discarded after reassembly or missing-packet summary */
} DumpEvent;

/* One producer (the input thread) and one writer per enabled receiver.
 * status points to a string literal. Bytes are copied before returning. */
const char *udp_dump_open(UdpDump **out, const char *folder, int maxPris, char *err, size_t errLen);
void udp_dump_packet(UdpDump *dump, int format, const uint8_t *bytes, size_t len,
                     uint64_t sequence, const char *status, DumpEvent event);
void udp_dump_incomplete(UdpDump *dump, int format, uint32_t pulse, unsigned received,
                         unsigned count, const uint8_t *got);
void udp_dump_close(UdpDump *dump);
#endif
