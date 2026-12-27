#ifndef RADAR_UDP_DUMP_FORMAT_H
#define RADAR_UDP_DUMP_FORMAT_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

/* Format a single received datagram, including incomplete or invalid data.
 * The caller supplies its reception status and checks the stream for errors. */
void udp_dump_format(FILE *f, int format, const uint8_t *d, size_t len,
                     uint64_t sequence, const char *status);

#endif
