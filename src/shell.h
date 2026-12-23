/* `minidna shell`: one search per line of stdin. */
#ifndef SHELL_H
#define SHELL_H
#include "genome.h"

bool shell(Genome *g, int threads);
#endif
