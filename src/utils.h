#pragma once

#include <stdlib.h>
#include <stdio.h>
#include <sndfile.h>

typedef struct delayline {
  int size;
  int ptr;
  double* content;
} dl_t;

typedef struct signal {
  int size;
  int samplerate;
  double* content;
} signal_t;

dl_t* empty_delayline (int size);
signal_t* empty_signal (int size, int samplerate);
double delayline(dl_t* dl, double x);
void write_wav(char* filename, signal_t* s);
signal_t* read_wav(const char* filename);