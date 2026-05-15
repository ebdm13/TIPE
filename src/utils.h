#pragma once

#include <stdlib.h>
#include <stdio.h>
#include <sndfile.h>

// Implementation of a circular delayline
typedef struct delayline {
  int size;
  int ptr;
  float* content;
} dl_t;

typedef struct signal {
  int size;
  int samplerate;
  float* content;
} signal_t;

// Create and allocate an empty delayline
dl_t* empty_delayline (int size);

// Create and allocate an empty signal
signal_t* empty_signal (int size, int samplerate);

// Create a signal from content
signal_t* create_from(int size, int samplerate, float* content);

// free allocated memory for s
void free_signal(signal_t* s);

// free allocated memory for dl
void free_delayline(dl_t* dl);

// Add x to the delay line and return the old value at the x's place in the delayline
float push(dl_t* dl, float x);

// Write the content of s in a text file
void write_data(char* filename, signal_t* s);

// Write the content of s (multiple signal) in a text file
void write_multiple_data(char* filename, signal_t** s, int n, float dx);

// Write s in the file: filename.wav
void write_wav(char* filename, signal_t* s);

// Read the signal in the filename.wav file.
// Warning: only work with mono.
signal_t* read_wav(const char* filename);

// Do the convolution between s1 and s2
signal_t* convolve(signal_t* s1, signal_t* s2);

// normalise s
void normalise(signal_t* s);

/*join the signals of s_tab so that s_tab[i] begin at time t_tab[i]
 * and n is the size of s_tab and t_tab
 */
signal_t* join(signal_t** s_tab, float* t_tab, int n);

// Derive s
void derive(signal_t* s);

// Do the convolution between s1 and s2 using fft
signal_t* fft_convolve(signal_t* s1, signal_t* s2);
