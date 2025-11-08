#include "utils.h"
#include <stdio.h>

dl_t* empty_delayline (int size){
  dl_t* dl = malloc(sizeof(dl_t));
  dl->size = size;
  dl->ptr = 0;
  dl->content = calloc(size, sizeof(double));
  return dl;
}

signal_t* empty_signal (int size, int samplerate){
  signal_t* s = malloc(sizeof(signal_t));
  s->size = size;
  s->samplerate = samplerate;
  s->content = calloc(size, sizeof(double));
  return s;
}

double delayline(dl_t* dl, double x){
  double y = dl->content[dl->ptr];  
  dl->content[dl->ptr++] = x;      
  dl->ptr %= dl->size;                  
  return y;
}

void write_wav(char* filename, signal_t* s){
  SF_INFO sfinfo;
  sfinfo.samplerate = s->samplerate;
  sfinfo.channels = 1;
  sfinfo.format = SF_FORMAT_WAV | SF_FORMAT_PCM_16;

  SNDFILE *file = sf_open(filename, SFM_WRITE, &sfinfo);
  if (!file) {
      perror("sf_open");
      return;
  }

  sf_write_double(file, s->content, s->size);
  sf_close(file); 
}

signal_t* read_wav(const char* filename){
    SF_INFO sfinfo;
    SNDFILE* file = sf_open(filename, SFM_READ, &sfinfo);
    if (!file) {
        perror("sf_open");
        return NULL;
    }
    if (sfinfo.channels > 1){
      fprintf(stdout, "Warning: signal isn't mono !\n");
    }
    signal_t* s = empty_signal(sfinfo.frames * sfinfo.channels, sfinfo.samplerate)
    sf_count_t readcount = sf_read_double(file, s->content, s->size);
    if (readcount != s->size) {
        fprintf(stderr, "Warning: read %lld samples instead of %d\n",
                (long long)readcount, s->size);
    }

    sf_close(file);
    return s;
}