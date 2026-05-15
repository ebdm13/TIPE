#include "utils.h"
#include <sndfile.h>
#include <stdio.h>
#include <assert.h>
#include <complex.h>
#include <fftw3.h>
#include <stdlib.h>
#include <string.h>

dl_t* empty_delayline (int size){
  dl_t* dl = malloc(sizeof(dl_t));
  dl->size = size;
  dl->ptr = 0;
  dl->content = calloc(size, sizeof(float));
  return dl;
}

signal_t* empty_signal (int size, int samplerate){
  signal_t* s = malloc(sizeof(signal_t));
  s->size = size;
  s->samplerate = samplerate;
  s->content = calloc(size, sizeof(float));
  return s;
}

void free_signal(signal_t* s) {
    free(s->content);
    free(s);
}

void free_delayline(dl_t* dl) {
    free(dl->content);
    free(dl);
}

float push(dl_t* dl, float x){
  float y = dl->content[dl->ptr];
  dl->content[dl->ptr++] = x;
  dl->ptr %= dl->size;
  return y;
}

void normalise(signal_t* s){
    float max = 0;
    for (int i = 0; i < s->size; i++) {
        if (s->content[i] > max){
            max = s->content[i];
        }
    }

    if (max > 1){
        for (int i = 0; i < s->size; i++) {
            s->content[i] /= max;
        }
    }
}


signal_t* create_from(int size, int samplerate, float* content){
    signal_t* s = malloc(sizeof(signal_t));
    s->size = size;
    s->samplerate = samplerate;
    s->content = malloc(size * sizeof(float));
    memcpy(s->content, content, size * sizeof(float));
    return s;
}

void write_data(char* filename, signal_t* s){
    FILE* f = fopen(filename, "wb");
    fwrite(&s->samplerate, sizeof(int), 1, f);
    fwrite(&s->size, sizeof(int), 1, f);
    fwrite(s->content, sizeof(float), s->size, f);
    fclose(f);
}

void write_multiple_data(char* filename, signal_t** s, int n, float dx){
    FILE* f = fopen(filename, "wb");

    int samplerate = s[0]->samplerate;
    int size = s[0]->size;

    fwrite(&samplerate, sizeof(int), 1, f);
    fwrite(&n, sizeof(int), 1, f);
    fwrite(&size, sizeof(int), 1, f);
    fwrite(&dx, sizeof(float), 1, f);

    for (int j = 0; j < n; j++){
        fwrite(s[j]->content, sizeof(float), size, f);
    }

    fclose(f);
}

void write_wav(char* filename, signal_t* s){
  SF_INFO sfinfo;
  sfinfo.samplerate = s->samplerate;
  sfinfo.channels = 1;
  sfinfo.format = SF_FORMAT_WAV | SF_FORMAT_FLOAT;

  SNDFILE *file = sf_open(filename, SFM_WRITE, &sfinfo);
  if (!file) {
      perror("sf_open");
      return;
  }
  normalise(s);
  sf_writef_float(file, s->content, s->size);
  sf_close(file);
}

signal_t* read_wav(const char* filename){
    SF_INFO sfinfo = {0};
    SNDFILE* file = sf_open(filename, SFM_READ, &sfinfo);
    if (!file) {
        perror("sf_open");
        return NULL;
    }
    if (sfinfo.channels > 1){
      fprintf(stdout, "Warning: signal isn't mono !\n");
    }
    signal_t* s = empty_signal(sfinfo.frames * sfinfo.channels, sfinfo.samplerate);
    sf_count_t readcount = sf_readf_float(file, s->content, s->size);
    if (readcount != s->size) {
        fprintf(stderr, "Warning: read %lld samples instead of %d\n",
                (long long)readcount, s->size);
    }

    sf_close(file);
    return s;
}

signal_t* convolve(signal_t* s1, signal_t* s2){
    assert(s1->samplerate == s2->samplerate);
    signal_t* res = empty_signal(s1->size + s2->size - 1, s1->samplerate);
    for (int n = 0; n < s1->size + s2->size - 1; n++) {
        for (int m = 0; m <= n && m < s2->size && n-m < s1->size; m++) {
            res->content[n] += s1->content[n-m] * s2->content[m];
        }
    }
    return res;
}

signal_t* fft_convolve(signal_t* s1, signal_t* s2){
    int n = s1->size + s2->size - 1;
    float* f1 = fftwf_malloc(n * sizeof(float));
    float* f2 = fftwf_malloc(n * sizeof(float));

    fftwf_complex* F1 = fftwf_malloc(sizeof(fftwf_complex) * (n/2+1));
    fftwf_complex* F2 = fftwf_malloc(sizeof(fftwf_complex) * (n/2+1));

    memset(f1, 0, sizeof(float) * n);
    memset(f2, 0, sizeof(float) * n);

    memcpy(f1, s1->content, sizeof(float) * s1->size);
    memcpy(f2, s2->content, sizeof(float) * s2->size);

    fftwf_plan p1 = fftwf_plan_dft_r2c_1d(n, f1, F1, FFTW_ESTIMATE);
    fftwf_plan p2 = fftwf_plan_dft_r2c_1d(n, f2, F2, FFTW_ESTIMATE);

    fftwf_execute(p1);
    fftwf_execute(p2);

    for (int i = 0; i < n/2 + 1; i++) {
        F1[i] *= F2[i];
    }

    fftwf_plan p3 = fftwf_plan_dft_c2r_1d(n, F1, f1, FFTW_ESTIMATE);
    fftwf_execute(p3);

    signal_t* res = empty_signal(n, s1->samplerate);

    for (int i = 0; i < n; i++) {
        f1[i] = f1[i] / (float)(n);
    }
    memcpy(res->content, f1, n * sizeof(float));

    fftwf_destroy_plan(p1);
    fftwf_destroy_plan(p2);
    fftwf_destroy_plan(p3);
    fftwf_free(f1);
    fftwf_free(f2);
    fftwf_free(F1);
    fftwf_free(F2);

    return res;
}

signal_t* join(signal_t** s_tab, float* t_tab, int n){
    for (int i = 0; i < n-1; i++) {
        assert(s_tab[i] != NULL);
        assert(s_tab[i]->samplerate == s_tab[i+1]->samplerate);
    }

    int sr = s_tab[0]->samplerate;
    int size = 0;
    for (int i = 0; i < n; i++) {
        int s_size = s_tab[i]->size + (int)(sr*t_tab[i]);
        if (s_size > size){
           size = s_size;
        }
    }

    signal_t* res = empty_signal(size, sr);

    for (int i = 0; i < size; i++) {
        for(int j = 0; j < n; j++){
            int k = sr * t_tab[j];
            if (k <= i && i < k + s_tab[j]->size){
                res->content[i] += s_tab[j]->content[i-k];
            }
        }
    }

    return res;
}

void derive(signal_t* s){
    assert(s->size >= 2);
    for (int i = 0; i < s->size - 1; i++) {
        s->content[i] = s->samplerate * (s->content[i+1] - s->content[i]);
    }
    s->content[s->size - 1] = s->content[s->size - 2];
}
