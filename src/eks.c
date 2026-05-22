#include "utils.h"
#include <assert.h>
#include <stdio.h>
#include <time.h>

signal_t* karplus_strong(float f_0, float duree, int samplerate, float g){
    int size = samplerate / f_0;
    int nb_samples = duree * samplerate;
    dl_t* dl = empty_delayline(size);
    for (int i = 0; i < size; i++) {
        push(dl, 2 * ((float)(rand()) / RAND_MAX) - 1);
    }
    signal_t* s = empty_signal(nb_samples, samplerate);
    float prev = dl->content[dl->ptr];
    float current = prev;

    for (int i = 0; i < nb_samples; i++) {
        float res = (prev + current)/2;
        prev = current;
        current = push(dl, res) * g;
        s->content[i] = res;
    }
    free_delayline(dl);
    return s;
}

int main(){
    srand(time(NULL));
    clock_t start = clock();
    signal_t* ks_out = karplus_strong(147, 3.3, 44100, 0.999);
    // signal_t* ir = read_wav("IR.wav");
    // signal_t* res1 = fft_convolve(ks_out, ir);
    printf("temps d'execution: %.5fs\n", (double)(clock() - start) / CLOCKS_PER_SEC);
    write_wav("ks.wav", ks_out);
    free_signal(ks_out);
    // free_signal(ir);
    // free_signal(res1);
}
