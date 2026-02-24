#include "utils.h"
#include <math.h>
#include <assert.h>
#include <stdio.h>

#define C 340.

signal_t* echo_sim(signal_t* s, float h, float d){
    float r = sqrt(h*h + (d/2) * (d/2));
    printf("f: %d\n", s->samplerate);
    printf("r: %f\n", r);
    float g = d/(2*r);
    int size = (2 * r - d) * s->samplerate / C;
    printf("size: %d, g: %f\n", size, g);
    assert(size > 0);
    signal_t* res = empty_signal(size + s->size, s->samplerate);
    dl_t* dl = empty_delayline(size);

    for (int i = 0; i < size + s->size; i++) {
        float sample = 0;
        if (i < s->size){
            sample = s->content[i];
        }

        res->content[i] = sample + g * push(dl, sample);
    }

    free_delayline(dl);
    return res;
}

int main(int argc, char **argv){
    assert(argc == 2);
    signal_t* s = read_wav(argv[1]);
    signal_t* res = echo_sim(s, 200, 200);
    write_wav("echo_res.wav", res);
    free_signal(s);
    free_signal(res);
}
