#include "utils.h"

int main(){
    int samplerate = 100;
    int n = 400;
    float tab[n];
    for (int i = 0; i < n; i++) {
        if (i >= 100 && i < 200) tab[i] = 1;
        else tab[i] = 0;
    }

    signal_t* s1 = create_from(n, samplerate, tab);
    write_data("test1.bin", s1);
    signal_t* s2 = create_from(n, samplerate, tab);
    signal_t* res = convolve(s1, s2);
    signal_t* res2 = fft_convolve(s1, s2);
    write_data("test_conv1.bin", res);
    write_data("test_conv2.bin", res2);
    return 0;
}
