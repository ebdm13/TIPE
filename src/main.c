#include <complex.h>
#include <math.h>
#include "utils.h"
#include <fftw3.h>
#include <stdio.h>
#include <string.h>

typedef struct string_param {
    float x_p;
    float x_l;
    float mu;
    float l;
    float t;
    float b1;
    float b2;
    float k;
} sp_t;

/* Retourne une gausienne de durée d, et d'expression: a * exp[-(x-b)²/(2c²)] */
signal_t* gaussian(float d, float a, float b, float c, int samplerate){
    float dt = 1.0 / (float)(samplerate);
    int n = d * samplerate;
    signal_t* s = empty_signal(n, samplerate);
    for (int i = 0; i < n; i++) {
        float t = i * dt;
        s->content[i] = a * exp(-(t-b) * (t-b) / (2*c * c));
    }
    return s;
}

void simple_delay(){
    int n = 100;
    float dt = 7.0/(n-1);
    float* tab1 = fftwf_malloc(n * sizeof(float));
    for (int i = 0 ; i < n; i++) {
        float t = i * dt - 3;
        tab1[i] = exp(-(t  * t));
    }
    float* tab2 = fftwf_malloc(n * sizeof(float));
    memcpy(tab2, tab1, n * sizeof(float));
    fftwf_complex* Tab2 = fftwf_malloc(sizeof(fftwf_complex) * (n/2+1));
    fftwf_plan p = fftwf_plan_dft_r2c_1d(n, tab2, Tab2, FFTW_ESTIMATE);
    fftwf_execute(p);
    for (int i = 0 ; i < n/2 + 1; i++) {
        float omega = 2.0 * M_PI * i / (n * dt);
        Tab2[i] = cexp(-I * 2 * omega) * Tab2[i];
    }
    fftwf_plan p2 = fftwf_plan_dft_c2r_1d(n, Tab2, tab2, FFTW_ESTIMATE);
    fftwf_execute(p2);
    for (int i = 0; i < n; i++) {
        tab2[i] = tab2[i] / (float)(n);
    }
    fftwf_destroy_plan(p);
    fftwf_destroy_plan(p2);
    signal_t* s1 = create_from(n, (int) (1.0/dt), tab1);
    signal_t* s2 = create_from(n, (int) (1.0/dt), tab2);

    write_data("in.txt", s1);
    write_data("out.txt", s2);

    free(tab1);
    fftwf_free(tab2);
    fftwf_free(Tab2);
    free_signal(s1);
    free_signal(s2);
}

signal_t* compute_y(signal_t* exitation, sp_t* string_param){
    sp_t* p = string_param;
    float c = sqrt(p->t / p->mu);
    float x = p->x_l - p->x_p;
    // printf("x: %f\n", x);
    int n = exitation->size;
    float dt = 1 / (float)(exitation->samplerate);
    float* s = fftwf_alloc_real(n);
    memcpy(s, exitation->content, sizeof(float) * n);
    fftwf_complex* cs = fftwf_alloc_complex(n/2 + 1);
    fftwf_plan plan = fftwf_plan_dft_r2c_1d(n, s, cs, FFTW_ESTIMATE);
    fftwf_execute(plan);

    float complex h = (-1 / (2 * p->mu * c * c)) * (x + p->k * cexp(-c * x/p->k) / c);
    cs[0] = cs[0] * h;

    for (int i = 1; i < n/2+1; i++) {
        float w = 2.0 * M_PI * i / (n * dt);
        float complex delta = 1+ 4 * (p->k * p->k - p->b2 * p->b2) * w * w / (c*c*c*c) + 4*I*w*(p->b2 / (c*c) - 2 * p->k * p->k * p->b1 / (c*c*c*c));
        float complex k_s = csqrtf(c*c/(2 * p->k * p->k) * (-1 - I * 2 * w * p->b2 / (c*c) + csqrtf(delta)));
        float complex k_d = csqrtf(c*c/(2 * p->k * p->k) * (-1 - I * 2 * w * p->b2 / (c*c) - csqrtf(delta)));
        if (cimagf(k_s) > 0) k_s = -k_s;
        if (cimagf(k_d) > 0) k_d = -k_d;
        float c_s = w / crealf(k_s);
        float c_d = w / crealf(k_d);
        float complex g_d = I / (2 * p->mu * p->k * p-> k * (k_s * k_s - k_d * k_d) * k_d);
        float complex g_s = -I / (2 * p->mu * p->k * p-> k * (k_s * k_s - k_d * k_d) * k_s);
        // cs[i] = cs[i] * cexp(-I*w*(p->x_l - p->x_p)/c);
        h = g_s * cexp(-k_s * I * x) + g_d * cexp(-k_d * I * x);
        // if (i == 1 || i == n/2){
        //     printf("w = %f\n", w);
        //     printf("k_s = %f + i%f\n", crealf(k_s), cimagf(k_s));
        //     printf("c_s: %f et c_d: %f\n", c_s, c_d);
        //     printf("k_d = %f + i%f\n", crealf(k_d), cimagf(k_d));
        //     printf("|h| = %f\n", cabs(h));
        //     printf("|exp(-ik_dx)| = %f\n", cabs(cexp(-k_d*I*x)));
        //     printf("|exp(-ik_sx)| = %f\n\n", cabs(cexp(-k_s*I*x)));
        // }
        cs[i] = cs[i] * h;
    }
    fftwf_plan p2 = fftwf_plan_dft_c2r_1d(n, cs, s, FFTW_ESTIMATE);
    fftwf_execute(p2);
    for (int i = 0; i < n; i++) {
        s[i] = s[i] / (float)(n);
    }
    signal_t* y = create_from(n, exitation->samplerate, s);

    fftwf_destroy_plan(plan);
    fftwf_destroy_plan(p2);
    fftwf_free(s);
    fftwf_free(cs);
    return y;
}

signal_t** compute_all_y(signal_t* exitation, sp_t* string_param, float dx){
    sp_t* p = string_param;
    int n = (p->x_l - p->x_p) / dx + 1;
    signal_t** res = malloc(n * sizeof(signal_t*));
    for (int i = 0; i < n; i++) {
        p->x_l = p->x_p + i * dx;
        res[i] = compute_y(exitation, p);
    }
    return res;
}

int main(){
    sp_t p = {0.5, 0.6, 0.03, 1.23, 776.6, 0.25,0.000075, 0.58};
    // signal_t* in = gaussian(0.002, 1000, 0.0002, 0.000005, 200000);
    signal_t* in = gaussian(0.002, 200000, 0.00002, 0.000002, 500000);
    write_data("in.txt", in);
    float dx = 0.0005;
    signal_t** s = compute_all_y(in, &p, dx);
    // signal_t* s = compute_y(in, &p);
    int n = (int)((p.x_l - p.x_p) / dx) + 1;
    // write_data("out.txt", s);
    write_multiple_data("out_mult.txt", s, n, dx);

    for (int i = 0; i < n; i++) {
        free_signal(s[i]);
    }
    // free_signal(s);
    free(s);
    free_signal(in);
    // free_signal(out);
    fftwf_cleanup();
    return 0;
}
