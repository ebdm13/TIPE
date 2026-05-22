#include <complex.h>
#include <math.h>
#include "utils.h"
#include <fftw3.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <time.h>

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

typedef struct wave_var {
   float complex* k_s;
   float complex* k_d;
   float complex* g_s;
   float complex* g_d;
} w_var;

typedef struct loop_context {
    float* s;
    fftwf_complex* cs;
    fftwf_complex* temp_res;
    fftwf_complex* y_d;
    fftwf_complex* y_g;
    fftwf_plan plan;
} loop_ctx;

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

signal_t* triangle(float d, float y_max, float t_min, float t_max, float sustain, int samplerate){
    float dt = 1.0 / (float)(samplerate);
    int n = d * samplerate;
    signal_t* s = empty_signal(n, samplerate);
    for (int i = 0; i < n; i++) {
        float t = i * dt;
        if (t_min <= t && t <= t_max){
            s->content[i] = y_max / (t_max - t_min) * (t - t_min);
        } else if (t >= t_max && t - t_max <= sustain){
            s->content[i] = y_max;
        } else {
            s->content[i] = 0;
        }
    }
    return s;
}

signal_t* demi_gaussian(float d, float y_max, float t_min, float t_max, int samplerate){
    float dt = 1.0 / (float)(samplerate);
    int n = d * samplerate;
    signal_t* s = empty_signal(n, samplerate);
    float sigma = sqrt(-(t_min - t_max) * (t_min - t_max) / (2 * log(0.0001/y_max)));
    for (int i = 0; i < n; i++) {
        float t = i * dt;
        if (t <= t_max){
            s->content[i] = y_max * exp(-(t-t_max)*(t-t_max) / (2 * sigma * sigma));
        } else {
            s->content[i] = 0;
        }
    }
    return s;
}

signal_t* demi_sin(float d, float y_max, float t_min, float t_max, int samplerate){
    float dt = 1.0 / (float)(samplerate);
    int n = d * samplerate;
    signal_t* s = empty_signal(n, samplerate);
    for (int i = 0; i < n; i++) {
        float t = i * dt;
        if (t_min <= t && t <= t_max){
            s->content[i] = y_max * sin((t - t_min) / (t_max - t_min) * M_PI / 2);
        } else {
            s->content[i] = 0;
        }
    }
    return s;
}

w_var* compute_wave_num(int n, float dt, sp_t* string_param){
    w_var* v = malloc(sizeof(w_var));
    v->k_d = malloc((n/2+1) * sizeof(float complex));
    v->k_s = malloc((n/2+1) * sizeof(float complex));
    v->g_d = malloc((n/2+1) * sizeof(float complex));
    v->g_s = malloc((n/2+1) * sizeof(float complex));

    v->k_s[0] = 0;
    v->k_d[0] = 0;
    v->g_d[0] = 1./2;
    v->g_s[0] = 1./2;

    sp_t* p = string_param;
    float c = sqrt(p->t / p->mu);
    for (int i = 1; i < n/2+1; i++) {
        float w = 2.0 * M_PI * i / (n * dt);
        float complex delta = 1+ 4 * (p->k * p->k - p->b2 * p->b2) * w * w / (c*c*c*c) + 4*I*w*(p->b2 / (c*c) - 2 * p->k * p->k * p->b1 / (c*c*c*c));
        float complex k_s = csqrtf(c*c/(2 * p->k * p->k) * (-1 - I * 2 * w * p->b2 / (c*c) + csqrtf(delta)));
        float complex k_d = csqrtf(c*c/(2 * p->k * p->k) * (-1 - I * 2 * w * p->b2 / (c*c) - csqrtf(delta)));
        if (cimagf(k_s) > 0) k_s = -k_s;
        if (cimagf(k_d) > 0) k_d = -k_d;
        float complex g_d = I / (2 * p->mu * p->k * p-> k * (k_s * k_s - k_d * k_d) * k_d);
        float complex g_s = -I / (2 * p->mu * p->k * p-> k * (k_s * k_s - k_d * k_d) * k_s);

        v->k_s[i] = k_s;
        v->k_d[i] = k_d;
        v->g_d[i] = g_d;
        v->g_s[i] = g_s;
    }
    return v;
}

void write_vars(int n, float dt, sp_t* string_param){
    w_var* v = compute_wave_num(n, dt, string_param);
    signal_t* c_s = empty_signal(n/2+1, (int)(n * dt));
    signal_t* c_d = empty_signal(n/2+1, (int)(n * dt));
    signal_t* alpha_s = empty_signal(n/2+1, (int)(n * dt));
    signal_t* alpha_d = empty_signal(n/2+1, (int)(n * dt));
    signal_t* g_s = empty_signal(n/2+1, (int)(n * dt));
    signal_t* g_d= empty_signal(n/2+1, (int)(n * dt));

    for (int i = 1; i < n/2+1; i++) {
        float w = 2.0 * M_PI * i / (n * dt);
        c_s->content[i] = w / crealf(v->k_s[i]);
        c_d->content[i] = w / crealf(v->k_d[i]);
        alpha_s->content[i] = -cimagf(v->k_s[i]);
        alpha_d->content[i] = -cimagf(v->k_d[i]);
        g_s->content[i] = cabsf(v->g_s[i]);
        g_d->content[i] = cabsf(v->g_d[i]);
    }

    signal_t* tab[6] = {c_s, c_d, alpha_s, alpha_d, g_s, g_d};
    write_multiple_data("vars.bin", tab, 6, 1/(n*dt));
    free_signal(c_s);
    free_signal(c_d);
    free_signal(alpha_s);
    free_signal(alpha_d);
    free_signal(g_s);
    free_signal(g_d);

    free(v->k_s);
    free(v->k_d);
    free(v->g_s);
    free(v->g_d);
    free(v);
}

signal_t* simple_loop(signal_t* exitation, sp_t* string_param, int loop_nb){
    int n = exitation->size;
    sp_t* p = string_param;
    float dt = 1 / (float)(exitation->samplerate);
    w_var* v = compute_wave_num(n, dt, p);
    float c = sqrt(p->t / p->mu);

    float* s = fftwf_alloc_real(n);
    memcpy(s, exitation->content, sizeof(float) * n);
    fftwf_complex* cs = fftwf_alloc_complex(n/2 + 1);
    fftwf_complex* yg = fftwf_alloc_complex(n/2 + 1);
    fftwf_complex* yd = fftwf_alloc_complex(n/2 + 1);

    fftwf_plan plan = fftwf_plan_dft_r2c_1d(n, s, cs, FFTW_ESTIMATE);
    fftwf_execute(plan);
    // précalcule des exponentielles
    complex float* exp_g = malloc(sizeof(complex float) * (n/2 + 1));
    complex float* exp_d = malloc(sizeof(complex float) * (n/2 + 1));
    complex float* exp_l = malloc(sizeof(complex float) * (n/2 + 1));

    for (int i = 0; i < n/2+1; i++) {
        complex float k = v->k_s[i];
        exp_g[i] = cexp(-I*p->x_l * k);
        exp_d[i] = cexp(-I * (p->l - p->x_l) * k);
        exp_l[i] = cexp(-I*p->l * k);
    }

    // Initialisation
    for (int i = 0; i < n/2 + 1; i++) {
        float w = 2.0 * M_PI * i / (n * dt);
        // complex float k = w/c;
        complex float k = v->k_s[i];
        yg[i] = -cs[i] * cexp(-I*p->x_p * k);
        yd[i] = -cs[i] * cexp(-I*(p->l - p->x_p) * k);
        cs[i] = cs[i] * cexp(-I*fabs(p->x_p - p->x_l) * k);
    }

    // Boucle principale
    for (int _ = 0; _ < loop_nb; _++) {
        for (int i = 0; i < n/2 + 1; i++) {
            float w = 2.0 * M_PI * i / (n * dt);
            // complex float k = w/c;
            complex float k = v->k_s[i];
            cs[i] += yg[i] * exp_g[i] + yd[i] * exp_d[i];
            complex float temp = yd[i];
            yd[i] = -yg[i] * exp_l[i];
            yg[i] = -temp * exp_l[i];
        }
    }

    fftwf_plan p2 = fftwf_plan_dft_c2r_1d(n, cs, s, FFTW_ESTIMATE);
    fftwf_execute(p2);

    // Normalisation
    for (int i = 0; i < n; i++) {
        s[i] = s[i] / (float)(n);
    }

    signal_t* y = create_from(n, exitation->samplerate, s);

    fftwf_destroy_plan(plan);
    fftwf_destroy_plan(p2);
    fftwf_free(s);
    fftwf_free(cs);
    fftwf_free(yg);
    fftwf_free(yd);

    free(v->g_d);
    free(v->g_s);
    free(v->k_d);
    free(v->k_s);
    free(v);

    free(exp_g);
    free(exp_d);
    free(exp_l);

    return y;
}

typedef signal_t* (*preset_t)(signal_t* input, float f);

signal_t* preset_1(signal_t* input, float f){
    float l = 0.63;
    float t = 4 * 0.001 * l * l * f * f;
    sp_t p = {l*0.32, l*0.63, 0.001, l, t, 1.1,0.00027, 1}; // C4
    return simple_loop(input, &p, 5000);
}

signal_t* preset_2(signal_t* input, float f){
    float l = 0.63;
    float t = 4 * 0.001 * l * l * f * f;
    sp_t p = {l*0.32, l*0.63, 0.001, l, t, 3,0.027, 100}; // C4
    return simple_loop(input, &p, 5000);
}

signal_t* preset_3(signal_t* input, float f){
    float l = 0.65;
    float t = 4 * 0.001 * l * l * f * f;
    sp_t p = {0.4, 0.2, 0.001, l, t, 2,0.009, 1}; // C4
    return simple_loop(input, &p, 1000);
}

signal_t* preset_4(signal_t* input, float f){
    float l = 0.65;
    float t = 4 * 0.001 * l * l * f * f;

    printf("t: %f\n", t);
    sp_t p = {0.2, 0.3, 0.001, l, t, 1.1,0.009, 1}; // C4
    return simple_loop(input, &p, 2000);
}

void morceau_1(preset_t preset){

    signal_t* in = triangle(2.5, 1, 0.001, 0.005, 0, 44100);
    int tempo = 136;
    float d = 60.0 / tempo;

    signal_t* do1 = preset(in, 261.63);
    signal_t* re = preset(in, 293.66);
    signal_t* mi = preset(in, 329.63);
    signal_t* fa = preset(in, 349.23);
    signal_t* sol = preset(in, 392.0);
    signal_t* la = preset(in, 440.0);

    signal_t* do2 = preset(in, 130.81);
    signal_t* sol2 = preset(in, 196.0);
    signal_t* si2 = preset(in, 246.94);
    signal_t* la2 = preset(in, 220.0);
    signal_t* fa2 = preset(in, 174.61);

    float t_tab[30];
    for (int i = 0; i < 15; i++) {
        t_tab[i] = i * d;
        t_tab[i+15] = i * d;
    }

    signal_t* s_tab[30] = {
        do1, do1, sol, sol, la, la, sol, sol, fa, fa, mi ,mi, re, re, do1,
        do2, sol2, mi, do1, fa, do1, mi, do1, re, si2, do1, la2, fa2, sol2, do2
    };

    signal_t* res = join(s_tab, t_tab, 30);
    write_wav("morceau.wav", res);

    free_signal(in);
    free_signal(do1);
    free_signal(re);
    free_signal(mi);
    free_signal(fa);
    free_signal(sol);
    free_signal(la);

    free_signal(do2);
    free_signal(sol2);
    free_signal(si2);
    free_signal(la2);
    free_signal(fa2);

    free_signal(res);
}

int main(){
    // 96.81
    // float l = 0.63;
    // float f = 440;
    // float t = 4 * 0.001 * l * l * f * f;
    // sp_t p = {l*0.32, l*0.63, 0.001, l, t, 1.1,0.00027, 1}; // C4
    // float c = sqrtf(p.t / p.mu);
    // printf("%f\n", c);
    // assert(p.b2 * c * c != 2 * p.k * p.k * p.b1);
    // printf("f_0 = %.2fHz\n", c / (2*p.l));

    // signal_t* in = triangle(6, 1, 0.001, 0.005, 0, 44100);

    clock_t start = clock();
    // signal_t* s = simple_loop(in, &p, 5000);
    // morceau_1(preset_4);
    signal_t* in = triangle(4, 0.4, 0.001, 0.005, 0, 44100);
    write_data("triangle.bin", in);
    signal_t* s = preset_4(in, 246.94);
    clock_t end = clock();
    printf("Temps d'exec: %.5fs\n", (float)(end - start) / CLOCKS_PER_SEC);
    write_wav("test.wav", s);

    free_signal(s);
    // free_signal(in);
    // fftwf_cleanup();
    return 0;
}
