#include <complex.h>
#include <math.h>
#include "utils.h"
#include <fftw3.h>
#include <stdio.h>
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
    int n = exitation->size;
    float dt = 1 / (float)(exitation->samplerate);
    w_var* v = compute_wave_num(n, dt, p);

    float* s = fftwf_alloc_real(n);
    memcpy(s, exitation->content, sizeof(float) * n);
    fftwf_complex* cs = fftwf_alloc_complex(n/2 + 1);
    fftwf_plan plan = fftwf_plan_dft_r2c_1d(n, s, cs, FFTW_ESTIMATE);
    fftwf_execute(plan);

    float complex h = (-1 / (2 * p->mu * c * c)) * (x + p->k * cexp(-c * x/p->k) / c);
    cs[0] = cs[0] * h;

    for (int i = 1; i < n/2+1; i++) {
        // cs[i] = cs[i] * cexp(-I*w*(p->x_l - p->x_p)/c);
        h = v->g_s[i] * cexp(-v->k_s[i] * I * x) + v->g_d[i] * cexp(-v->k_d[i] * I * x);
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

    // Initialisation
    for (int i = 0; i < n/2 + 1; i++) {
        float w = 2.0 * M_PI * i / (n * dt);
        // complex float k = w/c;
        complex float k = v->k_s[i];
        yg[i] = -cs[i] * cexp(-I*p->x_p * k);
        yd[i] = -cs[i] * cexp(-I*(p->l - p->x_p) * k);
        cs[i] = cs[i] * cexp(-I*fabs(p->x_p - p->x_l) * k);
    }

    for (int _ = 0; _ < loop_nb; _++) {
        for (int i = 0; i < n/2 + 1; i++) {
            float w = 2.0 * M_PI * i / (n * dt);
            // complex float k = w/c;
            complex float k = v->k_s[i];
            cs[i] += yg[i] * cexp(-I*p->x_l * k) + yd[i] * cexp(-I * (p->l - p->x_l) * k);
            complex float temp = yd[i];
            yd[i] = -yg[i] * cexp(-I*p->l*k);
            yg[i] = -temp * cexp(-I*p->l*k);
        }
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
    fftwf_free(yg);
    fftwf_free(yd);
    free(v->g_d);
    free(v->g_s);
    free(v->k_d);
    free(v->k_s);
    free(v);
    return y;
}

signal_t* simple_loop_opt(signal_t* exitation, sp_t* string_param, w_var* v, loop_ctx* ctx, int loop_nb){
    int n = exitation->size;
    sp_t* p = string_param;
    float dt = 1 / (float)(exitation->samplerate);
    float c = sqrt(p->t / p->mu);

    // précalcule des exponentielles
    complex float* exp_g = malloc(sizeof(complex float) * (n/2 + 1));
    complex float* exp_d = malloc(sizeof(complex float) * (n/2 + 1));
    complex float* exp_l = malloc(sizeof(complex float) * (n/2 + 1));

    // Initialisation
    for (int i = 0; i < n/2 + 1; i++) {
        // float w = 2.0 * M_PI * i / (n * dt);
        // complex float k = w/c;
        complex float k = v->k_s[i];
        ctx->y_g[i] = -ctx->cs[i] * cexp(-I*p->x_p * k);
        ctx->y_d[i] = -ctx->cs[i] * cexp(-I*(p->l - p->x_p) * k);
        ctx->temp_res[i] = ctx->cs[i] * cexp(-I*fabs(p->x_p - p->x_l) * k);
    }

    for (int _ = 0; _ < loop_nb; _++) {
        for (int i = 0; i < n/2 + 1; i++) {
            // float w = 2.0 * M_PI * i / (n * dt);
            // complex float k = w/c;
            complex float k = v->k_s[i];
            ctx->temp_res[i] += ctx->y_g[i] * exp_g[i] + ctx->y_d[i] * exp_d[i];
            complex float temp = ctx->y_d[i];
            ctx->y_d[i] = -ctx->y_g[i] * exp_l[i];
            ctx->y_g[i] = -temp * exp_l[i];
        }
    }

    fftwf_execute(ctx->plan);
    for (int i = 0; i < n; i++) {
        ctx->s[i] = ctx->s[i] / (float)(n);
    }

    signal_t* y = create_from(n, exitation->samplerate, ctx->s);

    free(exp_g);
    free(exp_d);
    free(exp_l);

    return y;
}

signal_t** compute_all_loop_y(signal_t* exitation, sp_t* string_param, float dx, int loop_nb){
    sp_t* p = string_param;
    float dt = 1 / (float)(exitation->samplerate);
    w_var* v = compute_wave_num(exitation->size, dt, p);
    int n = p->l / dx + 1;
    float c = sqrt(p->t / p->mu);
    signal_t** res = malloc(n * sizeof(signal_t*));

    int size = exitation->size;
    float* s = fftwf_alloc_real(size);
    memcpy(s, exitation->content, sizeof(float) * size);
    fftwf_complex* cs = fftwf_alloc_complex(size/2 + 1);
    fftwf_complex* temp_res = fftwf_alloc_complex(size/2 + 1);
    fftwf_complex* yg = fftwf_alloc_complex(size/2 + 1);
    fftwf_complex* yd = fftwf_alloc_complex(size/2 + 1);

    fftwf_plan plan = fftwf_plan_dft_r2c_1d(size, s, cs, FFTW_ESTIMATE);
    fftwf_execute(plan);
    fftwf_plan p2 = fftwf_plan_dft_c2r_1d(size, temp_res, s, FFTW_ESTIMATE);
    loop_ctx ctx = {s, cs, temp_res, yd, yg, p2};

    for (int i = 0; i < n; i++) {
        p->x_l = i * dx;
        res[i] = simple_loop_opt(exitation, p, v, &ctx, loop_nb);
        printf("\r%d / %d", i+1, n);
        fflush(stdout);
    }
    printf("\n");

    free(v->g_d);
    free(v->g_s);
    free(v->k_d);
    free(v->k_s);
    free(v);

    fftwf_destroy_plan(plan);
    fftwf_destroy_plan(p2);
    fftwf_free(s);
    fftwf_free(temp_res);
    fftwf_free(cs);
    fftwf_free(yg);
    fftwf_free(yd);
    return res;
}


int main(){
    // sp_t p = {0.4, 1, 0.03, 1.23, 776.6, 5,0.000075, 0.58}; // C2
    sp_t p = {0.4, 1, 0.001, 0.63, 96.81, 1.1,0.00027, 1.25}; // C4
    float c = sqrtf(p.t / p.mu);
    assert(p.b2 * c * c != 2 * p.k * p.k * p.b1);
    printf("f_0 = %.2fHz\n", c / (2*p.l));
    // signal_t* in = gaussian(0.002, 1000, 0.0002, 0.000005, 200000);
    // signal_t* in = gaussian(0.002, 200000, 0.0005, 0.00002, 500000);
    // signal_t* in = gaussian(0.02, 200000, 0.00002, 0.000002, 500000);

    // signal_t* in = gaussian(2, 1, 0.001, 0.0002, 20000);
    signal_t* in = triangle(4.68435416, 1, 0.001, 0.005, 0, 44100);
    write_data("in.bin", in);
    float dt = 1 / (float)(in->samplerate);
    float dx = 0.005;
    // signal_t** s = compute_all_y(in, &p, dx);
    clock_t start = clock();
    signal_t* s = simple_loop(in, &p, 5000);
    // signal_t** s = compute_all_loop_y(in, &p, dx, 1000);
    clock_t end = clock();
    printf("Temps d'exec: %.2fs\n", (float)((end - start) / CLOCKS_PER_SEC));
    write_wav("test.wav", s);
    // signal_t* s = compute_y(in, &p);
    // int n = (int)((p.x_l - p.x_p) / dx) + 1;
    int n = (int)(p.l / dx) + 1;
    // write_data("out.txt", s);
    // write_vars(in->size, dt, &p);
    // write_multiple_data("out_mult.bin", s, n, dx);
    // write_wav("test.wav", s[(int)(n/10)]);

    // for (int i = 0; i < n; i++) {
    //     free_signal(s[i]);
    // }
    free_signal(s);
    // free(s);
    free_signal(in);
    // free_signal(out);
    fftwf_cleanup();
    return 0;
}
