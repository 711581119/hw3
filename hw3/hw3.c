/* DSP HW3: rational sample-rate conversion, 44100 -> 8000 Hz.
 * All signal generation, FIR design, convolution, FFT/STFT and tests are C.
 * Build: gcc -std=c11 -O2 -Wall -Wextra -Wpedantic hw3.c -lm -o hw3
 * MSVC:  cl /nologo /std:c11 /O2 /W4 /D_CRT_SECURE_NO_WARNINGS hw3.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <limits.h>

#define L 80
#define M 441
#define P 1025
#define FS_IN 44100
#define FS_OUT 8000
#define FS_HIGH (FS_IN * L)
#define PI 3.141592653589793238462643383279502884

typedef struct { uint32_t rate; size_t frames; double *s; } Audio;

static void die(const char *msg) { fprintf(stderr, "Error: %s\n", msg); exit(EXIT_FAILURE); }
static void *allocate(size_t count, size_t size) {
    void *p;
    if (!size || count > SIZE_MAX / size) die("allocation overflow");
    p = calloc(count ? count : 1, size);
    if (!p) die("out of memory");
    return p;
}
static Audio audio_new(size_t frames, uint32_t rate) {
    Audio a;
    a.frames = frames; a.rate = rate;
    if (frames > SIZE_MAX / 2) die("too many samples");
    a.s = (double *)allocate(2 * frames, sizeof(double));
    return a;
}
static uint16_t u16(const unsigned char *p) { return (uint16_t)(p[0] | (uint16_t)p[1] << 8); }
static uint32_t u32(const unsigned char *p) {
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}
static void put16(FILE *f, uint16_t x) { fputc(x & 255, f); fputc(x >> 8, f); }
static void put32(FILE *f, uint32_t x) { put16(f, (uint16_t)x); put16(f, (uint16_t)(x >> 16)); }
static void close_checked(FILE *f) {
    int bad = ferror(f);
    if (fclose(f)) bad = 1;
    if (bad) die("file I/O failed");
}

/* Parse RIFF chunks rather than assuming a fixed 44-byte input header.
 * Supports ordinary PCM format 1, stereo, signed 16-bit little endian.
 * Skips LIST/JUNK/etc. including their odd-length padding bytes.
 */
static int wav_read(const char *name, Audio *a) {
    FILE *f = fopen(name, "rb");
    unsigned char head[12], ch[8], fmt[16], b[4];
    uint64_t end, pos = 12, data_pos = 0;
    uint32_t data_bytes = 0, rate = 0;
    int have_fmt = 0, have_data = 0;
    size_t i;
    long physical;
    memset(a, 0, sizeof(*a));
    if (!f) return 0;
    if (fseek(f, 0, SEEK_END) || (physical = ftell(f)) < 12 || fseek(f, 0, SEEK_SET)) goto bad;
    if (fread(head, 1, 12, f) != 12 || memcmp(head, "RIFF", 4) || memcmp(head + 8, "WAVE", 4)) goto bad;
    end = (uint64_t)u32(head + 4) + 8;
    if (end < 12 || end > (uint64_t)physical) goto bad;
    while (pos + 8 <= end) {
        uint32_t len;
        uint64_t next;
        if (fread(ch, 1, 8, f) != 8) goto bad;
        len = u32(ch + 4); next = pos + 8 + len + (len & 1u);
        if (next > end || next > LONG_MAX) goto bad;
        if (!memcmp(ch, "fmt ", 4)) {
            if (have_fmt || len < 16 || fread(fmt, 1, 16, f) != 16) goto bad;
            rate = u32(fmt + 4);
            if (u16(fmt) != 1 || u16(fmt + 2) != 2 || u16(fmt + 14) != 16 ||
                u16(fmt + 12) != 4 || !rate || rate > UINT32_MAX / 4 || u32(fmt + 8) != rate * 4) goto bad;
            have_fmt = 1;
        } else if (!memcmp(ch, "data", 4)) {
            if (have_data) goto bad;
            have_data = 1; data_pos = pos + 8; data_bytes = len;
        }
        if (fseek(f, (long)next, SEEK_SET)) goto bad;
        pos = next;
    }
    if (!have_fmt || !have_data || !data_bytes || data_bytes % 4 || pos != end) goto bad;
    if (data_pos > LONG_MAX || fseek(f, (long)data_pos, SEEK_SET)) goto bad;
    *a = audio_new(data_bytes / 4, rate);
    for (i = 0; i < a->frames; ++i) {
        int c;
        if (fread(b, 1, 4, f) != 4) { free(a->s); memset(a, 0, sizeof(*a)); goto bad; }
        for (c = 0; c < 2; ++c) {
            uint16_t v = u16(b + 2 * c);
            int32_t q = v < 32768 ? (int32_t)v : (int32_t)v - 65536;
            a->s[2 * i + c] = q / 32768.0;
        }
    }
    fclose(f); return 1;
bad:
    fclose(f); return 0;
}

static size_t wav_write(const char *name, const Audio *a) {
    FILE *f;
    size_t i, clipped = 0;
    uint32_t bytes;
    if (a->frames > (UINT32_MAX - 36u) / 4u || a->rate > UINT32_MAX / 4u) die("RIFF size limit exceeded");
    bytes = (uint32_t)(4 * a->frames);
    f = fopen(name, "wb"); if (!f) die("cannot create WAV");
    fwrite("RIFF", 1, 4, f); put32(f, bytes + 36);
    fwrite("WAVEfmt ", 1, 8, f); put32(f, 16); put16(f, 1); put16(f, 2);
    put32(f, a->rate); put32(f, a->rate * 4); put16(f, 4); put16(f, 16);
    fwrite("data", 1, 4, f); put32(f, bytes);
    for (i = 0; i < 2 * a->frames; ++i) {
        double v = a->s[i] * 32768.0;
        long q;
        if (!isfinite(v)) die("non-finite audio sample");
        /* Count saturation only when the rounded PCM value is out of range. */
        if (v >= 32767.5) { q = 32767; ++clipped; }
        else if (v <= -32768.5) { q = -32768; ++clipped; }
        else q = lround(v);
        put16(f, (uint16_t)q);
    }
    close_checked(f); return clipped;
}

/* Windowed sinc, Hamming window. Normalize the finite filter to H(0)=L.
 * The normalization is a constant scale; wc and the 1025-tap length stay fixed.
 */
static double design(double h[P]) {
    int k;
    double sum = 0, wc = PI / M;
    for (k = 0; k < P; ++k) {
        double d = k - (P - 1) / 2.0;
        double w = 0.54 - 0.46 * cos(2 * PI * k / (P - 1));
        h[k] = (d == 0 ? wc / PI : sin(wc * d) / (PI * d)) * w;
        sum += h[k];
    }
    for (k = 0; k < P; ++k) h[k] *= L / sum;
    return sum;
}
static size_t output_frames(size_t n) {
    uint64_t v;
    if (n > (UINT64_MAX - M + 1) / L) die("frame count overflow");
    v = ((uint64_t)n * L + M - 1) / M;
    if (v > SIZE_MAX) die("output exceeds addressable memory");
    return (size_t)v;
}

/* y[m] = sum_k h[k] u[mM-k], u[n]=x[n/L] if n%L==0, else zero.
 * Only k = (mM)%L + rL contributes. This IS the direct FIR LCCDE,
 * evaluated on the retained downsampled instants, with zero products skipped.
 * Zero initial conditions, causal delay retained, duration rounded upward.
 */
static Audio convert(const Audio *x, const double h[P]) {
    Audio y = audio_new(output_frames(x->frames), FS_OUT);
    size_t m;
    for (m = 0; m < y.frames; ++m) {
        uint64_t t = (uint64_t)m * M;
        int k;
        for (k = (int)(t % L); k < P; k += L) {
            uint64_t j;
            if (t < (uint64_t)k) continue;
            j = (t - k) / L;
            if (j >= x->frames) continue;
            y.s[2 * m] += h[k] * x->s[2 * (size_t)j];
            y.s[2 * m + 1] += h[k] * x->s[2 * (size_t)j + 1];
        }
    }
    return y;
}

static double response(const double h[P], double hz) {
    int k; double re = 0, im = 0, w = 2 * PI * hz / FS_HIGH;
    for (k = 0; k < P; ++k) { re += h[k] * cos(w * k); im -= h[k] * sin(w * k); }
    return hypot(re, im);
}
static FILE *result_file(const char *dir, const char *name) {
    char p[1024]; FILE *f;
    int n = snprintf(p, sizeof(p), "%s/%s", dir, name);
    if (n < 0 || (size_t)n >= sizeof(p)) die("result path too long");
    f = fopen(p, "w"); if (!f) die("cannot open result file; create results directory first");
    return f;
}

/* Iterative radix-2 FFT for analysis only; resampling uses time-domain FIR. */
static void fft(double *re, double *im, size_t n) {
    size_t i, j = 0, len;
    for (i = 1; i < n; ++i) {
        size_t bit = n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) {
            double t = re[i]; re[i] = re[j]; re[j] = t;
            t = im[i]; im[i] = im[j]; im[j] = t;
        }
    }
    for (len = 2; len <= n; len *= 2) {
        double ar = cos(-2 * PI / len), ai = sin(-2 * PI / len);
        size_t base;
        for (base = 0; base < n; base += len) {
            double wr = 1, wi = 0;
            for (j = 0; j < len / 2; ++j) {
                size_t a = base + j, b = a + len / 2;
                double vr = re[b] * wr - im[b] * wi, vi = re[b] * wi + im[b] * wr;
                double nw;
                re[b] = re[a] - vr; im[b] = im[a] - vi;
                re[a] += vr; im[a] += vi;
                nw = wr * ar - wi * ai; wi = wr * ai + wi * ar; wr = nw;
            }
        }
    }
}
static void spectrogram(const Audio *a, const char *dir, const char *name, size_t nfft, size_t hop) {
    FILE *f = result_file(dir, name);
    double *re = (double *)allocate(nfft, sizeof(double));
    double *im = (double *)allocate(nfft, sizeof(double));
    double *db = (double *)allocate(2 * (nfft / 2 + 1), sizeof(double));
    size_t start, k; int c;
    double wsum = 0;
    for (k = 0; k < nfft; ++k) wsum += 0.5 - 0.5 * cos(2 * PI * k / (nfft - 1));
    fprintf(f, "time_s,freq_hz,left_dbfs,right_dbfs\n");
    for (start = 0; start < a->frames; start += hop) {
        for (c = 0; c < 2; ++c) {
            for (k = 0; k < nfft; ++k) {
                double v = start + k < a->frames ? a->s[2 * (start + k) + c] : 0;
                re[k] = v * (0.5 - 0.5 * cos(2 * PI * k / (nfft - 1))); im[k] = 0;
            }
            fft(re, im, nfft);
            for (k = 0; k <= nfft / 2; ++k) {
                double factor = (k == 0 || k == nfft / 2) ? 1 : 2;
                double amp = factor * hypot(re[k], im[k]) / wsum;
                db[2 * k + c] = 20 * log10(fmax(amp, 1e-6));
            }
        }
        for (k = 0; k <= nfft / 2; ++k)
            fprintf(f, "%.6f,%.6f,%.5f,%.5f\n", (start + (nfft - 1) / 2.0) / a->rate,
                    (double)k * a->rate / nfft, db[2 * k], db[2 * k + 1]);
    }
    close_checked(f); free(re); free(im); free(db);
}
static void analyze(const Audio *x, const Audio *y, const double h[P], const char *dir) {
    FILE *f; int k, c; size_t n;
    f = result_file(dir, "coefficients.csv"); fprintf(f, "n,h\n");
    for (k = 0; k < P; ++k) fprintf(f, "%d,%.17g\n", k, h[k]); close_checked(f);
    f = result_file(dir, "response_audio.csv"); fprintf(f, "freq_hz,magnitude,relative_db\n");
    for (k = 0; k <= 2205; ++k) {
        double mag = response(h, k * 10.0);
        fprintf(f, "%d,%.12g,%.9g\n", k * 10, mag, 20 * log10(fmax(mag / L, 1e-12)));
    } close_checked(f);
    f = result_file(dir, "response_full.csv"); fprintf(f, "omega_over_pi,magnitude,relative_db\n");
    for (k = 0; k <= 4096; ++k) {
        double mag = response(h, FS_HIGH * 0.5 * k / 4096);
        fprintf(f, "%.9g,%.12g,%.9g\n", k / 4096.0, mag, 20 * log10(fmax(mag / L, 1e-12)));
    } close_checked(f);
    f = result_file(dir, "waveforms.csv"); fprintf(f, "signal,time_s,left,right\n");
    for (c = 0; c < 2; ++c) {
        const Audio *a = c ? y : x;
        size_t limit = (size_t)(0.04 * a->rate);
        if (limit > a->frames) limit = a->frames;
        for (n = 0; n < limit; ++n) fprintf(f, "%d,%.9g,%.9g,%.9g\n", c, (double)n / a->rate, a->s[2*n], a->s[2*n+1]);
    } close_checked(f);
    f = result_file(dir, "audio_metrics.csv"); fprintf(f, "signal,rate_hz,frames,seconds,channel,peak,rms\n");
    for (k = 0; k < 2; ++k) {
        const Audio *a = k ? y : x;
        for (c = 0; c < 2; ++c) {
            double peak = 0, power = 0;
            for (n = 0; n < a->frames; ++n) { double v = a->s[2*n+c]; peak = fmax(peak, fabs(v)); power += v*v; }
            fprintf(f, "%s,%u,%llu,%.9g,%s,%.9g,%.9g\n", k ? "output" : "input", (unsigned)a->rate,
                    (unsigned long long)a->frames, (double)a->frames / a->rate, c ? "right" : "left", peak, sqrt(power/a->frames));
        }
    } close_checked(f);
    spectrogram(x, dir, "spectrogram_input.csv", 1024, 882);
    spectrogram(y, dir, "spectrogram_output.csv", 256, 160);
}

/* A short original synthetic melody, not a recording of a commercial song.
 * Stereo differences: melody pan, harmony, bass, and note-dependent overtones.
 */
static Audio melody(void) {
    static const int notes[8] = {60, 64, 67, 71, 69, 65, 62, 60};
    Audio a = audio_new(4 * FS_IN, FS_IN);
    size_t n; int c;
    for (n = 0; n < a.frames; ++n) {
        double t = (double)n / FS_IN, local = fmod(t, 0.5);
        int note = (int)(t / 0.5), harm;
        double f0 = 440 * pow(2, (notes[note] - 69) / 12.0);
        double env = fmin(local / 0.012, 1.0) * fmin((0.5-local)/0.08, 1.0) * exp(-1.8*local);
        for (c = 0; c < 2; ++c) {
            double v = 0, pan = (note % 2 == c) ? 1.0 : 0.75;
            for (harm = 1; harm <= 16; ++harm)
                v += sin(2*PI*f0*harm*t + c*0.13*harm) / pow(harm, 1.4);
            a.s[2*n+c] = env * (0.22*pan*v + 0.09*sin(2*PI*(c ? f0*1.5 : f0/2)*t));
        }
    }
    return a;
}

static int failures = 0;
static void check(int ok, const char *name) {
    printf("%s %s\n", ok ? "PASS" : "FAIL", name); if (!ok) ++failures;
}
static double tone_amplitude(const Audio *a, double hz, int ch) {
    size_t i, first = a->rate / 10, last = a->frames - a->rate / 10;
    double re = 0, im = 0;
    for (i = first; i < last; ++i) {
        double phase = 2*PI*hz*i/a->rate;
        re += a->s[2*i+ch]*cos(phase); im -= a->s[2*i+ch]*sin(phase);
    }
    return 2*hypot(re,im)/(last-first);
}
static int selftest(const double h[P], const char *dir) {
    int k, c; size_t i;
    double sum = 0, sym = 0, maxerr = 0, dcerr = 0;
    Audio x, y, back;
    double *up, *dense;
    uint32_t rng = 123456789u;
    FILE *f;
    failures = 0;
    for (k = 0; k < P; ++k) { sum += h[k]; sym = fmax(sym, fabs(h[k]-h[P-1-k])); }
    check(fabs(sum-L)<1e-11 && sym<1e-14, "FIR symmetry and H(0)=80");
    check(output_frames(1)==1 && output_frames(441)==80 && output_frames(442)==81, "ceil(N*80/441), including short inputs");
    /* Independent reference: explicitly allocate zero-stuffed input, calculate
     * every high-rate FIR output, and only then decimate. */
    x = audio_new(97, FS_IN);
    for (i=0; i<2*x.frames; ++i) { rng = 1664525u*rng+1013904223u; x.s[i] = ((double)(rng>>8)/16777216.0-0.5)*0.5; }
    up = (double *)allocate(2*x.frames*L, sizeof(double));
    dense = (double *)allocate(2*x.frames*L, sizeof(double));
    for (i=0; i<x.frames; ++i) for(c=0;c<2;++c) up[2*i*L+c]=x.s[2*i+c];
    for (i=0; i<x.frames*L; ++i) for(k=0;k<P && (size_t)k<=i;++k)
        for(c=0;c<2;++c) dense[2*i+c] += h[k]*up[2*(i-k)+c];
    y=convert(&x,h);
    for (i=0;i<y.frames;++i) for(c=0;c<2;++c) maxerr=fmax(maxerr,fabs(y.s[2*i+c]-dense[2*i*M+c]));
    printf("Reference max absolute error: %.17g\n",maxerr);
    check(maxerr<1e-12,"polyphase equals explicit upsample/FIR/downsample, both channels");
    free(up);free(dense);free(x.s);free(y.s);
    x=audio_new(4410,FS_IN);y=convert(&x,h);
    for(i=0;i<2*y.frames;++i) if(y.s[i]!=0) break;
    check(i==2*y.frames,"silence remains exact zero"); free(y.s);
    x.s[0]=0.5; y=convert(&x,h);
    maxerr=0;
    for(i=0;i<y.frames;++i) { double expected=i*M<P?0.5*h[i*M]:0; maxerr=fmax(maxerr,fabs(y.s[2*i]-expected)); maxerr=fmax(maxerr,fabs(y.s[2*i+1])); }
    check(maxerr<1e-14,"left impulse response and no right-channel leakage"); free(y.s);
    for(i=0;i<x.frames;++i) { x.s[2*i]=0.25;x.s[2*i+1]=-0.125; }
    y=convert(&x,h);
    for(i=10;i<y.frames;++i) dcerr=fmax(dcerr,fabs(y.s[2*i]-0.25));
    printf("Constant-input worst deviation: %.9g (finite-filter phase ripple)\n",dcerr);
    check(dcerr<0.002,"constant gain within finite-window tolerance");free(x.s);free(y.s);
    /* FFT checked against a separate direct DFT. */
    { double re[32],im[32]={0},original[32]; maxerr=0;
      for(k=0;k<32;++k) re[k]=original[k]=sin(k*0.7)+0.2*cos(k*1.8);
      fft(re,im,32);
      for(k=0;k<32;++k) { double r=0,q=0;int j;for(j=0;j<32;++j){r+=original[j]*cos(2*PI*k*j/32);q-=original[j]*sin(2*PI*k*j/32);}maxerr=fmax(maxerr,hypot(re[k]-r,im[k]-q)); }
      check(maxerr<1e-11,"analysis FFT matches direct DFT"); }
    f=result_file(dir,"tone_test.csv");fprintf(f,"input_hz,output_alias_hz,expected_gain,measured_gain,relative_db\n");
    { const double freqs[]={500,1000,3000,4500,6000,10000};
      for(k=0;k<6;++k) {
        double hz=freqs[k],alias=fabs(remainder(hz,FS_OUT)),gain,expected=response(h,hz)/L;
        x=audio_new(FS_IN,FS_IN);
        for(i=0;i<x.frames;++i) {x.s[2*i]=0.25*sin(2*PI*hz*i/FS_IN);x.s[2*i+1]=0.15*cos(2*PI*hz*i/FS_IN);}
        y=convert(&x,h);gain=tone_amplitude(&y,alias,0)/0.25;
        fprintf(f,"%.0f,%.0f,%.12g,%.12g,%.9g\n",hz,alias,expected,gain,20*log10(gain));
        check(fabs(gain-expected)<0.002 && fabs(tone_amplitude(&y,alias,1)/0.15-expected)<0.002,"tone gain agrees with H(f)/80 (including aliasing)");
        free(x.s);free(y.s);
      }
    } close_checked(f);
    /* WAV round-trip, standard header and odd-sized metadata chunk. */
    { char name[1024]; int ok;
      snprintf(name,sizeof(name),"%s/test_tmp.wav",dir);
      x=audio_new(3,FS_IN);x.s[0]=-1;x.s[1]=32767.0/32768;x.s[2]=0.125;x.s[3]=-0.125;
      check(wav_write(name,&x)==0,"PCM endpoints do not clip");
      ok=wav_read(name,&back);check(ok && back.frames==3 && back.rate==FS_IN,"WAV header round-trip");
      if(ok) {check(memcmp(x.s,back.s,6*sizeof(double))==0,"WAV sample round-trip");free(back.s);}free(x.s);
      f=fopen(name,"wb");if(!f)die("test file");
      fwrite("RIFF",1,4,f);put32(f,50);fwrite("WAVEJUNK",1,8,f);put32(f,1);fputc(7,f);fputc(0,f);
      fwrite("fmt ",1,4,f);put32(f,16);put16(f,1);put16(f,2);put32(f,FS_IN);put32(f,FS_IN*4);put16(f,4);put16(f,16);
      fwrite("data",1,4,f);put32(f,4);put16(f,100);put16(f,200);close_checked(f);
      ok=wav_read(name,&back);check(ok && back.frames==1,"WAV skips odd-length JUNK chunk");if(ok)free(back.s);
      f=fopen(name,"wb");if(!f)die("test file");fwrite("RIFF",1,4,f);put32(f,500);fwrite("WAVE",1,4,f);close_checked(f);
      ok=wav_read(name,&back);check(!ok,"truncated RIFF rejected");if(ok)free(back.s);
      remove(name);
    }
    printf("Self-test failures: %d\n",failures);return failures?EXIT_FAILURE:EXIT_SUCCESS;
}

int main(int argc, char **argv) {
    double h[P]; Audio x,y; size_t clipped;
    double raw_sum=design(h);
    if(argc==3 && !strcmp(argv[1],"demo")) {
        x=melody();clipped=wav_write(argv[2],&x);free(x.s);
        printf("Generated original stereo melody: 44100 Hz, 16 bit, 4 s; clipped=%llu\n",(unsigned long long)clipped);return 0;
    }
    if(argc==4 && !strcmp(argv[1],"convert")) {
        if(!strcmp(argv[2],argv[3]))die("input and output paths must differ");
        if(!wav_read(argv[2],&x))die("input must be a valid stereo PCM16 WAV");
        if(x.rate!=FS_IN)die("input sample rate must be 44100 Hz");
        y=convert(&x,h);clipped=wav_write(argv[3],&y);
        printf("L=%d M=%d P=%d H(0)=80 wc=pi/441\n",L,M,P);
        printf("Windowed unit-gain sinc sum=%.12g; normalization=%.12g\n",raw_sum,L/raw_sum);
        printf("Input: %llu frames at 44100 Hz; output: %llu frames at 8000 Hz\n",(unsigned long long)x.frames,(unsigned long long)y.frames);
        printf("Delay: %.12g seconds; clipped channel samples: %llu\n",512.0/FS_HIGH,(unsigned long long)clipped);
        free(x.s);free(y.s);return 0;
    }
    if(argc==5 && !strcmp(argv[1],"analyze")) {
        if(!wav_read(argv[2],&x)||!wav_read(argv[3],&y))die("invalid WAV for analysis");
        if(x.rate!=FS_IN||y.rate!=FS_OUT)die("analysis expects 44100 Hz input and 8000 Hz output");
        analyze(&x,&y,h,argv[4]);free(x.s);free(y.s);printf("C analysis CSV files written to %s\n",argv[4]);return 0;
    }
    if(argc==3 && !strcmp(argv[1],"selftest"))return selftest(h,argv[2]);
    fprintf(stderr,"Usage:\n  %s demo input.wav\n  %s convert input.wav output.wav\n  %s analyze input.wav output.wav results\n  %s selftest results\n",argv[0],argv[0],argv[0],argv[0]);
    return EXIT_FAILURE;
}
