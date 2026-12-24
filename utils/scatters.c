//#include <genfft.h>
#include "par.h"
#include "segy.h"
#include <time.h>
#include <math.h>
#include <assert.h>

#define _POSIX_C_SOURCE 200809L
#include <complex.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NINT(x) ((int)((x)>0.0?(x)+0.5:(x)-0.5))

#define MAX_FFT 4096
#define MAX_RECEIVERS 512
#define MAX_ITERATIONS 100

int getFileInfo(char *filename, int *n1, int *n2, int *ngath, float *d1, float *d2, float *f1, float *f2, float *xmin, float *xmax, float *sclsxgx, int *nxm);
int disp_fileinfo(char *file, int n1, int n2, float f1, float f2, float d1, float d2, segy *hdrs);
int readData(FILE *fp, float *data, segy *hdrs, int n1);

typedef struct {
    int fft_exponent;
    int strip_samples;
    double half_width;
    double dt;
    double density;
    double compressibility;
    double imaginary_wavenumber;
    double error_criterion;
    double source_spacing;
    double source_z;
    int source_count;
    double receiver_spacing;
    double receiver_z;
    int receiver_count;
    double strip_z;
    int configuration;
    int field;
    const char *wavelet_path;
    char *output_path;
    int verbose;
} Parameters;

typedef struct {
    double dt;
    size_t count;
    float *samples;
} Wavelet;


/************ self documentation ***********/
char *sdoc[] = {
"  ",
" scatters - Conjugate Gradient scheme to solve scattering by a strip",
"  ",
" scatters file_out= config= field= [optional parameters]",
"                                   ",
" Required parameters:                      ",
"  ",
"   file_in= ............ Input file (real x-t data)",
"   choice= ............. type of basic operation (see below)",
"  ",
" SAMPLING AND SOURCE DEFINITION ",
"   file_src=spike ........... source wavelet (overrules dt)",
"   nt=256 ................... number of samples",
"   dt=0.004 ................. stepsize in time-direction ",
"   fmin=0 ................... minimum frequency",
"   fmax=70 .................. maximum frequency",
"   fft=9 .................... FFT size is 2^fft, 0 <= fft <= 12\n", 
"   halfwidth=70 ............. half strip width (m)\n", 
"   nstrip=41 ................ odd strip sample count\n", 
"   dt=0.002 ................. sample interval (s); wavelet SU dt overrides\n", 
"   rho=1024 ................. medium density\n", 
"   compressibility=4.60e-10 . medium compressibility\n", 
"   imk=0.0013726469 ......... positive imaginary wavenumber (1/m)\n", 
"   err=1e-6 ................. normalized CG residual tolerance\n", 
"   dxsrc=3.5 ................ spacing between source shots (m)\n", 
"   zsrc=500 ................. source depth (m)\n", 
"   nsrc=1 ................... number of source shots\n", 
"   dxrcv=3.5................. receiver spacing (m)\n", 
"   zrcv=500 ................. receiver depth (m)\n", 
"   nrcv=201 ................. receivers per shot\n", 
"   zstrip=0 ................. strip center depth (m)\n", 
"   config=3 ................. 1/2 compliant, 3/4 rigid; 2/4 halfspace\n", 
"   field=3 .................. 1/2 pressure, 3/4 particle velocity field\n", 
"                              1/3 total, 2/4 scattered field only\n", 
"   verbose=0 ................ silent option; >0 display info",
"  ",
"  Options for config: ",
"        1) compliant strip in unbounded medium; zstrip=0 ",
"        2) compliant strip in halfspace; zstrip=20 ",
"        3) rigid strip in unbounded medium ; zstrip=0 ",
"        4) rigid strip in halfspace; zstrip=20 ",
"  ",
"  Options for field: ",
"            1) total_pressure = direct + scattered field ",
"            2) scattered pressure field",
"            3) total_particle_velocity = direct + scattered field ",
"            4) scattered particle_velocity field",
"  ",
" author  : Jan Thorbecke : 12-1990 (janth@xs4all.nl)",
"                         : revision 2026",
" ",
NULL};
/**************** end self doc ***********************************/

static void fft(double complex *values, int n, int sign)
{
    int j = 0;
    for (int i = 0; i < n - 1; ++i) {
        if (i < j) {
            double complex temp = values[i];
            values[i] = values[j];
            values[j] = temp;
        }
        int bit = n >> 1;
        while (bit > 0 && j >= bit) {
            j -= bit;
            bit >>= 1;
        }
        j += bit;
    }

    for (int length = 2; length <= n; length <<= 1) {
        double angle = sign * 2.0 * M_PI / length;
        double complex step = cos(angle) + I * sin(angle);
        for (int start = 0; start < n; start += length) {
            double complex factor = 1.0;
            for (int k = 0; k < length / 2; ++k) {
                double complex even = values[start + k];
                double complex odd = factor * values[start + k + length / 2];
                values[start + k] = even + odd;
                values[start + k + length / 2] = even - odd;
                factor *= step;
            }
        }
    }
    if (sign < 0) {
        for (int i = 0; i < n; ++i)
            values[i] /= n;
    }
}

static double spectral_wavenumber(int index, int n, double dk)
{
    int kindex = index <= n / 2 ? index : index - n;
    return (double)kindex * dk;
}

static double complex gamma_at(double complex ck, double kx)
{
    return csqrt(ck * ck - kx * kx);
}

static double complex green_base(double kx, double complex gamma,
                                 double x, double z, double source_z,
                                 int configuration, int rigid_kernel)
{
    double complex phase1 =
        cexp(I * (-x * kx + gamma * fabs(z - source_z)));
    double complex phase2 =
        cexp(I * (-x * kx + gamma * fabs(z + source_z)));
    double complex value;
    if (configuration == 1 || configuration == 3) {
        value = phase1;
    } else if (rigid_kernel) {
        value = phase1 + phase2;
    } else {
        value = phase1 - phase2;
    }
    if (rigid_kernel)
        return 2.0 * value * gamma;
    return 2.0 * value / gamma;
}

static void strip_green(double complex *green, int n, double dk,
                        double complex ck, double complex zeta,
                        double strip_z, int configuration)
{
    int rigid = configuration >= 3;
    for (int i = 0; i < n; ++i) {
        double kx = spectral_wavenumber(i, n, dk);
        double complex gamma = gamma_at(ck, kx);
        double complex base;
        if (configuration == 1 || configuration == 3)
            base = green_base(kx, gamma, 0.0, strip_z, 0.0,
                              configuration, rigid);
        else
            base = green_base(kx, gamma, 0.0, strip_z, strip_z,
                              configuration, rigid);
        if (rigid)
            green[i] = base * (-I / (4.0 * zeta));
        else
            green[i] = base * (I * zeta / 4.0);
    }
}

static void incident_field(double complex *incident, int n, int ns,
                           int lb, int ub, double dk, double dx,
                           double complex ck, double complex zeta,
                           double source_x, double source_z, double strip_z,
                           int configuration)
{
    double complex spectrum[MAX_FFT];
    for (int i = 0; i < n; ++i) {
        double kx = spectral_wavenumber(i, n, dk);
        double complex gamma = gamma_at(ck, kx);
        double complex phase1 =
            cexp(I * (-source_x * kx + gamma * fabs(strip_z - source_z)));
        double complex phase2 =
            cexp(I * (-source_x * kx + gamma * fabs(strip_z + source_z)));
        if (configuration <= 2) {
            double complex base;
            if (configuration == 1)
                base = 2.0 * phase1 / gamma;
            else
                base = 2.0 * (phase1 - phase2) / gamma;
            spectrum[i] = base * I * zeta / 4.0;
        } else {
            double complex image = configuration == 4 ? phase2 : 0.0;
            spectrum[i] = (phase1 - image) / 2.0;
        }
    }
    fft(spectrum, n, -1);
    for (int j = 0; j < ns; ++j) {
        int index = lb + j;
        int shifted = (index + n / 2) % n;
        incident[j] = spectrum[shifted] / dx;
    }
    (void)ub;
}

static void apply_k(double complex *target, const double complex *source,
                    const double complex *green, int n, int lb, int ub)
{
    double complex work[MAX_FFT];
    memset(work, 0, (size_t)n * sizeof(*work));
    for (int i = lb; i <= ub; ++i)
        work[i] = source[i - lb];
    fft(work, n, 1);
    for (int i = 0; i < n; ++i)
        work[i] *= green[i];
    fft(work, n, -1);
    for (int i = lb; i <= ub; ++i)
        target[i - lb] = work[i];
}

static void apply_k_adjoint(double complex *target,
                            const double complex *source,
                            const double complex *green, int n,
                            int lb, int ub)
{
    double complex work[MAX_FFT];
    memset(work, 0, (size_t)n * sizeof(*work));
    for (int i = lb; i <= ub; ++i)
        work[i] = source[i - lb];
    fft(work, n, 1);
    for (int i = 0; i < n; ++i)
        work[i] *= conj(green[i]);
    fft(work, n, -1);
    for (int i = lb; i <= ub; ++i)
        target[i - lb] = work[i];
}

static void apply_p(double complex *target, const double complex *source,
                    const double complex *green, int n, int lb, int ub,
                    int adjoint)
{
    double complex work[MAX_FFT];
    memset(work, 0, (size_t)n * sizeof(*work));
    for (int i = lb; i <= ub; ++i)
        work[i] = source[i - lb];
    fft(work, n, 1);
    for (int i = 0; i < n; ++i) {
        double complex denominator = adjoint ? conj(green[i]) : green[i];
        if (cabs(denominator) < 1e-280)
            denominator = 1e-280;
        work[i] /= denominator;
    }
    fft(work, n, -1);
    for (int i = lb; i <= ub; ++i)
        target[i - lb] = work[i];
}

static void apply_top(double complex *target, const double complex *source,
                      const double complex *green, int n, int lb, int ub,
                      int ns)
{
    double complex first[MAX_FFT], second[MAX_FFT];
    apply_k_adjoint(first, source, green, n, lb, ub);
    apply_p(second, first, green, n, lb, ub, 1);
    apply_p(target, second, green, n, lb, ub, 0);
    (void)ns;
}

static double complex inner_product(const double complex *left,
                                    const double complex *right,
                                    int count, double dx)
{
    double complex sum = 0.0;
    for (int i = 0; i < count; ++i)
        sum += conj(left[i]) * right[i];
    return dx * sum;
}

static int solve_cg(double complex *solution, const double complex *green,
                    const double complex *initial, int ns, double dx,
                    int n, int lb, int ub, double tolerance, double *error)
{
    double complex residual[MAX_FFT];
    double complex q[MAX_FFT], v[MAX_FFT], vprev[MAX_FFT], qprev[MAX_FFT];
    double initial_norm = sqrt(fmax(0.0, creal(inner_product(
        initial, initial, ns, dx))));
    memcpy(residual, initial, (size_t)ns * sizeof(*residual));
    memset(solution, 0, (size_t)ns * sizeof(*solution));
    if (initial_norm <= 1e-280) {
        *error = 0.0;
        return 0;
    }
    *error = 1.0;

    for (int iteration = 1; iteration <= MAX_ITERATIONS; ++iteration) {
        double complex numerator, denominator, alpha;
        apply_top(q, residual, green, n, lb, ub, ns);
        apply_k(v, q, green, n, lb, ub);
        if (iteration > 1) {
            double complex beta_den =
                inner_product(vprev, vprev, ns, dx);
            if (cabs(beta_den) < 1e-280)
                return iteration - 1;
            double complex beta =
                -inner_product(vprev, v, ns, dx) / beta_den;
            for (int i = 0; i < ns; ++i) {
                v[i] += beta * vprev[i];
                q[i] += beta * qprev[i];
            }
        }
        numerator = inner_product(v, residual, ns, dx);
        denominator = inner_product(v, v, ns, dx);
        if (cabs(denominator) < 1e-280)
            return iteration - 1;
        alpha = -numerator / denominator;
        for (int i = 0; i < ns; ++i) {
            solution[i] -= alpha * q[i];
            residual[i] += alpha * v[i];
        }
        *error = sqrt(fmax(0.0, creal(inner_product(
            residual, residual, ns, dx)))) / initial_norm;
        if (*error <= tolerance)
            return iteration;
        memcpy(vprev, v, (size_t)ns * sizeof(*v));
        memcpy(qprev, q, (size_t)ns * sizeof(*q));
    }
    return MAX_ITERATIONS;
}

static double complex rigid_field_kernel(double kx, double complex gamma,
                                         double source_x, double receiver_z,
                                         double strip_z, int configuration)
{
    double complex phase1 =
        cexp(I * (-source_x * kx + gamma * fabs(receiver_z - strip_z)));
    double complex phase2 =
        cexp(I * (-source_x * kx + gamma * fabs(receiver_z + strip_z)));
    double complex image = configuration == 2 || configuration == 4
                               ? phase2 : 0.0;
    return -(phase1 - image) / 8.0;
}

static void receiver_green(double complex *green, int n, double dk,
                           double complex ck, double complex zeta,
                           double receiver_z,
                           double strip_z, int configuration, int field)
{
    int pressure = field == 1 || field == 2;
    int strip_rigid = configuration >= 3;
    int want_rigid_kernel = pressure ? strip_rigid : !strip_rigid;
    for (int i = 0; i < n; ++i) {
        double kx = spectral_wavenumber(i, n, dk);
        double complex gamma = gamma_at(ck, kx);
        if (want_rigid_kernel) {
            green[i] = rigid_field_kernel(kx, gamma, 0.0, receiver_z,
                                           strip_z, configuration);
        } else {
            double complex base =
                green_base(kx, gamma, 0.0, receiver_z, strip_z,
                           configuration, strip_rigid);
            if (strip_rigid)
                green[i] = base * (-I / (4.0 * zeta));
            else
                green[i] = base * (I * zeta / 4.0);
        }
    }
}

static double complex direct_spectral(double kx, double complex gamma,
                                      double complex zeta, double source_x,
                                      double receiver_z, double source_z,
                                      int configuration, int field)
{
    int halfspace = configuration == 2 || configuration == 4;
    double complex phase1 =
        cexp(I * (-source_x * kx + gamma * fabs(source_z - receiver_z)));
    double complex phase2 =
        cexp(I * (-source_x * kx + gamma * fabs(source_z + receiver_z)));
    if (field == 3) {
        return (phase1 - (halfspace ? phase2 : 0.0)) / 2.0;
    }
    if (configuration == 2 || configuration == 4)
        return 2.0 * (phase1 - phase2) / gamma * I * zeta / 4.0;
    return 2.0 * phase1 / gamma * I * zeta / 4.0;
}

static double complex interpolate(const double complex *values, int count,
                                  double dx, double x)
{
    double coordinate = x / dx + (count - 1) / 2.0;
    int left = (int)floor(coordinate);
    if (left < 0)
        return values[0];
    if (left >= count - 1)
        return values[count - 1];
    double fraction = coordinate - left;
    return values[left] * (1.0 - fraction) + values[left + 1] * fraction;
}

static void calculate_receiver_field(double complex *output,
                                     const double complex *solution,
                                     const double complex *field_green,
                                     int n, int ns, int lb, int ub,
                                     double strip_dx, double receiver_dx,
                                     double source_x, double source_z,
                                     double receiver_z,
                                     double dk_receiver,
                                     double complex ck, double complex zeta,
                                     int configuration, int field,
                                     int receiver_count, int nrec_offset,
                                     int total_field)
{
    double complex direct[MAX_FFT];
    double complex qgrid[MAX_FFT], direct_spectrum[MAX_FFT];
    int do_direct = total_field;
    memset(qgrid, 0, (size_t)n * sizeof(*qgrid));
    for (int i = 0; i < n; ++i) {
        double x = (double)(i - n / 2) * receiver_dx;
        if (x >= -((ns - 1) * strip_dx / 2.0) - 1e-9 &&
            x <= ((ns - 1) * strip_dx / 2.0) + 1e-9)
            qgrid[i] = interpolate(solution, ns, strip_dx, x);
    }
    fft(qgrid, n, 1);
    for (int i = 0; i < n; ++i)
        qgrid[i] *= field_green[i];
    fft(qgrid, n, -1);
    if (do_direct) {
        for (int i = 0; i < n; ++i) {
            double kx = spectral_wavenumber(i, n, dk_receiver);
            double complex gamma = gamma_at(ck, kx);
            direct_spectrum[i] = direct_spectral(
                kx, gamma, zeta, source_x, receiver_z, source_z,
                configuration, field);
        }
        fft(direct_spectrum, n, -1);
        for (int i = 0; i < n; ++i)
            direct[i] = -direct_spectrum[(i + n / 2) % n] / receiver_dx;
    }

    for (int j = 0; j < receiver_count; ++j) {
        int index = n / 2 + nrec_offset + j;
        if (index < 0 || index >= n)
            verr("receiver array falls outside the FFT grid");
        output[j] = qgrid[index];
        if (do_direct)
            output[j] += direct[index];
    }
    (void)lb;
    (void)ub;
}

static void run(const Parameters *p, const Wavelet *wavelet)
{
    int n = 1 << p->fft_exponent;
    int ns = p->strip_samples;
    int lb = (n - ns) / 2;
    int ub = lb + ns - 1;
    double dx = 2.0 * p->half_width / (ns - 1);
    double velocity = 1.0 / sqrt(p->density * p->compressibility);
    double df, dk_strip, dk_receiver, taper_rate;
    double complex *wavelet_spectrum, *green, *incident, *solution;
    double complex *receiver_green_values, *receiver_values;
    float *wavelet_time, *trace_samples;
    double complex *scatters_spectra;
    FILE *fp_out;
    segy hdrs;
    size_t  nwrite;

    int is_pressure = p->field == 1 || p->field == 2;
    int total_field = p->field == 1 || p->field == 3;
    int frequency_field = is_pressure ? 1 : 3;

    df = 1.0 / (n * wavelet->dt);
    dk_strip = 2.0 * M_PI / (dx * n);
    dk_receiver = 2.0 * M_PI / (p->receiver_spacing * n);
    taper_rate = velocity * p->imaginary_wavenumber;
    wavelet_time = calloc((size_t)n, sizeof(*wavelet_time));
    trace_samples = calloc((size_t)n, sizeof(*trace_samples));
    wavelet_spectrum = calloc((size_t)n, sizeof(*wavelet_spectrum));
    green = calloc((size_t)n, sizeof(*green));
    incident = calloc((size_t)ns, sizeof(*incident));
    solution = calloc((size_t)ns, sizeof(*solution));
    receiver_green_values = calloc((size_t)n, sizeof(*receiver_green_values));
    receiver_values =
        calloc((size_t)p->receiver_count, sizeof(*receiver_values));
    if (!wavelet_time || !trace_samples || !wavelet_spectrum || !green ||
        !incident || !solution || !receiver_green_values || !receiver_values)
        verr("memory allocation failed");

    for (size_t i = 0; i < wavelet->count; ++i) {
        double atten = exp(-(double)i * wavelet->dt * taper_rate);
        wavelet_time[i] = (float)(wavelet->samples[i] * atten);
    }
    for (int i = 0; i < n; ++i)
        wavelet_spectrum[i] = wavelet_time[i];
    fft(wavelet_spectrum, n, 1);
    wavelet_spectrum[0] = 0.0;

    scatters_spectra = calloc((size_t)p->receiver_count * n, sizeof(double complex));
    if (scatters_spectra == NULL)
        verr("cannot allocate receiver spectra");

    fp_out = fopen(p->output_path, "wb");
    if (fp_out == NULL) {
        fprintf(stderr, "scatters: cannot create %s: %s\n",
                p->output_path, strerror(errno));
        exit(EXIT_FAILURE);
    }

        hdrs.f1 = 0.0;
        hdrs.d1 = wavelet->dt;
        hdrs.d2 = p->receiver_spacing;
        hdrs.ns = n;
        hdrs.dt = (int)1000000*wavelet->dt;
        hdrs.trwf= p->receiver_count;
        hdrs.scalco = -1000;
        hdrs.trid = TREAL;

    for (int shot = 0; shot < p->source_count; ++shot) {
        double source_x =
            (shot - (p->source_count / 2)) * p->source_spacing;
        double receiver_x0 =
            source_x - p->receiver_spacing * (p->receiver_count / 2);
        int receiver_offset = (int)lrint(receiver_x0 / p->receiver_spacing);
        memset(scatters_spectra, 0,
               (size_t)p->receiver_count * n * sizeof(*scatters_spectra));
        memset(trace_samples, 0, (size_t)n * sizeof(*trace_samples));

        if (p->verbose)
            fprintf(stderr, "shot %d/%d: source x=%g m\n",
                    shot + 1, p->source_count, source_x);

        for (int frequency = 1; frequency <= n / 2; ++frequency) {
            double omega_real = 2.0 * M_PI * frequency * df;
            double complex omega =
                omega_real + I * velocity * p->imaginary_wavenumber;
            double complex ck =
                omega_real / velocity + I * p->imaginary_wavenumber;
            double complex zeta = I * omega * p->density;
            double error;
            int iterations;
            double complex response_spectrum[MAX_FFT];

            strip_green(green, n, dk_strip, ck, zeta, p->strip_z,
                        p->configuration);
            incident_field(incident, n, ns, lb, ub, dk_strip, dx, ck, zeta,
                           source_x, p->source_z, p->strip_z,
                           p->configuration);
            iterations = solve_cg(solution, green, incident, ns, dx,
                                  n, lb, ub, p->error_criterion, &error);
            if (error > p->error_criterion) {
                fprintf(stderr,
                        "scatters: CG did not converge (shot %d, bin %d, "
                        "residual %.3e after %d iterations)\n",
                        shot + 1, frequency, error, iterations);
                fclose(fp_out);
                exit(EXIT_FAILURE);
            }

            receiver_green(receiver_green_values, n, dk_receiver, ck, zeta,
                           p->receiver_z, p->strip_z,
                           p->configuration, frequency_field);

            calculate_receiver_field(
                response_spectrum, solution, receiver_green_values, n, ns,
                lb, ub, dx, p->receiver_spacing, source_x, p->source_z,
                p->receiver_z, dk_receiver, ck, zeta,
                p->configuration, frequency_field, p->receiver_count,
                receiver_offset, total_field);

            for (int receiver = 0; receiver < p->receiver_count; ++receiver)
                receiver_values[receiver] = response_spectrum[receiver];

            for (int receiver = 0; receiver < p->receiver_count; ++receiver)
                scatters_spectra[receiver * n + frequency] =
                    receiver_values[receiver] *
                    wavelet_spectrum[frequency] / df;
        }

        for (int receiver = 0; receiver < p->receiver_count; ++receiver) {
            double complex *spectrum = &scatters_spectra[receiver * n];
            spectrum[n / 2] = 0.0;
            for (int frequency = 1; frequency < n / 2; ++frequency)
                spectrum[n - frequency] = conj(spectrum[frequency]);
            fft(spectrum, n, -1);
            for (int sample = 0; sample < n; ++sample) {
                double scale = 1.0 / (n * wavelet->dt);
                if (sample < n / 2)
                    scale *= exp(sample * wavelet->dt * taper_rate);
                trace_samples[sample] = (float)(creal(spectrum[sample]) * scale);
            }
            //unsigned char header[TRCBYTES];
            double receiver_x = receiver_x0 + receiver * p->receiver_spacing;

            hdrs.f2 = receiver_x0;
            hdrs.sx = NINT(source_x*1000);
            hdrs.offset = NINT((receiver_x-source_x)*1000);
            hdrs.gx = NINT(receiver_x*1000);
            hdrs.tracl = receiver+1;
            hdrs.tracf= shot*p->receiver_count+receiver+1;
            hdrs.fldr = shot+1;
            hdrs.trwf = p->receiver_count;

            nwrite = fwrite( &hdrs, 1, TRCBYTES, fp_out);
            assert(nwrite == TRCBYTES);
            nwrite = fwrite( &trace_samples[0], sizeof(float), n, fp_out);
            assert(nwrite == (size_t)n);

        }
    }

    if (fclose(fp_out) != 0)
        verr("error closing SU output");
    if (p->verbose)
        fprintf(stderr, "wrote %s (%d shots, %d traces/shot, %d samples)\n",
                p->output_path, p->source_count, p->receiver_count, n);

    free(scatters_spectra);
    free(wavelet->samples);
    free(wavelet_time);
    free(trace_samples);
    free(wavelet_spectrum);
    free(green);
    free(incident);
    free(solution);
    free(receiver_green_values);
    free(receiver_values);
}

int main(int argc, char **argv)
{
    Parameters p;
    FILE    *fp_in;
    char    *file_src;
    int     n1, n2, i, ngath, ntraces;
    float   d1, d2, f1, f2, xmin, xmax, scl;
    float   *tmpdata;
    segy    *hdrs;
    Wavelet wavelet;

    initargs(argc, argv);
    requestdoc(1);
    if(!getparint("verbose", &p.verbose)) p.verbose = 0;
    if(!getparstring("file_src", &file_src)) file_src = NULL;
    if(!getparint("fft", &p.fft_exponent)) p.fft_exponent = 9;
    if(!getpardouble("halfwidth", &p.half_width)) p.half_width = 70.0;
    if(!getparint("nstrip", &p.strip_samples)) p.strip_samples = 41;
    if(!getpardouble("rho", &p.density)) p.density = 1024.0;
    if(!getpardouble("compressibility", &p.compressibility)) p.compressibility = 460e-12;
    if(!getpardouble("imk", &p.imaginary_wavenumber)) p.imaginary_wavenumber = 0.0013726469;
    if(!getpardouble("err", &p.error_criterion)) p.error_criterion = 1e-6;
    if(!getpardouble("dxsrc", &p.source_spacing)) p.source_spacing = 3.5;
    if(!getpardouble("zsrc", &p.source_z)) p.source_z = 500.0;
    if(!getparint("nsrc", &p.source_count)) p.source_count = 1;
    if(!getpardouble("dxrcv", &p.receiver_spacing)) p.receiver_spacing = 3.5;
    if(!getpardouble("zrcv", &p.receiver_z)) p.receiver_z = 500.0;
    if(!getparint("nrcv", &p.receiver_count)) p.receiver_count = 201;
    if(!getpardouble("zstrip", &p.strip_z)) p.strip_z = 0.0;
    if(!getparint("config", &p.configuration)) p.configuration = 3;
    if(!getparint("field", &p.field)) p.field = 3;
    if(!getparstring("file_out", &p.output_path)){
        if (p.verbose) vwarn("parameter file_out not found, assume pipe");
        p.output_path = NULL;
    }

    if (p.fft_exponent < 1 || p.fft_exponent > 12)
        verr("fft must be between 1 and 12");
    if (p.strip_samples < 3 || p.strip_samples > MAX_FFT ||
        p.strip_samples > (1 << p.fft_exponent) ||
        (p.strip_samples % 2) == 0)
        verr("ns must be odd, positive, and no greater than the FFT size");
    if (p.half_width <= 0.0 || p.density <= 0.0 ||
        p.compressibility <= 0.0 || p.error_criterion <= 0.0)
        verr("halfwidth, rho, compressibility, and err must be positive");
    if (p.imaginary_wavenumber <= 0.0)
        verr("imk must be positive");
    if (p.source_count < 1 || p.receiver_count < 1 ||
        p.receiver_count > MAX_RECEIVERS)
        verr("nsources must be positive and nrec must be in [1,512]");
    if ((1 << p.fft_exponent) < 2 * p.receiver_count)
        verr("FFT size must be at least twice the receiver count");
    if (p.receiver_spacing <= 0.0)
        verr("receiver_spacing must be positive");
    if (p.configuration < 1 || p.configuration > 4)
        verr("config must be one of 1, 2, 3, or 4");
    if (p.field < 1 || p.field > 4)
        verr("field must be one of 1, 2, 3, or 4");
    if ((p.configuration == 1 || p.configuration == 3)) {
        if(!getpardouble("zstrip", &p.strip_z)) p.strip_z = 0.0;
        if (p.strip_z > 0) verr("unbounded configurations require strip_z <= 0");
    }
    if ((p.configuration == 2 || p.configuration == 4)) {
        if(!getpardouble("zstrip", &p.strip_z)) p.strip_z = 20.0;
        if (p.strip_z <= 0.0) verr("halfspace configurations require strip_z > 0");
    }

    /* ========================= Opening wavelet file ====================== */

    int nfft = 1 << p.fft_exponent;
    if (file_src == NULL){
        if(!getpardouble("dt", &wavelet.dt)) wavelet.dt = 0.002;
        wavelet.samples = calloc((size_t)nfft, sizeof(float));
        wavelet.count = (size_t)nfft;
        if (wavelet.samples == NULL)
            verr("cannot allocate default wavelet");
        wavelet.samples[0] = 1.0f;
    }
    else {
        if (p.verbose) vmess("Reading wavelet from file %s.", file_src);
        ngath = 1;
        getFileInfo(file_src, &n1, &n2, &ngath, &d1, &d2, &f1, &f2, &xmin, &xmax, &scl, &ntraces);

        fp_in = fopen(file_src, "r");
        if (fp_in == NULL) verr("error on opening input file_src=%s", file_src);

        tmpdata = (float *)calloc(n1*n2,sizeof(float));
        hdrs = (segy *) calloc(n2,sizeof(segy));

        n2 = readData(fp_in, tmpdata, hdrs, n1);
        fclose(fp_in);
        if (p.verbose) {
            disp_fileinfo(file_src, n1, n2, f1,  f2,  d1,  d2, hdrs);
        }
        wavelet.dt = d1;
        wavelet.count = (size_t)nfft;
        wavelet.samples = (float *)calloc(nfft,sizeof(float));

        if (n1 <= nfft) {
            for (i = 0; i < n1; i++) wavelet.samples[i] = tmpdata[i];
            for (i = n1; i < nfft; i++) wavelet.samples[i] = 0.0;
        }
        else {
            vwarn("file_src %d has more samples than %d FFT samples", n1, nfft);
            for (i = 0; i < nfft; i++) wavelet.samples[i] = tmpdata[i];
        }
        if( tmpdata ) free(tmpdata);
        if( hdrs ) free( (void *) hdrs);
    }
    p.dt = wavelet.dt;
    if (p.dt <= 0.0) verr("dt must be positive");


    run(&p, &wavelet);


    return EXIT_SUCCESS;
}
