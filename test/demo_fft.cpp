//
// Created by JasonChen on 2023/11/1.
//

#include <demo_fft.h>

void test_fft(){
    printf("*************fft************************\r\n");
    int N = 8;
    fftw_complex *out = NULL, *in = NULL ,*in2;
    fftw_plan p,p1;
    in = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * N);
    out = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * N);
    in2 = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * N);

    printf("original signal: ");
    for(int i = 0;i<N;i++)
    {
        in[i][0] = 2*i - 1;
        in[i][1] = 0;
        printf("%f ",in[i][0]);
    }

    p = fftw_plan_dft_1d(N, in, out, FFTW_FORWARD,FFTW_ESTIMATE);
    fftw_execute(p);

    printf("\nbefore fourier: ");
    for(int i =0;i<N;i++)
    {
        printf("%.2f +j %.3f ",out[i][0],out[i][1]);

    }

    p1 = fftw_plan_dft_1d(N,out,in2,FFTW_BACKWARD,FFTW_ESTIMATE);
    fftw_execute(p1);
    printf("\nbefore ifourier: ");
    for(int i = 0;i<N;i++)
    {
        in2[i][0] = in2[i][0] / N ;
        printf("%.2f ",in2[i][0]);
    }
    printf("\n");

    fftw_destroy_plan(p);
    fftw_free(in);
    fftw_free(out);
    fftw_free(in2);
}