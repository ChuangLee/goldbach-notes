#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

enum { X = 100000000, M = X/2, BLOCK = 65536, K = 26 };
static uint8_t odd_prime[M]; /* slot j represents 2j+1 */
static uint16_t counts[K+1][BLOCK];
static double weighted[BLOCK];
struct Power { int value, exponent; };
static struct Power powers[2000];

int main(void) {
    uint16_t endian = 1;
    if (*(uint8_t *)&endian != 1 || sizeof(double) != 8) return 1;
    for (int j=1; j<M; ++j) odd_prime[j]=1;
    for (int p=3; p*p<X; p+=2)
        if (odd_prime[p/2])
            for (int j=p*p/2; j<M; j+=p) odd_prime[j]=0;

    int used=0, bases=0;
    for (int q=2; q*q<=X-2; ++q) {
        if (q!=2 && (!(q%2) || !odd_prime[q/2])) continue;
        ++bases;
        int64_t v=(int64_t)q*q;
        for (int k=2; v<=X-2; ++k, v*=q) {
            if (used>=2000 || k>K) return 1;
            powers[used++]=(struct Power){(int)v,k};
        }
    }
    FILE *sq=fopen("T.u16","wb"), *all=fopen("Tprime.f64","wb");
    if (!sq || !all) return 1;
    for (int lo=0; lo<=M; lo+=BLOCK) {
        int hi=lo+BLOCK;
        if (hi>M+1) hi=M+1;
        int len=hi-lo;
        for (int k=2; k<=K; ++k)
            for (int j=0; j<len; ++j) counts[k][j]=0;
        for (int d=0; d<used; ++d) {
            int v=powers[d].value;
            uint16_t *row=counts[powers[d].exponent];
            if (v%2==0) { /* p=2 is the only even complement */
                int i=v/2+1;
                if (lo<=i && i<hi) ++row[i-lo];
            } else {
                int shift=(v+1)/2; /* (2i-v-1)/2 */
                int first=lo>shift ? lo : shift;
                for (int i=first; i<hi; ++i) row[i-lo]+=odd_prime[i-shift];
            }
        }
        for (int j=0; j<len; ++j) weighted[j]=0;
        for (int k=2; k<=K; ++k)
            for (int j=0; j<len; ++j) weighted[j]+=(double)counts[k][j]/k;
        if (fwrite(counts[2],sizeof(uint16_t),len,sq)!=(size_t)len ||
            fwrite(weighted,sizeof(double),len,all)!=(size_t)len) return 1;
    }
    if (fclose(sq) || fclose(all)) return 1;
    printf("%d prime bases, %d prime powers\n",bases,used);
    return 0;
}
