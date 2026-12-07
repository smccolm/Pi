/* Finite Chudnovsky sums. Compile for the 64-bit FLINT 3.6 wheel (build.py).
   The only numeric inputs are the term range and the requested precision. */
typedef long long word;
typedef unsigned long long uword;
typedef word zint;
#define IMPORT __declspec(dllimport)
#define EXPORT __declspec(dllexport)
IMPORT void fmpz_clear(zint *);
IMPORT void fmpz_set_ui(zint *, uword);
IMPORT void fmpz_mul(zint *, const zint *, const zint *);
IMPORT void fmpz_addmul(zint *, const zint *, const zint *);
IMPORT void fmpz_mul_ui(zint *, const zint *, uword);
IMPORT void fmpz_mul_2exp(zint *, const zint *, uword);
IMPORT void fmpz_neg(zint *, const zint *);
IMPORT void fmpz_gcd(zint *, const zint *, const zint *);
IMPORT void fmpz_divexact(zint *, const zint *, const zint *);
IMPORT void flint_parallel_binary_splitting(void *, void (*)(void *,word,word,void *),
    void (*)(void *,void *,void *,void *), uword, void (*)(void *,void *),
    void (*)(void *,void *), void *, word, word, word, int, int);
IMPORT void *_arb_vec_init(word);
IMPORT void _arb_vec_clear(void *, word);
IMPORT void arb_set_fmpz(void *, const zint *);
IMPORT void arb_set_round(void *, const void *, word);
IMPORT void arb_mul_2exp_si(void *, const void *, word);
IMPORT void arb_sqrt_ui(void *, uword, word);
IMPORT void arb_mul_ui(void *, const void *, uword, word);
IMPORT void arb_mul(void *, const void *, const void *, word);
IMPORT void arb_div(void *, const void *, const void *, word);

/* A range represents the ratio P/(Q*2^shift) and its weighted sum
   T/(Q*2^shift). P is signed, Q is odd. */
typedef struct { zint p, q, t; word shift; } segment;
typedef struct { word cancel_width; } config;

static void init(void *data, void *unused) {
    segment *s=data;
    s->p=s->q=s->t=s->shift=0;
}
static void clear(void *data, void *unused) {
    segment *s=data;
    fmpz_clear(&s->p); fmpz_clear(&s->q); fmpz_clear(&s->t);
}
static void merge(segment *left, segment *right, int cancel) {
    if (cancel) {
        zint common=0;
        fmpz_gcd(&common,&left->p,&right->q);
        if (common!=1) {
            fmpz_divexact(&left->p,&left->p,&common);
            fmpz_divexact(&right->q,&right->q,&common);
        }
        fmpz_clear(&common);
    }
    fmpz_mul(&left->t,&left->t,&right->q);
    fmpz_mul_2exp(&left->t,&left->t,right->shift);
    fmpz_addmul(&left->t,&left->p,&right->t);
    fmpz_mul(&left->p,&left->p,&right->p);
    fmpz_mul(&left->q,&left->q,&right->q);
    left->shift+=right->shift;
}
static void split(segment *s, word a, word b, const config *cfg) {
    if (b-a==1) {
        if (a==0) {
            fmpz_set_ui(&s->p,1); fmpz_set_ui(&s->q,1); fmpz_set_ui(&s->t,13591409);
            s->shift=0;
        } else {
            uword k=(uword)a, odd=k;
            word twos=0;
            while (!(odd&1)) { odd>>=1; ++twos; }
            /* P_k = -(6k-5)(2k-1)(6k-1); Q_k = (640320^3/24)*k^3. */
            fmpz_set_ui(&s->p,(6*k-5)*(2*k-1));
            fmpz_mul_ui(&s->p,&s->p,6*k-1);
            fmpz_neg(&s->p,&s->p);
            fmpz_set_ui(&s->q,odd*odd);
            fmpz_mul_ui(&s->q,&s->q,odd);
            fmpz_mul_ui(&s->q,&s->q,333833583375ULL);
            s->shift=15+3*twos;
            fmpz_mul_ui(&s->t,&s->p,13591409+545140134*k);
        }
        return;
    }
    word mid=a+(b-a)/2;
    segment other={0};
    split(s,a,mid,cfg);
    split(&other,mid,b,cfg);
    merge(s,&other,b-a>=4 && b-a<=cfg->cancel_width);
    clear(&other,0);
}
static void basecase(void *out,word a,word b,void *cfg) { split(out,a,b,cfg); }
/* FLINT_PARALLEL_BSPLIT_LEFT_INPLACE guarantees out==left. */
static void join(void *out,void *left,void *right,void *cfg) { merge(out,right,0); }

EXPORT int extend(segment *prefix, word a, word b, word cancel_width) {
    if (a<0 || b<=a || b>100000000 || cancel_width<0) return 0;
    config cfg={cancel_width};
    segment tail={0};
    flint_parallel_binary_splitting(a?&tail:prefix,basecase,join,sizeof(segment),
        init,clear,&cfg,a,b,128,-1,8);
    if (a) { merge(prefix,&tail,0); clear(&tail,0); }
    return 1;
}
EXPORT void make_scale(void *scale, word bits) {
    arb_sqrt_ui(scale,10005,bits);
    arb_mul_ui(scale,scale,426880,bits);
}
EXPORT void finish(const segment *s, void *out, const void *scale, word bits) {
    void *q=_arb_vec_init(1), *t=_arb_vec_init(1);
    arb_set_fmpz(q,&s->q);
    arb_set_round(q,q,bits);
    arb_mul_2exp_si(q,q,s->shift);
    arb_set_fmpz(t,&s->t);
    arb_set_round(t,t,bits);
    arb_div(q,q,t,bits);
    arb_mul(out,q,scale,bits);
    _arb_vec_clear(t,1); _arb_vec_clear(q,1);
}
EXPORT void release(segment *s) { clear(s,0); }
