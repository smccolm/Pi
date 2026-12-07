/* Finite rectangular splitting for Campbell's 13260 series, FLINT 3.6 x64. */
typedef long long word;
typedef unsigned long long uword;
typedef word zint;
typedef void *ball;
#define IMPORT __declspec(dllimport)
#define EXPORT __declspec(dllexport)
IMPORT ball _arb_vec_init(word);
IMPORT void _arb_vec_clear(ball, word);
IMPORT ball _arb_vec_entry_ptr(ball, word);
IMPORT void arb_one(ball);
IMPORT void arb_set(ball,ball);
IMPORT void arb_add(ball,ball,ball,word);
IMPORT void arb_add_ui(ball,ball,uword,word);
IMPORT void arb_mul(ball,ball,ball,word);
IMPORT void arb_mul_ui(ball,ball,uword,word);
IMPORT void arb_mul_fmpz(ball,ball,const zint *,word);
IMPORT void arb_div_ui(ball,ball,uword,word);
IMPORT void arb_div_fmpz(ball,ball,const zint *,word);
IMPORT void arb_pow_ui(ball,ball,uword,word);
IMPORT void arb_dot_fmpz(ball,ball,int,ball,word,const zint *,word,word,word);
IMPORT zint *_fmpz_vec_init(word);
IMPORT void _fmpz_vec_clear(zint *,word);
IMPORT void fmpz_clear(zint *);
IMPORT void fmpz_set_ui(zint *,uword);
IMPORT void fmpz_mul(zint *,const zint *,const zint *);
IMPORT void fmpz_mul_ui(zint *,const zint *,uword);
IMPORT void fmpz_divexact_ui(zint *,const zint *,uword);
IMPORT void fmpz_bin_uiui(zint *,uword,uword);
IMPORT void flint_parallel_do(void (*)(word,void *),void *,word,int,int);
IMPORT void *flint_malloc(uword);
IMPORT void flint_free(void *);

typedef struct {
    word n,bits,width,capacity,groups,lo,hi,balanced;
    ball w, powers, weighted, parts, total;
} problem;

typedef struct { problem *p; ball ratio; word base; } table_job;

static void fill_power(word idx,void *args) {
    table_job *job=args;
    problem *p=job->p;
    word j=idx+1;
    arb_mul(_arb_vec_entry_ptr(p->powers,job->base+j),_arb_vec_entry_ptr(p->powers,job->base),
            _arb_vec_entry_ptr(p->powers,j),p->bits);
}
static void fill_weight(word j,void *args) {
    table_job *job=args;
    problem *p=job->p;
    ball out=_arb_vec_entry_ptr(p->weighted,j);
    arb_add_ui(out,job->ratio,j,p->bits);
    arb_mul(out,out,_arb_vec_entry_ptr(p->powers,j),p->bits);
}

static word local_bits(const problem *p,word k) {
    /* The prefactor at k decays by more than 511 bits per term. */
    return p->bits-510*k+48;
}

static word boundary(const problem *p,word index) {
    word length=p->hi-p->lo;
    if (!p->balanced || index==0 || index==p->groups)
        return p->lo+index*length/p->groups;
    /* Cost is approximately proportional to remaining precision. Reserve
       one term per group, then distribute the rest by its integrated cost. */
    word free_terms=length-p->groups, low=0, high=free_terms;
    word slope=2*local_bits(p,p->lo);
    word work=free_terms*(slope-510*free_terms);
    word target=(work/p->groups)*index+((work%p->groups)*index)/p->groups;
    while (low<high) {
        word mid=low+(high-low)/2;
        if (mid*(slope-510*mid)<target) low=mid+1;
        else high=mid;
    }
    return p->lo+index+low;
}

/* C_k=(6k)!/((3k)! k!^3) and w=z/1728.
   A block uses integer weights d_j = D*C_(i+j)/C_i with d_0=D.
   Dotting the same short integer vector into two shared tables forms
   sum d_j*(a/b+i+j)*w^j without per-term full-precision multiplies. */
static void group_sum(word index, void *data) {
    problem *p=data;
    word first=boundary(p,index),end=boundary(p,index+1);
    word group_end=end;
    ball tail=_arb_vec_entry_ptr(p->parts,index);
    ball u=_arb_vec_init(1),v=_arb_vec_init(1);
    zint *d=_fmpz_vec_init(p->width+1);
    while (end>first) {
        word i=end-first>p->width ? end-p->width : first;
        word len=end-i, bits=local_bits(p,i);
        fmpz_set_ui(d,1);
        for (word k=i+1;k<=end;k++)
            fmpz_mul_ui(d,d,(uword)k*k*k);
        for (word j=1;j<=len;j++) {
            uword k=i+j;
            fmpz_mul_ui(d+j,d+j-1,(6*k-5)*(2*k-1));
            fmpz_mul_ui(d+j,d+j,24*(6*k-1));
            fmpz_divexact_ui(d+j,d+j,k*k*k);
        }
        arb_dot_fmpz(v,0,0,p->weighted,1,d,1,len,bits);
        if (i) {
            arb_dot_fmpz(u,0,0,p->powers,1,d,1,len,bits);
            arb_mul_ui(u,u,i,bits);
            arb_add(v,v,u,bits);
        }
        if (end!=group_end) {
            arb_mul(tail,tail,_arb_vec_entry_ptr(p->powers,len),bits);
            arb_mul_fmpz(tail,tail,d+len,bits);
            arb_add(v,v,tail,bits);
        }
        arb_div_fmpz(tail,v,d,bits);
        end=i;
    }
    if (first) {
        zint c=0,tmp=0;
        fmpz_bin_uiui(&c,6*first,3*first);
        fmpz_bin_uiui(&tmp,3*first,first);
        fmpz_mul(&c,&c,&tmp);
        fmpz_bin_uiui(&tmp,2*first,first);
        fmpz_mul(&c,&c,&tmp);
        word bits=local_bits(p,first);
        arb_pow_ui(u,p->w,first,bits);
        arb_mul_fmpz(u,u,&c,bits);
        arb_mul(tail,tail,u,bits);
        fmpz_clear(&tmp); fmpz_clear(&c);
    }
    _fmpz_vec_clear(d,p->width+1);
    _arb_vec_clear(v,1); _arb_vec_clear(u,1);
}

EXPORT problem *campbell_init(ball ratio,ball z,word n,word bits,word width,word groups,word balanced) {
    /* k^3 must fit an unsigned 64-bit word. */
    if(n<1 || n>2000000 || width<1 || width>4096 || groups<1 || groups>4096 ||
       bits<511*n) return 0;
    if(width>n) width=n;
    if(groups>n) groups=n;
    problem *p=flint_malloc(sizeof(problem));
    p->n=n; p->bits=bits; p->width=width; p->capacity=groups; p->lo=0; p->hi=0; p->balanced=balanced;
    p->w=_arb_vec_init(1); p->powers=_arb_vec_init(width+1);
    p->weighted=_arb_vec_init(width); p->parts=_arb_vec_init(groups);
    p->total=_arb_vec_init(1);
    arb_div_ui(p->w,z,1728,bits);
    arb_one(p->powers);
    arb_set(_arb_vec_entry_ptr(p->powers,1),p->w);
    table_job job={p,ratio,0};
    for (word base=2;base<=width;base*=2) {
        ball half=_arb_vec_entry_ptr(p->powers,base/2);
        arb_mul(_arb_vec_entry_ptr(p->powers,base),half,half,bits);
        word count=width-base<base-1 ? width-base : base-1;
        job.base=base;
        if (count) flint_parallel_do(fill_power,&job,count,-1,1);
    }
    flint_parallel_do(fill_weight,&job,width,-1,1);
    return p;
}

EXPORT int campbell_extend(problem *p, word end, ball out) {
    if(end<=p->hi || end>p->n) return 0;
    p->lo=p->hi;
    p->hi=end;
    p->groups=end-p->lo<p->capacity ? end-p->lo : p->capacity;
    flint_parallel_do(group_sum,p,p->groups,-1,4);
    for(word j=0;j<p->groups;j++) arb_add(p->total,p->total,_arb_vec_entry_ptr(p->parts,j),p->bits);
    arb_set(out,p->total);
    return 1;
}

EXPORT void campbell_clear(problem *p) {
    _arb_vec_clear(p->parts,p->capacity);_arb_vec_clear(p->weighted,p->width);
    _arb_vec_clear(p->powers,p->width+1);_arb_vec_clear(p->w,1);
    _arb_vec_clear(p->total,1);
    flint_free(p);
}
