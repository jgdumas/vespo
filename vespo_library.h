// ==========================================================================
// VESPo: Verified Evaluation of Secret Polynomials
// Reference: [ PETS 2023: 23rd Privacy Enhancing Technologies Symposium
//              J-G. Dumas, A. Maignan, C. Pernet, D. S. Roche
//              https://arxiv.org/abs/2110.02022 ]
// Authors: J-G Dumas
// Time-stamp: <04 Oct 23 09:55:00 Jean-Guillaume.Dumas@imag.fr>
// ==========================================================================

/****************************************************************
 * VESPO Library definitions
 ****************************************************************/

#ifndef _VESPO_LIBRARY_H_
#define _VESPO_LIBRARY_H_

#include <time.h>
#include <ctime>
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <numeric>
#include <omp.h>

#include <gmp.h>

#ifdef __cplusplus
extern "C" {
#endif
#include "relic/relic.h"
#include "relic/relic_conf.h"
#ifdef __cplusplus
}
#endif

/****************************************************************
 * Debugging/bencmarking flags
 ****************************************************************/
#ifdef DEBUG
# ifndef VESPO_CHECKERS
    // Automatic verification of subroutines
#  define VESPO_CHECKERS
# endif
# ifndef VESPO_SUB_TIMINGS
    // Detailed timings
#  define VESPO_SUB_TIMINGS
# endif
#endif

#ifdef VESPO_SUB_TIMINGS
# ifndef VESPO_TIMINGS
    // Overall timings
#  define VESPO_TIMINGS
# endif
#endif

#ifndef VESPO_RELIC_LIMIT_MAX_ALLOC
    // With ALLOC=AUTO RELIC can't allocate too much
#define VESPO_RELIC_LIMIT_MAX_ALLOC 8192
#endif


#include <cassert>
#include <vector>
#include <algorithm>
#include <iostream>

/****************************************************************
 * Median deviation and chronograph
 ****************************************************************/
namespace Vespo {

#ifndef CLOCKTYPE
#  ifdef CLOCK_PROCESS_CPUTIME_ID
    /*  cpu time in the current process */
#    define CLOCKTYPE  CLOCK_PROCESS_CPUTIME_ID
    /* real time in the current process */
// #    define CLOCKTYPE  CLOCK_REALTIME
#  else
    /* this one should be appropriate to
               avoid errors on multiprocessors systems */
#    define CLOCKTYPE  CLOCK_MONOTONIC
#  endif
#endif


#define VESPO_NANO_FACTOR 1.0e9

struct Chrono {
    struct timespec begin_time,end_time;
    void start() { clock_gettime(CLOCKTYPE, &begin_time); }
    double stop() {
        clock_gettime(CLOCKTYPE, &end_time);
        double ttime(difftime(end_time.tv_sec, begin_time.tv_sec));
        return ttime += ((double) (end_time.tv_nsec - begin_time.tv_nsec) )/ VESPO_NANO_FACTOR;
    }
};

// Returns maximal deviation in percent (v is supposed sorted)
template<typename Vect> double mediandeviation(const Vect& v);

inline size_t ulog2(const size_t a) {
    size_t r(0u),v(a);
    while (v >>= 1u) ++r;
    return r;
}

/****************************************************************
 * RELIC bn_t utilities
 ****************************************************************/

std::ostream& operator<<(std::ostream& out, const bn_t& numb);


// Init and set RELIC bignum
void vespo_init_set(bn_t& a, const bn_t b);
void vespo_init_set_ui(bn_t& a, const dig_t b);

// Set a to a + b * c.
void bn_axpyin(bn_t& a, const bn_t b, const bn_t c);
// (a * b) % m.
void bn_mulmod(bn_t r, const bn_t a, const bn_t b, const bn_t m);
void bn_mulmodin(bn_t r, const bn_t b, const bn_t m);
void bn_sqrmod(bn_t r, const bn_t a, const bn_t m);
void bn_sqrmodin(bn_t r, const bn_t m);


//=====================================================================
// VeSPo data structures
//       Polynomial types
//=====================================================================
template<typename Element> void freeer(Element& e);
template<typename Element> void newer(Element& e);

template<typename Element> std::ostream& printer(std::ostream& out, const Element& e);

template<typename Element> class Polynomial;
template<typename Element> std::ostream& operator<<(std::ostream& out,
                                                    const Polynomial<Element>& P);

template<typename Element> class Polynomial {
    Polynomial() = delete;
    Polynomial(const Polynomial<Element>&) = delete;
protected:
    const bn_t & mod;
    int64_t d;
    Element * data;
public:
    Polynomial(Polynomial<Element>&&) = default;
    Polynomial(const int64_t degree, const bn_t& modulus);
    ~Polynomial();

    const bn_t& modulus() const { return this->mod; }
    const int64_t& degree() const { return this->d; }

    const Element& operator[](size_t i) const ;
    Element& operator[](size_t i);

    friend std::ostream& operator<< <Element>(std::ostream& out,
                                              const Polynomial<Element>& P);
    void random();

    void eval(Element&, const Element&) const;
};


//=====================================================================
// VeSPo data structures
//       2 x 2 linear algebra
//=====================================================================

struct vector {
    bn_t first, second;
    void init();
    vector();
    ~vector();
    vector(const bn_t& f, const bn_t& s);
    vector(const vector& v) ;

    void randomize(const bn_t mod);
    void modin(const bn_t& r) ;
    void copy(const vector& v) ;
    void addin(const vector& v);
    bool areEqual(const vector& v) const ;
};

struct matrix {
    bn_t a, b, c, d;
    void init() ;
    ~matrix();
    matrix();
    matrix(const bn_t& Aa, const bn_t& Ab, const bn_t& Ac, const bn_t& Ad);
    matrix(const matrix& A);
    void randomize(const bn_t& mod);
    void mulin(const bn_t& r);
    void modin(const bn_t& r);
    void copy(const matrix& A);
};

//=====================================================================
// VeSPo: linear algebra routines
//=====================================================================

    // (t0 + t1 X)^2 mod p0 + p1 X + X^2
    // --> t0^2 + 2t0t1 X + t1^2 ( -p0 -p1 X)
    // --> (t0^2 -p0t1^2) + (2t0t1 -p1t1^2) X
void sqr_modcharp(bn_t& s0, bn_t& s1,
                  const bn_t& p0, const bn_t& p1,
                  const bn_t& t0, const bn_t& t1,
                  const bn_t& mod);


    // (s0 + s1 X) X mod p0 + p1 X + X^2
    // --> s0 X + s1 (-p0 -p1 X)
    // --> (-p0 s1) + (s0 - s1p1) X
void mulinx_modcharp(bn_t& s0, bn_t& s1,
                     const bn_t& p0, const bn_t& p1,
                     const bn_t& mod);

    // Computes s0+s1Z=Z^d modulo P(X)=p0+p1Z+Z^2
void TMMP(bn_t& s0, bn_t& s1,
          const bn_t& p0, const bn_t& p1,
          const int64_t d, const bn_t& mod);

    // Determinant of <<a|b>,<c|d>>
void moddet(bn_t& det,
            const bn_t& a, const bn_t& b, const bn_t& c, const bn_t& d,
            const bn_t& mod);

void moddet(bn_t& det, const matrix& m, const bn_t& mod) {
    return moddet(det,m.a,m.b,m.c,m.d,mod);
}


    // Characteristic polynomial of <<a|b>,<c|d>>
    // (ad-bc) - (a+d) X + X^2
void modcharpoly(bn_t& p0, bn_t& p1,
                 const bn_t& a, const bn_t& b, const bn_t& c, const bn_t& d,
                 const bn_t& mod);

    // <u0,u1> <-- <<a|b>,<c|d>> . <v0,v1>
void matvectmod(bn_t& u0, bn_t& u1,
                const bn_t& a, const bn_t& b, const bn_t& c, const bn_t& d,
                const bn_t& v0, const bn_t& v1,
                const bn_t& mod);

void matvectmod(vector& u, const matrix& m, const vector& v, const bn_t& mod) {
    matvectmod(u.first, u.second, m.a, m.b, m.c, m.d, v.first, v.second, mod);
}


    // Projected matrix geometric sum
    // u <-- sum_{i=0}^k M^i . v
void PMGS(vector& u, const matrix& M,
          const uint64_t k,
          const vector& v, const bn_t& mod);

    // Projected matrix geometric sum
    // c <-- sum_{i=0}^k (rA)^i . b
void mat_geometric_sum(vector& c,
                       const bn_t& r, const matrix& A, const uint64_t k,
                       const vector& b,
                       const bn_t& mod);


/****************************************************************
 * RELIC Paillier linear homomorphic encryption utilities
 ****************************************************************/
typedef struct {
    shpe_t rlc;
    bn_t nsq;	// n^2
} paillier_pubkey_t;

#define paillier_prvkey_t shpe_t

#define paillier_newprvkey(a) { shpe_null(a); shpe_new(a); }
#define paillier_newpubkey(a) { bn_null((a).nsq); bn_new((a).nsq); shpe_null((a).rlc); shpe_new((a).rlc); }

#define paillier_freeprvkey(a) { shpe_free(a); }
#define paillier_freepubkey(a) { shpe_free((a).rlc); bn_free((a).nsq); }
#define paillier_sizepubkey(a) ((bn_size_bin((a).rlc->crt->n)+bn_size_bin((a).nsq))<<3)
#define paillier_sizeprvkey(a) ((bn_size_bin((a)->crt->p)+bn_size_bin((a)->crt->q)+bn_size_bin((a)->crt->dp)+bn_size_bin((a)->crt->dq)+bn_size_bin((a)->crt->qi))<<3)

struct paillier_plaintext_t {
    bn_t m;
    paillier_plaintext_t() { bn_null(m); bn_new(m); }
    paillier_plaintext_t(bn_t r) : paillier_plaintext_t() { bn_copy(m,r); }
    ~paillier_plaintext_t() { bn_free(m); }
};

struct paillier_ciphertext_t {
    bn_t c;
    paillier_ciphertext_t() { bn_null(c); bn_new(c);}
    paillier_ciphertext_t(bn_t r) : paillier_ciphertext_t() { bn_copy(c,r); }
    ~paillier_ciphertext_t() { bn_free(c); }
};

    // a*b mod kpub.nsq
int paillier_mul(paillier_ciphertext_t& res,
                 const paillier_ciphertext_t& a,
                 const paillier_ciphertext_t& b,
                 const paillier_pubkey_t& kpub);

    //=====================================================================
    // Default sliding window table level (Total: 2^lvl * bits(mod) storage)
#ifndef VESPO_PWRTABLVL
#  define VESPO_PWRTABLVL 5
#endif

   // Precompute tables of base^{\prod 2^i}
std::vector<Polynomial<bn_t>> bn_mxp_pwrtables(const bn_t base, const bn_t& mod,
                                               const size_t
                                               levelWG=VESPO_PWRTABLVL);

   // r <-- m^e mod n, using tables of precomputations of m^{\prod 2^i}
void bn_mxp_prepwr(bn_t r, const bn_t m, const bn_t e, const bn_t n,
                   const std::vector<Polynomial<bn_t>>& W,
                   const size_t lvl);
void bn_mxp_prepwr(bn_t r, const bn_t m, const bn_t e, const bn_t n,
                   const std::vector<Polynomial<bn_t>>& W) {
    return bn_mxp_prepwr(r,m,e,n,W,ulog2(W.size()));
}

    // c <-- Enc(mes), using precomputed rnd
void cp_shpe_enc_prvpre(bn_t c, const bn_t mes, const bn_t rnd,
                        const bn_t nsq, const shpe_t prv);

    // c <-- Enc(mes), using precomputed tables
void cp_shpe_enc_prvtab(bn_t c, const bn_t mes, const bn_t nsq, const shpe_t prv,
                        const std::vector<Polynomial<bn_t>>& W, const
                        size_t lvl);
void cp_shpe_enc_prvtab(bn_t c, const bn_t mes, const bn_t nsq, const shpe_t prv,
                        const std::vector<Polynomial<bn_t>>& W) {
    return cp_shpe_enc_prvtab(c,mes,nsq,prv,W,ulog2(W.size()));
}



/****************************************************************
 * Paillier generation
 ****************************************************************/
//=====================================================================
// WARNING WARNING WARNING WARNING WARNING WARNING WARNING WARNING
// if VESPO_NOTSECURE is defined, Paillier masks are reused.
// Reusing the same randomness for several Paillier encryption.
//  This is for accelerating setup, but it is NOT SECURE,
//  however does not change the client nor server execution time
//  should be used only for benchmarking the audit part of the protocol
//=====================================================================
// #define VESPO_NOTSECURE 100

#define PAILLIER_DECIPHER(res,pub,prv,cip) cp_shpe_dec((res).m,(cip).c,prv)

    // Paillier enc, with precomputed random r (should be gn^$)
#define PAILLIER_PRECIPHER(res,mes,rnd,pub,prv)	\
    cp_shpe_enc_prvpre((res).c,mes,rnd,pub.nsq,prv)

#ifndef VESPO_NOTSECURE
#  define PAILLIER_PRECOMPU(pub,prv,psize)                      \
    auto MXPTBLS(bn_mxp_pwrtables(prv->gn, pub.nsq));

#  define PAILLIER_ENCIPHER(res,mes,pub,prv,ii)	{			\
    bn_t pre_rexp,pre_rmask; bn_new(pre_rexp); bn_new(pre_rmask);	\
    bn_rand_mod(pre_rexp, prv->a);					\
    bn_mxp_prepwr(pre_rmask, prv->gn, pre_rexp, pub.nsq, MXPTBLS);	\
    PAILLIER_PRECIPHER(res,mes,pre_rmask,pub,prv);			\
    }

#else
void random_precompute(Polynomial<bn_t>& reusedrands,
                       const paillier_pubkey_t& pub,
                       const paillier_prvkey_t& prv,
                       const int64_t psize);

#  define PAILLIER_PRECOMPU(pub,prv,psize)					\
    const size_t paillierands(std::min((int64_t)VESPO_NOTSECURE,psize));	\
    Polynomial<bn_t> reusedrands(paillierands-1,pub.nsq);			\
    random_precompute(reusedrands,pub,prv,psize);

// Compute directly (1+ mes * N) mod N^2
// Instead of (1+N)^m mod N^2  (would be: bn_mxp(res.c, g, mes, pub->nsq);)
// Therefore almost no exponentiations at setup
#  define PAILLIER_ENCIPHER(res,mes,pub,prv,ii)					\
    PAILLIER_PRECIPHER(res,mes,reusedrands[ii % VESPO_NOTSECURE],pub,prv);

#endif
//=====================================================================

//=====================================================================
// VeSPo data structures
//       Client/Server
//=====================================================================

struct client_t {
    g1_t g1;                // Pairing: g1 x g2 --> e_T
    g2_t g2;                //     g1, g2, res. left and right group
    gt_t e_T;               //     e_T destination group

    int64_t d;              // Polynomial degree
    paillier_pubkey_t pub;  // Paillier keys
    paillier_prvkey_t prv;  //     public/private
    bn_t s;                 // Secret point
    gt_t K1_bT, K2_bT;      // Public keys
    vector valpha, vbeta;   // Secret 2x1 vectors for DLM assumption
    matrix msigma;          // Secret 2x2 matrix for geo. sum verif.

    client_t(const int64_t degree);

    ~client_t();

    uint64_t private_size(uint64_t elements_size) const ;
    uint64_t privpub_size(uint64_t elements_size) const ;

    void keygen(uint64_t pailliersize);
};

struct server_t {
    paillier_pubkey_t pub;          // Paillier public key
        // Enciphered Polynomial, cut into 'blocks' chunks
        //     last ones of size [ (degree+1)/Blocks ]
        //     first ones of that size + 1
        //     so that sum of sizes is 'degree+1'
        //     W is the vector of these blocks
    std::vector<Polynomial<paillier_ciphertext_t>> W;
    int64_t bigblocks;              // number of first blocks
    Polynomial<g2_t> H1_b, H2_b;    // Same degree checkpointing polynomials
    Polynomial<g1_t> S;             // Same degree verification polynomial
    server_t(const int64_t degree, const int64_t blocks, const bn_t& modulus);
    ~server_t() {}
};


    // Cut W into 'blocks' chunks
    // last ones of size [ (degree+1)/Blocks ]
    // first ones of that size + 1
    // so that sum of sizes is 'degree+1'
int64_t setup_block_chunks(
    std::vector<Polynomial<paillier_ciphertext_t>>& W,
    const int64_t degree, const int64_t blocks, const bn_t& modulus);

//=====================================================================
// VeSPo: checkers, only for debugging
//=====================================================================

#ifdef VESPO_CHECKERS
void check_dp(g1_t& dp, const Polynomial<g1_t>& gS, const Polynomial<bn_t>& P);

bool check_orders(const client_t& client, const bn_t& pairing_r);

bool check_pubkey(const client_t& client, const server_t& server,
                  const Polynomial<bn_t>& P_b,
                  const bn_t& eval, const g2_t& K_b);

bool check_g2_omxp(const g2_t& T, const Polynomial<g2_t>& S,
                   const bn_t& r, const int64_t deg, const bn_t& mod) ;

bool check_g1_hmxp(const Polynomial<g1_t>& T, const Polynomial<g1_t>& S,
                   const bn_t& r, const int64_t from, const int64_t length,
                   const bn_t& mod);

void check_g1_msl(g1_t& r, const g1_t* P, const bn_t* K, int N);

void check_g2_mul_sim_lot(g2_t& RES, const g2_t* P, const bn_t* K, int N);

bool check_ciph_horner(gt_t sxi_b, const int64_t deg, const server_t& server,
                       const Polynomial<g1_t>& H_b, const bn_t& rmod);
#endif

//=====================================================================
// VeSPo: bidimensional masking of the polynomial
//=====================================================================

    // <P1,P2> <-- sum X^i ( p_i valpha + msigma^i vbeta)
void vhide_poly(Polynomial<bn_t> & P1, Polynomial<bn_t>& P2,
                const vector & valpha, const vector& vbeta,
                const matrix& msigma, const Polynomial<bn_t> & P);

//=====================================================================
// VeSPo: Paillier encryption of the polynomial
//=====================================================================

    // Computes 1, r1, ..., r1^bigsdegree,
    // r1^bigsdegree r2, ..., r1^bigsdegree r2^(totaldegree-bigsdegree)
void geo_progression(Polynomial<bn_t>& pows_r,
                     const int64_t bigsdegree, const bn_t& r1,
                     const int64_t totaldegree, const bn_t& r2,
                     const bn_t& mod, double& time_r);

    // Paillier homomorphic dot-product
void paillier_hom_dp(paillier_ciphertext_t& eval,
                     const paillier_pubkey_t& kpub,
                     const Polynomial<paillier_ciphertext_t>& Wi,
                     const Polynomial<bn_t>& pows_r,
                     const int64_t degree);

    // W <-- E(P), and W is cut into chunks
void encrypt_poly(std::vector<Polynomial<paillier_ciphertext_t>>& W,
                  const Polynomial<bn_t>& P,
                  const paillier_pubkey_t& pub, const paillier_prvkey_t& prv);


//=====================================================================
// VeSPo: in the exponents
//=====================================================================

    // hi[i] <-- g2^{p_(i+1)}
Polynomial<g2_t>& powered_poly_gen2(Polynomial<g2_t>& H,
                                    const Polynomial<bn_t>& P);

    // S[i] <-- g1^{s^i}
Polynomial<g1_t>& power_progression_gen(Polynomial<g1_t>& S, const bn_t& s,
                                        const int64_t d, const bn_t& mod);


//========================================================
// VeSPo: Server homomorphic audit operations
//========================================================

    // Parallel simultaneous cipher/clear multiplication
    // Multiplies simultaneously elements from G_1.
    // Computes RES = \Sum_i=0..n k_iP_i.
void g1_mul_sim_lot_par(g1_t& RES, const g1_t* P, const bn_t* K, int N,
                        const bn_t& mod, const int nbtasks);

    // Sequential Server xi computation
    //   first step : Horner-like prefix computations of S_j^{x_k}
void g1_horner_mxp_seq(Polynomial<g1_t>& U, const Polynomial<g1_t>& S,
                       const bn_t& r, const int64_t from, const int64_t length);

    // Parallel Server xi computation
    //   first step : Horner-like prefix computations of S_j^{x_k}
void g1_horner_mxp_iter(Polynomial<g1_t>& U, const Polynomial<g1_t>& S,
                        const bn_t& r, const int64_t from, const int64_t length,
                        const Polynomial<bn_t>& revpow, const int64_t step,
                        const bn_t& mod, const int64_t nbtasks);

    // Simultaneous pairing computation (and final accumulation)
void pairing_sim(gt_t& xi_b, const g1_t* H, const g2_t* T, const int64_t deg);

    // Server xi computation
    //   second step: applying the pairing maps as a dotproduct
void pairing_double(gt_t& xi_b, const int64_t length,
                    const int64_t nbblocks, const bn_t& mod,
                    const Polynomial<g1_t>& H, const Polynomial<g2_t>& Ti);


//========================================================
// VeSPo: Initialization protocol
//        For a polynomial, sets Client keys & Server data
//========================================================
void setup(client_t& client, server_t& server,
           uint64_t pailliersize,
           const Polynomial<bn_t>& P, double& t_horner);

//========================================================
// VeSPo: Polynomial coefficient Update protocol
//        Updates client/server states with modification:
//        P_index <--- P_index + delta
//========================================================
bool update(client_t& client, server_t& server,
            Polynomial<bn_t>& P, const bn_t& delta, const size_t index,
            double& time_u);

//========================================================
// VeSPo: Polynomial Audit protocol
//        Server: evaluates the (encryped polynomial)
//                provides a proof of correctness
//        Client: verifies the proof
//                deciphers the evaluation
//========================================================
bool eval(paillier_plaintext_t& z, const client_t& client,
          const server_t& server,
          const bn_t& r, const int64_t nb_tasks,
          double& time_c, double& time_s
#ifdef VESPO_TIMINGS
          , double& time_e, double& time_p,
          double& time_ce, double& time_cg, double& time_cp
#endif
          );

}
#endif
