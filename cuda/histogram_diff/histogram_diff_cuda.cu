/*
 * =========================================================================================
 * TINH HINH 3.2 (DO AN - MUC 3.1.3):
 * HIEU BIEU DO TRONG SO BIT 2 CHIEU GIUA GASTON-S (STCPM L1) VA GASTON (TCPM L2):
 *       H_diff(w_in, w_out) = H_{L1 (Gaston-S / STCPM)} - H_{L2 (Gaston / TCPM)}
 *
 * Thu muc: D:/STCPM/Trien_Khai/cuda/histogram_diff/histogram_diff_cuda.cu
 *
 * 1. BO TRON DOI CHIEU L2 — GASTON (TCPM goc):
 *      R_gaston = (u=23, r=1, s=18, t={25, 32, 52, 60, 63})
 *      E = (P ^ (P <<< 1)) ^ (Q ^ (Q <<< 18))
 *      B_i = A_i ^ (E <<< 23)   voi moi i = 0..4
 *
 * 2. LUA CHON BO THAM SO L1 — GASTON-S (STCPM) DE SO SANH VOI GASTON:
 *      - option = 1 : Bo 1 (Lop moi n8 = 137)   : (47, 1,  4, 1,  4, 10, 15, 41) vs Gaston
 *      - option = 2 : Bo 2 (Lop moi n8 = 138)   : (53, 1, 14, 1,  3,  9, 28, 43) vs Gaston
 *      - option = 3 : Bo 3 (Gaston-S, n8 = 140) : (26, 1, 36, 6, 10, 27, 41, 50) vs Gaston [Mac dinh]
 *      - option = 0 : Chay CA 3 BO (Bo 1, Bo 2, Bo 3) lan luot so sanh voi Gaston
 *
 * QUY UOC DAU TRONG HINH 3.2 (L1 - L2):
 *   - Gia tri AM  (-) : L1 (Gaston-S / STCPM) IT trang thai yeu hon Gaston (TOT HON)
 *   - Gia tri DUONG(+): L1 NHIEU trang thai yeu hon Gaston (KEM HON)
 *   - Dau '.'         : Hai ben bang nhau (hieu = 0)
 *
 * KIEN TRUC:
 *   - Ho tro ca Google Colab (1 GPU T4/L4/A100) lan server thue GPU nhieu card (1x..16x).
 *   - Phan ra Depth-3 (w_in >= 6) + Streaming Batching (khong bao gio tran/mat task).
 *   - Kernel template<bool IS_TCPM> bien dich tach rieng 2 duong cho L1 (STCPM) va L2 (TCPM)
 *     -> 0 chi phi re nhanh trong vong lap DFS khong de quy.
 *   - Kiem tra loi CUDA_CHECK, canh bao tran buffer, Dual Logging (man hinh + .log).
 *
 * CACH CHAY:
 *   ./histogram_diff_cuda [w_start] [w_end] [gaston_s_option] [max_wo]
 *     - w_start         : w_in bat dau (1..10, mac dinh 1)
 *     - w_end           : w_in ket thuc (1..10, mac dinh 6)
 *     - gaston_s_option : 3 = Gaston-S chuan (mac dinh) | 1 = Bo 1 | 2 = Bo 2 | 0 = Ca 3 bo
 *     - max_wo          : nguong w_out toi da (6..32, mac dinh 23)
 * =========================================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <stdarg.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <cuda_runtime.h>

#define N 64
#define M 5
#define MAX_WI 10
#define MAX_WO_LIMIT 32
#define MAX_GPUS 16
#define NUM_MODELS 4  /* 0=Bo1(STCPM), 1=Bo2(STCPM), 2=Bo3(Gaston-S STCPM), 3=Gaston(TCPM) */
#define IDX_GASTON 3

/* Kich thuoc lo (batch) cho moi GPU: 1M tasks ~ 64 MB VRAM, tu dong xa nhieu lo */
#ifndef BATCH_TASKS_PER_GPU
#define BATCH_TASKS_PER_GPU 1000000
#endif

#ifndef MAX_DEVICE_RESULTS
#define MAX_DEVICE_RESULTS  2000000
#endif

#define HASH_SIZE (1 << 21)
#define POOL_SIZE 2000000

/* Cau hinh mac dinh (co the sua truc tiep tai day hoac truyen qua dong lenh) */
static const int DEFAULT_W_START = 1;
static const int DEFAULT_W_END   = 6;  /* T4: <=6 (~30s cho 1 cap) | A100: <=7 (~3 phut) */
static const int DEFAULT_OPTION  = 3;  /* 3=Gaston-S vs Gaston | 1=Bo1 vs Gaston | 2=Bo2 vs Gaston | 0=Ca 3 vs Gaston */
static const int DEFAULT_MAX_WO  = 23; /* Nguong cot dau ra mac dinh */

/* Macro kiem tra ma loi CUDA cho moi lenh goi API */
#define CUDA_CHECK(call)                                                                 \
    do {                                                                                 \
        cudaError_t err__ = (call);                                                      \
        if (err__ != cudaSuccess) {                                                      \
            fprintf(stderr, "[LOI CUDA] %s:%d: %s (%d)\n",                               \
                    __FILE__, __LINE__, cudaGetErrorString(err__), (int)err__);          \
            exit(1);                                                                     \
        }                                                                                \
    } while (0)

/* Cau truc mo ta bo tron (STCPM hoac TCPM) */
typedef struct {
    const char *short_name;
    const char *full_name;
    int is_tcpm;   /* 0 = STCPM (Gaston-S), 1 = TCPM (Gaston goc) */
    int u;
    int r;
    int s;
    int t[M];
} MixerModel;

static const MixerModel MODELS[NUM_MODELS] = {
    {"Bo 1 (STCPM n8=137)",  "Bo 1 - STCPM moi (n8 = 137)",        0, 47, 1,  4, { 1,  4, 10, 15, 41}},
    {"Bo 2 (STCPM n8=138)",  "Bo 2 - STCPM moi (n8 = 138)",        0, 53, 1, 14, { 1,  3,  9, 28, 43}},
    {"Bo 3 (Gaston-S)",      "Bo 3 - Gaston-S (STCPM n8 = 140)",   0, 26, 1, 36, { 6, 10, 27, 41, 50}},
    {"Gaston (TCPM goc)",    "Gaston (bo tron TCPM goc)",          1, 23, 1, 18, {25, 32, 52, 60, 63}},
};

/* ============================================================
 * Bo nho Constant Memory tren GPU & ham noi tuyen phan cung
 * ============================================================ */
__constant__ int d_u;
__constant__ int d_r;
__constant__ int d_s;
__constant__ int d_t[M];
__constant__ uint64_t d_lut_deltaP[32][64];
__constant__ uint64_t d_lut_deltaQ[32][64];

__device__ __forceinline__ int device_popcount64(uint64_t x) {
    return __popcll(x);
}

__device__ __forceinline__ uint64_t device_rotl64(uint64_t x, int shift) {
    int k = shift & 63;
    return (k == 0) ? x : ((x << k) | (x >> (64 - k)));
}

/* ============================================================
 * Cau truc trang thai 5x64 bit & chuan hoa dich vong ngang
 * ============================================================ */
typedef struct {
    uint64_t row[M];
} State;

typedef struct {
    State state;
    int w_out;
} ResultItem;

typedef struct {
    int c_last;
    int rem;
    uint64_t P;
    uint64_t Q;
    uint64_t rows[M];
} GpuTask;

typedef struct {
    int left;
    int c;
    int pat;
    int undo_c;
    int undo_pat;
    uint64_t P;
    uint64_t Q;
} DfsFrame;

__device__ __forceinline__ int device_state_cmp(const State *a, const State *b) {
    for (int i = 0; i < M; i++) {
        if (a->row[i] < b->row[i]) return -1;
        if (a->row[i] > b->row[i]) return  1;
    }
    return 0;
}

__device__ State device_canonical_state(State s) {
    State best = s;
    for (int sh = 1; sh < N; sh++) {
        State cur;
        for (int i = 0; i < M; i++) {
            cur.row[i] = device_rotl64(s.row[i], sh);
        }
        if (device_state_cmp(&cur, &best) < 0) {
            best = cur;
        }
    }
    return best;
}

/* Danh gia trang thai la cho STCPM (IS_TCPM=false) hoac Gaston TCPM (IS_TCPM=true) */
template <bool IS_TCPM>
__device__ __forceinline__ void device_eval_leaf(
    int tgt, int max_wo,
    uint64_t P, uint64_t Q, const uint64_t rows[M],
    ResultItem *results, int *res_count)
{
    uint64_t E = P ^ device_rotl64(P, d_r);
    uint64_t F = Q ^ device_rotl64(Q, d_s);
    int w_out = 0;

    if (IS_TCPM) {
        /* Gaston TCPM (L2): E_all = E ^ F; B_i = A_i ^ (E_all <<< u) giong nhau o ca 5 hang */
        uint64_t E_all = E ^ F;
        int tc = M * device_popcount64(E_all);
        if (tc > tgt + max_wo) return;

        uint64_t C_rot = device_rotl64(E_all, d_u);
        #pragma unroll
        for (int i = 0; i < M; i++) {
            w_out += device_popcount64(rows[i] ^ C_rot);
            if (w_out > max_wo) return;
        }
    } else {
        /* Gaston-S STCPM (L1): C_i = E ^ (F <<< t_i); B_i = A_i ^ (C_i <<< u) */
        uint64_t C[M];
        int tc = 0;
        #pragma unroll
        for (int i = 0; i < M; i++) {
            C[i] = E ^ device_rotl64(F, d_t[i]);
            tc += device_popcount64(C[i]);
        }
        if (tc > tgt + max_wo) return;

        #pragma unroll
        for (int i = 0; i < M; i++) {
            w_out += device_popcount64(rows[i] ^ device_rotl64(C[i], d_u));
            if (w_out > max_wo) return;
        }
    }

    State st;
    #pragma unroll
    for (int i = 0; i < M; i++) st.row[i] = rows[i];
    State canon = device_canonical_state(st);

    int idx = atomicAdd(res_count, 1);
    if (idx < MAX_DEVICE_RESULTS) {
        results[idx].state = canon;
        results[idx].w_out = w_out;
    }
}

/* ============================================================
 * DFS khong de quy tren GPU (chuyen biet hoa bang template IS_TCPM)
 * ============================================================ */
template <bool IS_TCPM>
__device__ void gpu_dfs_iterative(
    int tgt, int max_wo, const GpuTask *task,
    ResultItem *results, int *res_count)
{
    uint64_t rows[M];
    #pragma unroll
    for (int i = 0; i < M; i++) rows[i] = task->rows[i];

    if (task->rem == 0) {
        device_eval_leaf<IS_TCPM>(tgt, max_wo, task->P, task->Q, rows, results, res_count);
        return;
    }

    if ((64 - task->c_last - 1) * M < task->rem) return;

    DfsFrame stack[MAX_WI];
    int sp = 0;
    stack[0].left     = task->rem;
    stack[0].c        = task->c_last + 1;
    stack[0].pat      = 1;
    stack[0].undo_c   = -1;
    stack[0].undo_pat = 0;
    stack[0].P        = task->P;
    stack[0].Q        = task->Q;

    while (sp >= 0) {
        DfsFrame *f = &stack[sp];

        if (f->pat > 31) {
            f->pat = 1;
            f->c++;
        }

        if (f->c > 63 || (64 - f->c) * M < f->left) {
            if (f->undo_c >= 0) {
                uint64_t bit = 1ULL << f->undo_c;
                int upat = f->undo_pat;
                #pragma unroll
                for (int i = 0; i < M; i++) {
                    if (upat & (1 << i)) rows[i] ^= bit;
                }
            }
            sp--;
            continue;
        }

        int c   = f->c;
        int pat = f->pat++;
        int pw  = device_popcount64((uint64_t)pat);

        if (pw > f->left) continue;
        if ((64 - c - 1) * M + pw < f->left) continue;

        uint64_t nP = f->P ^ d_lut_deltaP[pat][c];
        uint64_t nQ = f->Q ^ d_lut_deltaQ[pat][c];
        int rem     = f->left - pw;

        /* Can cat tia chinh xac 100% cho ca STCPM va TCPM (moi bit doi toi da 20 bit cua C) */
        uint64_t nE = nP ^ device_rotl64(nP, d_r);
        uint64_t nF = nQ ^ device_rotl64(nQ, d_s);

        int prov = 0;
        if (IS_TCPM) {
            prov = M * device_popcount64(nE ^ nF);
        } else {
            #pragma unroll
            for (int i = 0; i < M; i++) {
                prov += device_popcount64(nE ^ device_rotl64(nF, d_t[i]));
            }
        }
        if (prov > tgt + max_wo + 20 * rem) continue;

        uint64_t bit = 1ULL << c;
        if (rem == 0) {
            #pragma unroll
            for (int i = 0; i < M; i++) {
                if (pat & (1 << i)) rows[i] ^= bit;
            }
            device_eval_leaf<IS_TCPM>(tgt, max_wo, nP, nQ, rows, results, res_count);
            #pragma unroll
            for (int i = 0; i < M; i++) {
                if (pat & (1 << i)) rows[i] ^= bit;
            }
        } else {
            #pragma unroll
            for (int i = 0; i < M; i++) {
                if (pat & (1 << i)) rows[i] ^= bit;
            }
            sp++;
            stack[sp].left     = rem;
            stack[sp].c        = c + 1;
            stack[sp].pat      = 1;
            stack[sp].undo_c   = c;
            stack[sp].undo_pat = pat;
            stack[sp].P        = nP;
            stack[sp].Q        = nQ;
        }
    }
}

template <bool IS_TCPM>
__global__ void search_kernel(
    int tgt, int max_wo, const GpuTask *tasks, int num_tasks,
    ResultItem *results, int *res_count)
{
    int tid    = blockDim.x * blockIdx.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;

    for (int idx = tid; idx < num_tasks; idx += stride) {
        GpuTask task = tasks[idx];
        gpu_dfs_iterative<IS_TCPM>(tgt, max_wo, &task, results, res_count);
    }
}

/* ============================================================
 * Tien ich Host CPU, wall-clock timing & Dual Logging
 * ============================================================ */
static FILE *g_log_file = NULL;

static void log_print(const char *fmt, ...) {
    va_list args1, args2;
    va_start(args1, fmt);
    va_copy(args2, args1);
    vprintf(fmt, args1);
    fflush(stdout);
    if (g_log_file) {
        vfprintf(g_log_file, fmt, args2);
        fflush(g_log_file);
    }
    va_end(args2);
    va_end(args1);
}

static double wall_time_sec(void) {
#ifdef _OPENMP
    return omp_get_wtime();
#elif defined(CLOCK_MONOTONIC)
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#else
    return (double)clock() / (double)CLOCKS_PER_SEC;
#endif
}

static inline int host_popcount64(uint64_t x) {
    return __builtin_popcountll(x);
}

static inline uint64_t host_rotl64(uint64_t x, int shift) {
    int k = shift & 63;
    return (k == 0) ? x : ((x << k) | (x >> (64 - k)));
}

static inline int host_calc_prov(uint64_t P, uint64_t Q, const MixerModel *m) {
    uint64_t E = P ^ host_rotl64(P, m->r);
    uint64_t F = Q ^ host_rotl64(Q, m->s);
    if (m->is_tcpm) {
        return M * host_popcount64(E ^ F);
    }
    int prov = 0;
    for (int i = 0; i < M; i++) {
        prov += host_popcount64(E ^ host_rotl64(F, m->t[i]));
    }
    return prov;
}

static int h_popcount5[32];
static uint64_t h_lut_deltaP[32][64];
static uint64_t h_lut_deltaQ[32][64];

/* ============================================================
 * Bang bam khau tru trung lap tren CPU Host (cap phat dong)
 * ============================================================ */
typedef struct HashNode {
    State state;
    struct HashNode *next;
} HashNode;

static HashNode  *h_pool = NULL;
static HashNode **h_ht   = NULL;
static int        h_pool_idx = 0;
static int        h_pool_overflow = 0;

static void ht_init(void) {
    h_pool = (HashNode *)malloc((size_t)POOL_SIZE * sizeof(HashNode));
    h_ht   = (HashNode **)calloc((size_t)HASH_SIZE, sizeof(HashNode *));
    if (!h_pool || !h_ht) {
        fprintf(stderr, "[LOI] Khong du bo nho RAM cho bang bam khau tru trung lap!\n");
        exit(1);
    }
}

static void ht_free(void) {
    free(h_pool);
    free(h_ht);
    h_pool = NULL;
    h_ht   = NULL;
}

static void ht_clear(void) {
    memset(h_ht, 0, (size_t)HASH_SIZE * sizeof(HashNode *));
    h_pool_idx      = 0;
    h_pool_overflow = 0;
}

static inline int host_state_cmp(const State *a, const State *b) {
    for (int i = 0; i < M; i++) {
        if (a->row[i] < b->row[i]) return -1;
        if (a->row[i] > b->row[i]) return  1;
    }
    return 0;
}

static inline uint32_t ht_hash(const State *st) {
    uint64_t h = st->row[0]
               ^ (st->row[1] * 31ULL)
               ^ (st->row[2] * 101ULL)
               ^ (st->row[3] * 307ULL)
               ^ (st->row[4] * 997ULL);
    return (uint32_t)((h ^ (h >> 32)) & (HASH_SIZE - 1));
}

static int ht_insert(const State *st) {
    uint32_t h = ht_hash(st);
    for (HashNode *p = h_ht[h]; p; p = p->next) {
        if (host_state_cmp(&p->state, st) == 0) return 0;
    }
    if (h_pool_idx >= POOL_SIZE) {
        h_pool_overflow = 1;
        return 0;
    }
    HashNode *node = &h_pool[h_pool_idx++];
    node->state    = *st;
    node->next     = h_ht[h];
    h_ht[h]        = node;
    return 1;
}

/* Luu bieu do 2 chieu cua tung mo hinh: H_all[model_idx][w_in][w_out] */
static int H_all[NUM_MODELS][MAX_WI + 1][MAX_WO_LIMIT + 1];

/* ============================================================
 * Bo quan ly Multi-GPU + Streaming Batch Execution
 * ============================================================ */
typedef struct {
    int num_gpus;
    int sm_count[MAX_GPUS];
    GpuTask    *h_tasks[MAX_GPUS];
    int         h_task_cnt[MAX_GPUS];
    GpuTask    *d_tasks[MAX_GPUS];
    ResultItem *d_results[MAX_GPUS];
    int        *d_res_count[MAX_GPUS];
    ResultItem *h_results[MAX_GPUS];
    int         h_res_count[MAX_GPUS];
    int         dev_overflow[MAX_GPUS];
    long long   total_tasks;
    int         batch_count;
} GpuCluster;

static void flush_gpu_batch(GpuCluster *cl, int m_idx, int is_tcpm, int wi, int max_wo) {
    int any_task = 0;
    for (int g = 0; g < cl->num_gpus; g++) {
        if (cl->h_task_cnt[g] > 0) any_task = 1;
    }
    if (!any_task) return;

    cl->batch_count++;

    #ifdef _OPENMP
    #pragma omp parallel for num_threads(cl->num_gpus) schedule(static, 1)
    #endif
    for (int g = 0; g < cl->num_gpus; g++) {
        int count_g = cl->h_task_cnt[g];
        cl->h_res_count[g]  = 0;
        cl->dev_overflow[g] = 0;

        if (count_g <= 0) continue;

        CUDA_CHECK(cudaSetDevice(g));
        CUDA_CHECK(cudaMemcpy(cl->d_tasks[g], cl->h_tasks[g],
                              (size_t)count_g * sizeof(GpuTask),
                              cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemset(cl->d_res_count[g], 0, sizeof(int)));

        int block_size = 256;
        int min_blocks = cl->sm_count[g] * 4;
        int num_blocks = (count_g + block_size - 1) / block_size;
        if (num_blocks < min_blocks && count_g >= min_blocks) num_blocks = min_blocks;
        if (num_blocks > 4096) num_blocks = 4096;
        if (num_blocks < 1)    num_blocks = 1;

        if (is_tcpm) {
            search_kernel<true><<<num_blocks, block_size>>>(
                wi, max_wo, cl->d_tasks[g], count_g, cl->d_results[g], cl->d_res_count[g]);
        } else {
            search_kernel<false><<<num_blocks, block_size>>>(
                wi, max_wo, cl->d_tasks[g], count_g, cl->d_results[g], cl->d_res_count[g]);
        }
        CUDA_CHECK(cudaGetLastError());
        CUDA_CHECK(cudaDeviceSynchronize());

        int rc = 0;
        CUDA_CHECK(cudaMemcpy(&rc, cl->d_res_count[g], sizeof(int), cudaMemcpyDeviceToHost));
        if (rc > MAX_DEVICE_RESULTS) {
            cl->dev_overflow[g] = rc;
            rc = MAX_DEVICE_RESULTS;
        }
        cl->h_res_count[g] = rc;

        if (rc > 0) {
            CUDA_CHECK(cudaMemcpy(cl->h_results[g], cl->d_results[g],
                                  (size_t)rc * sizeof(ResultItem),
                                  cudaMemcpyDeviceToHost));
        }
    }

    for (int g = 0; g < cl->num_gpus; g++) {
        if (cl->dev_overflow[g] > 0) {
            log_print("\n[CANH BAO] GPU %d vuot MAX_DEVICE_RESULTS (%d > %d) o %s, w_in=%d, batch #%d!\n",
                      g, cl->dev_overflow[g], MAX_DEVICE_RESULTS,
                      MODELS[m_idx].short_name, wi, cl->batch_count);
        }
        for (int i = 0; i < cl->h_res_count[g]; i++) {
            if (ht_insert(&cl->h_results[g][i].state)) {
                H_all[m_idx][wi][cl->h_results[g][i].w_out]++;
            }
        }
        cl->h_task_cnt[g] = 0;
    }
}

static inline void push_task_streaming(
    GpuCluster *cl, int m_idx, int is_tcpm, int wi, int max_wo,
    int c_last, int rem, uint64_t P, uint64_t Q, const uint64_t rows[M])
{
    int g = (int)(cl->total_tasks % cl->num_gpus);
    GpuTask *t = &cl->h_tasks[g][cl->h_task_cnt[g]++];
    t->c_last = c_last;
    t->rem    = rem;
    t->P      = P;
    t->Q      = Q;
    for (int i = 0; i < M; i++) t->rows[i] = rows[i];
    cl->total_tasks++;

    if (cl->h_task_cnt[g] >= BATCH_TASKS_PER_GPU) {
        flush_gpu_batch(cl, m_idx, is_tcpm, wi, max_wo);
    }
}

static void run_weight_streaming(
    GpuCluster *cl, int m_idx, int tgt, int max_wo, const MixerModel *m)
{
    for (int g = 0; g < cl->num_gpus; g++) cl->h_task_cnt[g] = 0;
    cl->total_tasks = 0;
    cl->batch_count = 0;

    int use_depth3 = (tgt >= 6);
    int is_tcpm    = m->is_tcpm;

    for (int pat0 = 1; pat0 <= 31; pat0++) {
        int pw0 = h_popcount5[pat0];
        if (pw0 > tgt) continue;

        uint64_t P0 = h_lut_deltaP[pat0][0];
        uint64_t Q0 = h_lut_deltaQ[pat0][0];
        int rem0    = tgt - pw0;
        if (host_calc_prov(P0, Q0, m) > tgt + max_wo + 20 * rem0) continue;

        uint64_t rows0[M];
        for (int i = 0; i < M; i++) {
            rows0[i] = (pat0 & (1 << i)) ? 1ULL : 0ULL;
        }

        if (rem0 < 2 || tgt < 2) {
            push_task_streaming(cl, m_idx, is_tcpm, tgt, max_wo, 0, rem0, P0, Q0, rows0);
            continue;
        }

        for (int c1 = 1; c1 <= 63; c1++) {
            if ((64 - c1) * M < rem0) break;

            for (int pat1 = 1; pat1 <= 31; pat1++) {
                int pw1 = h_popcount5[pat1];
                if (pw1 > rem0) continue;
                if ((64 - c1 - 1) * M + pw1 < rem0) continue;

                uint64_t P1 = P0 ^ h_lut_deltaP[pat1][c1];
                uint64_t Q1 = Q0 ^ h_lut_deltaQ[pat1][c1];
                int rem1    = rem0 - pw1;
                if (host_calc_prov(P1, Q1, m) > tgt + max_wo + 20 * rem1) continue;

                uint64_t rows1[M];
                for (int i = 0; i < M; i++) {
                    rows1[i] = rows0[i] | ((pat1 & (1 << i)) ? (1ULL << c1) : 0ULL);
                }

                if (!use_depth3 || rem1 < 2) {
                    push_task_streaming(cl, m_idx, is_tcpm, tgt, max_wo, c1, rem1, P1, Q1, rows1);
                    continue;
                }

                for (int c2 = c1 + 1; c2 <= 63; c2++) {
                    if ((64 - c2) * M < rem1) break;

                    for (int pat2 = 1; pat2 <= 31; pat2++) {
                        int pw2 = h_popcount5[pat2];
                        if (pw2 > rem1) continue;
                        if ((64 - c2 - 1) * M + pw2 < rem1) continue;

                        uint64_t P2 = P1 ^ h_lut_deltaP[pat2][c2];
                        uint64_t Q2 = Q1 ^ h_lut_deltaQ[pat2][c2];
                        int rem2    = rem1 - pw2;
                        if (host_calc_prov(P2, Q2, m) > tgt + max_wo + 20 * rem2) continue;

                        uint64_t rows2[M];
                        for (int i = 0; i < M; i++) {
                            rows2[i] = rows1[i] | ((pat2 & (1 << i)) ? (1ULL << c2) : 0ULL);
                        }

                        push_task_streaming(cl, m_idx, is_tcpm, tgt, max_wo, c2, rem2, P2, Q2, rows2);
                    }
                }
            }
        }
    }

    flush_gpu_batch(cl, m_idx, is_tcpm, tgt, max_wo);
}

/* Nap tham so cua 1 mo hinh len tat ca GPU va vet can w_start..w_end */
static double evaluate_model(GpuCluster *cl, int m_idx, int w_start, int w_end, int max_wo) {
    const MixerModel *m = &MODELS[m_idx];
    double t_start = wall_time_sec();

    log_print("---------------------------------------------------------------------------\n");
    log_print("  DANG TINH: %s [%s]\n", m->full_name, m->is_tcpm ? "TCPM L2" : "STCPM L1");
    log_print("  Tham so  : (u=%d, r=%d, s=%d, t={%d, %d, %d, %d, %d})\n",
              m->u, m->r, m->s, m->t[0], m->t[1], m->t[2], m->t[3], m->t[4]);
    log_print("---------------------------------------------------------------------------\n");

    for (int pat = 0; pat < 32; pat++) {
        for (int c = 0; c < 64; c++) {
            uint64_t dq = 0;
            for (int r = 0; r < M; r++) {
                if (pat & (1 << r)) dq ^= (1ULL << ((c + m->t[r]) & 63));
            }
            h_lut_deltaQ[pat][c] = dq;
        }
    }

    for (int g = 0; g < cl->num_gpus; g++) {
        CUDA_CHECK(cudaSetDevice(g));
        CUDA_CHECK(cudaMemcpyToSymbol(d_u, &m->u, sizeof(int)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_r, &m->r, sizeof(int)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_s, &m->s, sizeof(int)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_t, m->t, sizeof(m->t)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_lut_deltaP, h_lut_deltaP, sizeof(h_lut_deltaP)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_lut_deltaQ, h_lut_deltaQ, sizeof(h_lut_deltaQ)));
    }

    for (int wi = w_start; wi <= w_end; wi++) {
        double t0 = wall_time_sec();
        ht_clear();

        run_weight_streaming(cl, m_idx, wi, max_wo, m);

        double sec = wall_time_sec() - t0;
        if (h_pool_overflow) {
            log_print("[CANH BAO] Bang bam Host vuot POOL_SIZE (%d) o %s, w_in = %d!\n",
                      POOL_SIZE, m->short_name, wi);
        }

        log_print("  [%-19s | w_in=%2d] %s | %10lld tasks (%2d batch) | %7.3f s |",
                  m->short_name, wi, wi >= 6 ? "Depth-3" : "Depth-2",
                  cl->total_tasks, cl->batch_count, sec);
        for (int wo = 1; wo <= max_wo; wo++) {
            if (H_all[m_idx][wi][wo]) log_print(" %d:%d", wo, H_all[m_idx][wi][wo]);
        }
        log_print("\n");
    }

    double elapsed = wall_time_sec() - t_start;
    log_print("  -> Hoan tat %s trong %.3f giay.\n\n", m->short_name, elapsed);
    return elapsed;
}

/* ============================================================
 * In Hinh 3.2: H_{L1 (Gaston-S / STCPM)} - H_{L2 (Gaston TCPM)}
 * ============================================================ */
static void print_diff_vs_gaston(
    int l1_idx, const char *title,
    int w_start, int w_end, int max_wo)
{
    const MixerModel *m1 = &MODELS[l1_idx];
    const MixerModel *m2 = &MODELS[IDX_GASTON];

    log_print("\n  %s\n", title);
    log_print("  L1 = %s  (%d, %d, %d, %d, %d, %d, %d, %d)\n",
              m1->full_name, m1->u, m1->r, m1->s,
              m1->t[0], m1->t[1], m1->t[2], m1->t[3], m1->t[4]);
    log_print("  L2 = %s  (%d, %d, %d, %d, %d, %d, %d, %d)\n",
              m2->full_name, m2->u, m2->r, m2->s,
              m2->t[0], m2->t[1], m2->t[2], m2->t[3], m2->t[4]);

    log_print("  w_in |");
    for (int c = 6; c <= max_wo; c++) log_print(" %6d", c);
    log_print("\n");
    log_print("  -----+");
    for (int c = 6; c <= max_wo; c++) log_print("-------");
    log_print("\n");

    for (int wi = w_start; wi <= w_end; wi++) {
        log_print("   %2d  |", wi);
        for (int wo = 6; wo <= max_wo; wo++) {
            int diff = H_all[l1_idx][wi][wo] - H_all[IDX_GASTON][wi][wo];
            if (diff == 0) log_print("      .");
            else           log_print(" %+6d", diff);
        }
        log_print("\n");
    }

    log_print("  -----+");
    for (int c = 6; c <= max_wo; c++) log_print("-------");
    log_print("\n");

    /* Tong hop nhanh theo tung hang w_in (L1 vs Gaston L2) */
    log_print("  Tong hop tung hang (w_out <= %d):\n", max_wo);
    log_print("  ------------------------------------------------------------------------\n");
    log_print("   w_in | %20s | %18s | Hieu (L1 - L2)\n", m1->short_name, m2->short_name);
    log_print("  ------------------------------------------------------------------------\n");
    long long tot1 = 0, tot2 = 0;
    for (int wi = w_start; wi <= w_end; wi++) {
        long long s1 = 0, s2 = 0;
        for (int wo = 1; wo <= max_wo; wo++) {
            s1 += H_all[l1_idx][wi][wo];
            s2 += H_all[IDX_GASTON][wi][wo];
        }
        tot1 += s1;
        tot2 += s2;
        log_print("    %2d  | %20lld | %18lld | %+14lld\n", wi, s1, s2, s1 - s2);
    }
    log_print("  ------------------------------------------------------------------------\n");
    log_print("   TONG | %20lld | %18lld | %+14lld\n", tot1, tot2, tot1 - tot2);
    log_print("  ========================================================================\n");
}

/* ============================================================
 * Chuong trinh chinh
 * ============================================================ */
int main(int argc, char **argv) {
    int w_start = DEFAULT_W_START;
    int w_end   = DEFAULT_W_END;
    int option  = DEFAULT_OPTION;
    int max_wo  = DEFAULT_MAX_WO;

    if (argc >= 2) w_start = atoi(argv[1]);
    if (argc >= 3) w_end   = atoi(argv[2]);
    if (argc >= 4) option  = atoi(argv[3]);
    if (argc >= 5) max_wo  = atoi(argv[4]);

    if (w_start < 1)           w_start = 1;
    if (w_end > MAX_WI)        w_end   = MAX_WI;
    if (w_start > w_end)       w_start = w_end;
    if (option < 0 || option > 3) option = DEFAULT_OPTION;
    if (max_wo < 6)            max_wo = 6;
    if (max_wo > MAX_WO_LIMIT) max_wo = MAX_WO_LIMIT;

    /* Luon chay Gaston (L2) + cac bo STCPM (L1) duoc chon */
    int need_model[NUM_MODELS] = {0, 0, 0, 1};
    const char *opt_desc = "";
    if (option == 0) {
        need_model[0] = need_model[1] = need_model[2] = 1;
        opt_desc = "0 - So sanh CA 3 BO STCPM (Bo 1, Bo 2, Gaston-S) voi Gaston (TCPM)";
    } else if (option == 1) {
        need_model[0] = 1;
        opt_desc = "1 - Bo 1 (STCPM moi n8=137) vs Gaston (TCPM goc)";
    } else if (option == 2) {
        need_model[1] = 1;
        opt_desc = "2 - Bo 2 (STCPM moi n8=138) vs Gaston (TCPM goc)";
    } else {
        need_model[2] = 1;
        opt_desc = "3 - Bo 3 (Gaston-S, n8=140) vs Gaston (TCPM goc) [Hinh 3.2]";
    }

    g_log_file = fopen("histogram_diff_cuda.log", "w");

    int num_gpus = 0;
    cudaError_t err = cudaGetDeviceCount(&num_gpus);
    if (err != cudaSuccess || num_gpus == 0) {
        log_print("[LOI] Khong tim thay GPU NVIDIA tren he thong (%s)!\n",
                  cudaGetErrorString(err));
        if (g_log_file) fclose(g_log_file);
        return 1;
    }
    if (num_gpus > MAX_GPUS) num_gpus = MAX_GPUS;

    GpuCluster cluster;
    memset(&cluster, 0, sizeof(cluster));
    cluster.num_gpus = num_gpus;

    log_print("===========================================================================\n");
    log_print("  TINH HINH 3.2: HIEU BIEU DO TRONG SO BIT 2 CHIEU  L1 (GASTON-S) - L2 (GASTON)\n");
    log_print("  Lua chon so sanh      : %s\n", opt_desc);
    log_print("  So GPU phat hien      : %d GPU(s)", num_gpus);
    #ifdef _OPENMP
    log_print(" [OpenMP: BAT]\n");
    #else
    log_print(" [OpenMP: TAT - chay tuan tu]\n");
    #endif
    for (int g = 0; g < num_gpus; g++) {
        cudaDeviceProp prop;
        CUDA_CHECK(cudaGetDeviceProperties(&prop, g));
        cluster.sm_count[g] = prop.multiProcessorCount;
        log_print("  - GPU %d               : %s (SM %d.%d, %d SMs, %.2f GB VRAM)\n",
                  g, prop.name, prop.major, prop.minor, prop.multiProcessorCount,
                  (double)prop.totalGlobalMem / (1024.0 * 1024.0 * 1024.0));
    }
    log_print("  Pham vi tinh          : w_in = [%d .. %d], w_out <= %d\n",
              w_start, w_end, max_wo);
    log_print("  File log              : histogram_diff_cuda.log\n");
    log_print("===========================================================================\n\n");

    /* Tien tinh h_popcount5 va h_lut_deltaP (dung chung cho moi bo tron) */
    for (int pat = 0; pat < 32; pat++) {
        h_popcount5[pat] = host_popcount64((uint64_t)pat);
        for (int c = 0; c < 64; c++) {
            h_lut_deltaP[pat][c] = (h_popcount5[pat] & 1) ? (1ULL << c) : 0ULL;
        }
    }

    /* Cap phat bo nho Host & Device cho tat ca GPU */
    ht_init();
    for (int g = 0; g < num_gpus; g++) {
        CUDA_CHECK(cudaSetDevice(g));
        cluster.h_tasks[g]   = (GpuTask *)malloc((size_t)BATCH_TASKS_PER_GPU * sizeof(GpuTask));
        cluster.h_results[g] = (ResultItem *)malloc((size_t)MAX_DEVICE_RESULTS * sizeof(ResultItem));
        if (!cluster.h_tasks[g] || !cluster.h_results[g]) {
            log_print("[LOI] Khong du bo nho RAM tren Host cho GPU %d!\n", g);
            return 1;
        }
        CUDA_CHECK(cudaMalloc(&cluster.d_tasks[g], (size_t)BATCH_TASKS_PER_GPU * sizeof(GpuTask)));
        CUDA_CHECK(cudaMalloc(&cluster.d_results[g], (size_t)MAX_DEVICE_RESULTS * sizeof(ResultItem)));
        CUDA_CHECK(cudaMalloc(&cluster.d_res_count[g], sizeof(int)));
    }

    memset(H_all, 0, sizeof(H_all));
    double t_all_start = wall_time_sec();

    /* Chay Gaston (L2) truoc, sau do chay cac bo STCPM (L1) duoc chon */
    evaluate_model(&cluster, IDX_GASTON, w_start, w_end, max_wo);
    for (int m_idx = 0; m_idx < 3; m_idx++) {
        if (need_model[m_idx]) {
            evaluate_model(&cluster, m_idx, w_start, w_end, max_wo);
        }
    }

    double total_sec = wall_time_sec() - t_all_start;

    log_print("\n======================================================================================================================================\n");
    log_print("  KET QUA HINH 3.2: HIEU BIEU DO TRONG SO BIT 2 CHIEU  L1 (STCPM / GASTON-S)  -  L2 (GASTON TCPM)\n");
    log_print("  Ghi chu: AM (-) nghia la L1 IT trang thai yeu hon Gaston (TOT HON); DUONG (+) la KEM HON; '.' la bang nhau.\n");
    log_print("======================================================================================================================================\n");

    if (need_model[2]) {
        print_diff_vs_gaston(2, "HINH 3.2 (GASTON-S): Bo 3 Gaston-S (STCPM)  -  Gaston (TCPM goc)", w_start, w_end, max_wo);
    }
    if (need_model[0]) {
        print_diff_vs_gaston(0, "HINH 3.2 (BO MOI 1): Bo 1 (STCPM n8 = 137)  -  Gaston (TCPM goc)", w_start, w_end, max_wo);
    }
    if (need_model[1]) {
        print_diff_vs_gaston(1, "HINH 3.2 (BO MOI 2): Bo 2 (STCPM n8 = 138)  -  Gaston (TCPM goc)", w_start, w_end, max_wo);
    }

    log_print("\n>>> Tong thoi gian tinh toan Hinh 3.2 (%d GPU%s): %.3f giay <<<\n",
              num_gpus, num_gpus > 1 ? "s" : "", total_sec);

    /* Giai phong tai nguyen */
    for (int g = 0; g < num_gpus; g++) {
        CUDA_CHECK(cudaSetDevice(g));
        CUDA_CHECK(cudaFree(cluster.d_tasks[g]));
        CUDA_CHECK(cudaFree(cluster.d_results[g]));
        CUDA_CHECK(cudaFree(cluster.d_res_count[g]));
        free(cluster.h_tasks[g]);
        free(cluster.h_results[g]);
    }
    ht_free();

    if (g_log_file) {
        fclose(g_log_file);
        g_log_file = NULL;
    }

    return 0;
}
