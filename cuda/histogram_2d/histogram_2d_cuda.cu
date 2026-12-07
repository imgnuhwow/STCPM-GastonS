/*
 * =========================================================================================
 * VET CAN BIEU DO TRONG SO BIT 2 CHIEU (HINH 3.1) CHO BO TRON STCPM 5x64 BIT
 * PHIEN BAN UNIFIED SINGLE/MULTI-GPU NVIDIA CUDA (GOOGLE COLAB + SERVER THUE GPU)
 *
 * Thu muc: D:/STCPM/Trien_Khai/cuda/histogram_2d/histogram_2d_cuda.cu
 *
 * KIEN TRUC HOP NHAT (TOI UU CHO CA 1 GPU COLAB LAN CUM NHIEU GPU 2x..16x):
 *   1. Phan ra tac vu Depth-3 (w_in >= 6) ket hop Streaming Batching:
 *      - w_in <= 5: Sinh task Depth-2 (chay tuc thi < 1s).
 *      - w_in >= 6: Sinh task Depth-3 (xoa so nghien duoi / Tail Latency).
 *      - Chia vong Round-Robin (task_id % num_gpus) can bang tai deu cho moi GPU.
 *      - Tu dong xa lo (Streaming Batch) moi khi bo dem dat BATCH_TASKS_PER_GPU:
 *        KHONG BAO GIO bi tran hay mat task ngay ca khi chay w_in = 7..10 tren 1 GPU!
 *   2. GPU Device Engine (CUDA):
 *      - DFS khong de quy (gpu_dfs_iterative) dung ngan xep tinh <= 10 muc,
 *        hoan toan khong tran stack du chay w_in = 10 tren moi kien truc SM.
 *      - Ho tro song song da GPU bang OpenMP (tu dong tuong thich ke ca khi bien dich
 *        khong co -fopenmp tren moi truong toi gian).
 *      - Tu dong tinh so block theo so SM thuc te cua tung GPU (T4/L4/V100/A100/H100/5090).
 *      - Kiem tra ma loi CUDA (CUDA_CHECK) va canh bao tran bo dem day du.
 *   3. Linh hoat qua bien / tham so dong lenh + Dual Logging (man hinh + file .log).
 *
 * BIEN DICH:
 *   - Co Multi-GPU (khuyen dung cho ca Colab & Server thue GPU):
 *       nvcc -O3 -Xcompiler -fopenmp -arch=sm_75 histogram_2d_cuda.cu -o histogram_2d_cuda
 *   - Khong dung OpenMP (1 GPU don gian):
 *       nvcc -O3 -arch=sm_75 histogram_2d_cuda.cu -o histogram_2d_cuda
 *   (Doi -arch theo GPU: sm_70=V100, sm_75=T4, sm_80=A100, sm_86=3090,
 *    sm_89=L4/4090, sm_90=H100, sm_120=RTX 5090; hoac dung run_gpu_server.sh tu dong nhan.)
 *
 * CACH CHAY:
 *   ./histogram_2d_cuda [w_start] [w_end] [param_id] [max_wo]
 *     - w_start  : trong so dau vao bat dau (1..10, mac dinh 1)
 *     - w_end    : trong so dau vao ket thuc (1..10, mac dinh 7)
 *     - param_id : bo tham so R_theta (mac dinh 3 = Gaston-S):
 *                    1 = Lop moi n8=137 : (47, 1,  4, 1,  4, 10, 15, 41)
 *                    2 = Lop moi n8=138 : (53, 1, 14, 1,  3,  9, 28, 43)
 *                    3 = Gaston-S       : (26, 1, 36, 6, 10, 27, 41, 50)
 *     - max_wo   : nguong w_out toi da (6..32, mac dinh 23)
 *   (Tuong thich ban goc chi voi 2 tham so: ./histogram_2d_cuda 1 7)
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

/* Kich thuoc lo (batch) cho moi GPU: 1M tasks ~ 64 MB VRAM, tu dong xa nhieu lo neu nhieu hon */
#ifndef BATCH_TASKS_PER_GPU
#define BATCH_TASKS_PER_GPU 1000000
#endif

#ifndef MAX_DEVICE_RESULTS
#define MAX_DEVICE_RESULTS  2000000
#endif

#define HASH_SIZE (1 << 21)
#define POOL_SIZE 2000000

/* Cau hinh mac dinh (co the sua truc tiep tai day hoac truyen qua dong lenh) */
static const int DEFAULT_W_START  = 1;
static const int DEFAULT_W_END    = 7;
static const int DEFAULT_PARAM_ID = 3;  /* 1 = n8=137 | 2 = n8=138 | 3 = Gaston-S */
static const int DEFAULT_MAX_WO   = 23; /* Nguong cot dau ra mac dinh */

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

/* Cau truc bo tham so R_theta = (u, r, s, t0..t4) */
typedef struct {
    const char *name;
    int u;
    int r;
    int s;
    int t[M];
} ThetaParams;

static const ThetaParams PARAM_SETS[3] = {
    {"Bo 1 - Lop moi (n8 = 137)",   47, 1,  4, {1,  4, 10, 15, 41}},
    {"Bo 2 - Lop moi (n8 = 138)",   53, 1, 14, {1,  3,  9, 28, 43}},
    {"Bo 3 - Gaston-S (n8 = 140)",  26, 1, 36, {6, 10, 27, 41, 50}},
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
    int left;      /* So bit con phai dat o muc hien tai */
    int c;         /* Chi so cot dang duyet tiep theo */
    int pat;       /* Mau 5 bit tiep theo (1..31) tai cot c */
    int undo_c;    /* Cot da XOR vao rows khi vao khung nay (-1 tai goc) */
    int undo_pat;  /* Mau da XOR vao rows khi vao khung nay */
    uint64_t P;    /* Gia tri P tai khung nay */
    uint64_t Q;    /* Gia tri Q tai khung nay */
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

/* Danh gia 1 trang thai hoan chinh (left == 0) va ghi nhan neu w_out <= max_wo */
__device__ __forceinline__ void device_eval_leaf(
    int tgt, int max_wo,
    uint64_t P, uint64_t Q, const uint64_t rows[M],
    ResultItem *results, int *res_count)
{
    uint64_t E = P ^ device_rotl64(P, d_r);
    uint64_t F = Q ^ device_rotl64(Q, d_s);

    uint64_t C[M];
    int tc = 0;
    #pragma unroll
    for (int i = 0; i < M; i++) {
        C[i] = E ^ device_rotl64(F, d_t[i]);
        tc += device_popcount64(C[i]);
    }
    if (tc > tgt + max_wo) return;

    int w_out = 0;
    #pragma unroll
    for (int i = 0; i < M; i++) {
        w_out += device_popcount64(rows[i] ^ device_rotl64(C[i], d_u));
        if (w_out > max_wo) return;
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
 * DFS khong de quy tren GPU (su dung ngan xep tinh toi da 10 muc)
 * ============================================================ */
__device__ void gpu_dfs_iterative(
    int tgt, int max_wo, const GpuTask *task,
    ResultItem *results, int *res_count)
{
    uint64_t rows[M];
    #pragma unroll
    for (int i = 0; i < M; i++) rows[i] = task->rows[i];

    /* Truong hop task tien to da dat du so bit (rem == 0) */
    if (task->rem == 0) {
        device_eval_leaf(tgt, max_wo, task->P, task->Q, rows, results, res_count);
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

        /* Het cot hop le tai muc nay -> quay lui (pop) va khoi phuc rows */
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

        /* Kiem tra can duoi cat tia toan hoc: moi bit con lai thay doi toi da 20 bit cua C */
        uint64_t nE = nP ^ device_rotl64(nP, d_r);
        uint64_t nF = nQ ^ device_rotl64(nQ, d_s);

        int prov = 0;
        #pragma unroll
        for (int i = 0; i < M; i++) {
            prov += device_popcount64(nE ^ device_rotl64(nF, d_t[i]));
        }
        if (prov > tgt + max_wo + 20 * rem) continue;

        uint64_t bit = 1ULL << c;
        if (rem == 0) {
            /* Dat bit tam thoi, danh gia la roi hoan tac ngay tai cho */
            #pragma unroll
            for (int i = 0; i < M; i++) {
                if (pat & (1 << i)) rows[i] ^= bit;
            }
            device_eval_leaf(tgt, max_wo, nP, nQ, rows, results, res_count);
            #pragma unroll
            for (int i = 0; i < M; i++) {
                if (pat & (1 << i)) rows[i] ^= bit;
            }
        } else {
            /* Ap dung bit va day khung con len ngan xep */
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

__global__ void search_kernel(
    int tgt, int max_wo, const GpuTask *tasks, int num_tasks,
    ResultItem *results, int *res_count)
{
    int tid    = blockDim.x * blockIdx.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;

    for (int idx = tid; idx < num_tasks; idx += stride) {
        GpuTask task = tasks[idx];
        gpu_dfs_iterative(tgt, max_wo, &task, results, res_count);
    }
}

/* ============================================================
 * Tien ich Host CPU, do thoi gian wall-clock & Dual Logging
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

static int H[MAX_WI + 1][MAX_WO_LIMIT + 1];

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

/* Thuc thi 1 lo task dang chua trong bo dem tren tat ca GPU song song va khau tru trung lap */
static void flush_gpu_batch(GpuCluster *cl, int wi, int max_wo) {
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

        search_kernel<<<num_blocks, block_size>>>(
            wi, max_wo, cl->d_tasks[g], count_g, cl->d_results[g], cl->d_res_count[g]);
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

    /* Khau tru trung lap ket qua tu tat ca GPU vao bang bam Host */
    for (int g = 0; g < cl->num_gpus; g++) {
        if (cl->dev_overflow[g] > 0) {
            log_print("\n[CANH BAO] GPU %d vuot MAX_DEVICE_RESULTS (%d > %d) o w_in=%d, batch #%d!\n",
                      g, cl->dev_overflow[g], MAX_DEVICE_RESULTS, wi, cl->batch_count);
        }
        for (int i = 0; i < cl->h_res_count[g]; i++) {
            if (ht_insert(&cl->h_results[g][i].state)) {
                H[wi][cl->h_results[g][i].w_out]++;
            }
        }
        cl->h_task_cnt[g] = 0;
    }
}

/* Them 1 task vao GPU tiep theo theo vong Round-Robin; tu dong xa lo khi day */
static inline void push_task_streaming(
    GpuCluster *cl, int wi, int max_wo,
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
        flush_gpu_batch(cl, wi, max_wo);
    }
}

/* Sinh task Depth-2 (w_in <= 5) hoac Depth-3 (w_in >= 6) va chay theo tung lo Streaming */
static void run_weight_streaming(GpuCluster *cl, int tgt, int max_wo, const ThetaParams *tp) {
    for (int g = 0; g < cl->num_gpus; g++) cl->h_task_cnt[g] = 0;
    cl->total_tasks = 0;
    cl->batch_count = 0;

    int use_depth3 = (tgt >= 6);

    for (int pat0 = 1; pat0 <= 31; pat0++) {
        int pw0 = h_popcount5[pat0];
        if (pw0 > tgt) continue;

        uint64_t P0 = h_lut_deltaP[pat0][0];
        uint64_t Q0 = h_lut_deltaQ[pat0][0];
        int rem0    = tgt - pw0;

        uint64_t E0 = P0 ^ host_rotl64(P0, tp->r);
        uint64_t F0 = Q0 ^ host_rotl64(Q0, tp->s);
        int prov0   = 0;
        for (int i = 0; i < M; i++) {
            prov0 += host_popcount64(E0 ^ host_rotl64(F0, tp->t[i]));
        }
        if (prov0 > tgt + max_wo + 20 * rem0) continue;

        uint64_t rows0[M];
        for (int i = 0; i < M; i++) {
            rows0[i] = (pat0 & (1 << i)) ? 1ULL : 0ULL;
        }

        if (rem0 < 2 || tgt < 2) {
            push_task_streaming(cl, tgt, max_wo, 0, rem0, P0, Q0, rows0);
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

                uint64_t E1 = P1 ^ host_rotl64(P1, tp->r);
                uint64_t F1 = Q1 ^ host_rotl64(Q1, tp->s);
                int prov1   = 0;
                for (int i = 0; i < M; i++) {
                    prov1 += host_popcount64(E1 ^ host_rotl64(F1, tp->t[i]));
                }
                if (prov1 > tgt + max_wo + 20 * rem1) continue;

                uint64_t rows1[M];
                for (int i = 0; i < M; i++) {
                    rows1[i] = rows0[i] | ((pat1 & (1 << i)) ? (1ULL << c1) : 0ULL);
                }

                if (!use_depth3 || rem1 < 2) {
                    push_task_streaming(cl, tgt, max_wo, c1, rem1, P1, Q1, rows1);
                    continue;
                }

                /* Phan ra sieu min Depth-3 giam nghien duoi cho w_in >= 6 */
                for (int c2 = c1 + 1; c2 <= 63; c2++) {
                    if ((64 - c2) * M < rem1) break;

                    for (int pat2 = 1; pat2 <= 31; pat2++) {
                        int pw2 = h_popcount5[pat2];
                        if (pw2 > rem1) continue;
                        if ((64 - c2 - 1) * M + pw2 < rem1) continue;

                        uint64_t P2 = P1 ^ h_lut_deltaP[pat2][c2];
                        uint64_t Q2 = Q1 ^ h_lut_deltaQ[pat2][c2];
                        int rem2    = rem1 - pw2;

                        uint64_t E2 = P2 ^ host_rotl64(P2, tp->r);
                        uint64_t F2 = Q2 ^ host_rotl64(Q2, tp->s);
                        int prov2   = 0;
                        for (int i = 0; i < M; i++) {
                            prov2 += host_popcount64(E2 ^ host_rotl64(F2, tp->t[i]));
                        }
                        if (prov2 > tgt + max_wo + 20 * rem2) continue;

                        uint64_t rows2[M];
                        for (int i = 0; i < M; i++) {
                            rows2[i] = rows1[i] | ((pat2 & (1 << i)) ? (1ULL << c2) : 0ULL);
                        }

                        push_task_streaming(cl, tgt, max_wo, c2, rem2, P2, Q2, rows2);
                    }
                }
            }
        }
    }

    /* Xa lo cuoi cung con ton lai trong bo dem */
    flush_gpu_batch(cl, tgt, max_wo);
}

/* ============================================================
 * In Hinh 3.1 (bieu do trong so bit 2 chieu, w_out = 6..max_wo)
 * ============================================================ */
static void print_table(int w_start, int w_end, int max_wo, const ThetaParams *tp, int num_gpus) {
    log_print("\n");
    log_print("======================================================================================================================\n");
    log_print("  HINH 3.1: BIEU DO TRONG SO BIT 2 CHIEU CHO BO TRON STCPM - CUDA (%d GPU%s)\n",
              num_gpus, num_gpus > 1 ? "s" : "");
    log_print("  %s | R_theta = (%d, %d, %d, %d, %d, %d, %d, %d)\n",
              tp->name, tp->u, tp->r, tp->s,
              tp->t[0], tp->t[1], tp->t[2], tp->t[3], tp->t[4]);
    log_print("======================================================================================================================\n\n");

    log_print(" w_in |");
    for (int c = 6; c <= max_wo; c++) log_print(" %5d", c);
    log_print("\n");
    log_print("------+");
    for (int c = 6; c <= max_wo; c++) log_print("------");
    log_print("\n");

    for (int wi = w_start; wi <= w_end; wi++) {
        log_print("  %2d  |", wi);
        for (int wo = 6; wo <= max_wo; wo++) {
            if (H[wi][wo]) log_print(" %5d", H[wi][wo]);
            else           log_print("     .");
        }
        log_print("\n");
    }

    log_print("------+");
    for (int c = 6; c <= max_wo; c++) log_print("------");
    log_print("\n\n");
}

/* ============================================================
 * Chuong trinh chinh
 * ============================================================ */
int main(int argc, char **argv) {
    int w_start  = DEFAULT_W_START;
    int w_end    = DEFAULT_W_END;
    int param_id = DEFAULT_PARAM_ID;
    int max_wo   = DEFAULT_MAX_WO;

    if (argc >= 2) w_start  = atoi(argv[1]);
    if (argc >= 3) w_end    = atoi(argv[2]);
    if (argc >= 4) param_id = atoi(argv[3]);
    if (argc >= 5) max_wo   = atoi(argv[4]);

    if (w_start < 1)           w_start = 1;
    if (w_end > MAX_WI)        w_end   = MAX_WI;
    if (w_start > w_end)       w_start = w_end;
    if (param_id < 1 || param_id > 3) param_id = DEFAULT_PARAM_ID;
    if (max_wo < 6)            max_wo = 6;
    if (max_wo > MAX_WO_LIMIT) max_wo = MAX_WO_LIMIT;

    const ThetaParams *tp = &PARAM_SETS[param_id - 1];
    g_log_file = fopen("histogram_2d_cuda.log", "w");

    /* Phat hien so luong GPU NVIDIA (tu dong ho tro 1 GPU Colab den 16 GPU server) */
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
    log_print("  VET CAN BIEU DO TRONG SO BIT 2 CHIEU (HINH 3.1) - STCPM 5x64 BIT (CUDA)\n");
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
    log_print("  Bo tham so R_theta    : %s\n", tp->name);
    log_print("                          (%d, %d, %d, %d, %d, %d, %d, %d)\n",
              tp->u, tp->r, tp->s, tp->t[0], tp->t[1], tp->t[2], tp->t[3], tp->t[4]);
    log_print("  Pham vi tinh          : w_in = [%d .. %d], w_out <= %d\n",
              w_start, w_end, max_wo);
    log_print("  Kich thuoc lo (batch) : %d tasks/GPU (Streaming - khong tran task)\n",
              BATCH_TASKS_PER_GPU);
    log_print("  File log              : histogram_2d_cuda.log\n");
    log_print("===========================================================================\n\n");

    /* Khoi tao bang tra truoc deltaP va deltaQ tren Host */
    for (int pat = 0; pat < 32; pat++) {
        h_popcount5[pat] = host_popcount64((uint64_t)pat);
        for (int c = 0; c < 64; c++) {
            h_lut_deltaP[pat][c] = (h_popcount5[pat] & 1) ? (1ULL << c) : 0ULL;
            uint64_t dq = 0;
            for (int r = 0; r < M; r++) {
                if (pat & (1 << r)) dq ^= (1ULL << ((c + tp->t[r]) & 63));
            }
            h_lut_deltaQ[pat][c] = dq;
        }
    }

    /* Cap phat bo nho Host & Device va nap Constant Memory cho tat ca GPU */
    ht_init();
    for (int g = 0; g < num_gpus; g++) {
        CUDA_CHECK(cudaSetDevice(g));
        CUDA_CHECK(cudaMemcpyToSymbol(d_u, &tp->u, sizeof(int)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_r, &tp->r, sizeof(int)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_s, &tp->s, sizeof(int)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_t, tp->t, sizeof(tp->t)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_lut_deltaP, h_lut_deltaP, sizeof(h_lut_deltaP)));
        CUDA_CHECK(cudaMemcpyToSymbol(d_lut_deltaQ, h_lut_deltaQ, sizeof(h_lut_deltaQ)));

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

    memset(H, 0, sizeof(H));
    double t_all_start = wall_time_sec();

    for (int wi = w_start; wi <= w_end; wi++) {
        double t0 = wall_time_sec();
        ht_clear();

        run_weight_streaming(&cluster, wi, max_wo, tp);

        double sec = wall_time_sec() - t0;
        if (h_pool_overflow) {
            log_print("[CANH BAO] Bang bam Host vuot POOL_SIZE (%d) o w_in = %d! Ket qua co the thieu.\n",
                      POOL_SIZE, wi);
        }

        log_print("[w_in = %2d] %s | %10lld tasks (%2d batch) | %8.3f s  |",
                  wi, wi >= 6 ? "Depth-3" : "Depth-2",
                  cluster.total_tasks, cluster.batch_count, sec);

        int found_cols = 0;
        for (int wo = 1; wo <= max_wo; wo++) {
            if (H[wi][wo]) found_cols++;
        }
        log_print(" %2d w_out:", found_cols);
        for (int wo = 1; wo <= max_wo; wo++) {
            if (H[wi][wo]) log_print(" %d:%d", wo, H[wi][wo]);
        }
        log_print("\n");
    }

    double total_sec = wall_time_sec() - t_all_start;
    log_print("\n>>> Tong thoi gian tinh toan (%d GPU%s): %.3f giay <<<\n",
              num_gpus, num_gpus > 1 ? "s" : "", total_sec);

    print_table(w_start, w_end, max_wo, tp, num_gpus);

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
