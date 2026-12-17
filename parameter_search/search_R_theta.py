"""
================================================================================
CHUONG TRINH TIM KIEM BO THAM SO R_theta = (u, r, s, t0, t1, t2, t3, t4)
CHO BO XAO TRON CHAN LE COT SINH DOI DOI XUNG STCPM (5 x 64 BIT - GASTON-S)
================================================================================
Thu muc: D:/STCPM/Trien_Khai/parameter_search/search_R_theta.py

Kien truc chuong trinh gom 4 buoc doc lap, bam sat Muc 3.1.3 va cac dinh ly,
bo de trong Chuong 2 do an:
  - Buoc 1    : step1_generate_equivalence_space()  [Dinh ly 7 + phan lop hang]
  - Buoc 2    : step2_theoretical_filter()          [Bo de 1-3, Dinh ly 9, Dinh ly 1]
  - Buoc 3a   : step3a_filter_6bit_kernel()         [Dem trang thai 6-bit trong kernel]
  - Buoc 3b   : step3b_filter_8bit_kernel()         [Dem trang thai 8-bit trong kernel - MITM]
  - Buoc 3c   : step3c_filter_4bit_near_kernel()    [Dem trang thai 4-bit gan kernel - Dinh ly 8]
  - Buoc 4    : step4_filter_param_u()              [Dinh ly 1 (phan chua u) + phan tan cot]
================================================================================
"""

from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement
import math
import os
import time
import numpy as np


# ==============================================================================
# NHOM 0: CAC HAM TIEN ICH NEN TANG VA CONG THUC BO TRON STCPM
# ==============================================================================

def rotl64(x: int, k: int) -> int:
    """Dich vong trai 64-bit: (x <<< k) mod 2^64."""
    k &= 63
    if k == 0:
        return x & 0xFFFFFFFFFFFFFFFF
    return ((x << k) | (x >> (64 - k))) & 0xFFFFFFFFFFFFFFFF


def canonical_state(rows: list[int]) -> tuple[int, ...]:
    """
    Chuan hoa trang thai 5x64 bit bat bien theo phep dich vong cot.
    Hai trang thai chi khac nhau boi phep dich vong ngang thuoc cung 1 lop
    tuong duong va chi duoc dem 1 lan.
    """
    r0, r1, r2, r3, r4 = rows
    if (r0 | r1 | r2 | r3 | r4) == 0:
        return (0, 0, 0, 0, 0)
    first_nonzero_row = r0 if r0 else (r1 if r1 else (r2 if r2 else (r3 if r3 else r4)))
    best = None
    u = first_nonzero_row
    mask64 = 0xFFFFFFFFFFFFFFFF
    while u:
        lsb = u & -u
        sh = lsb.bit_length() - 1
        u ^= lsb
        if sh == 0:
            cand = (r0, r1, r2, r3, r4)
        else:
            rsh = 64 - sh
            cand = (
                (r0 >> sh) | ((r0 << rsh) & mask64),
                (r1 >> sh) | ((r1 << rsh) & mask64),
                (r2 >> sh) | ((r2 << rsh) & mask64),
                (r3 >> sh) | ((r3 << rsh) & mask64),
                (r4 >> sh) | ((r4 << rsh) & mask64),
            )
        if best is None or cand < best:
            best = cand
    return best


def canonical_affine_T(T: tuple[int, ...]) -> tuple[int, ...]:
    """
    Tim dai dien chuan cua lop tuong duong afin t_i -> (k * t_i + c) mod 64 (k le)
    de phan nhom cac bo T co cung cau truc kernel (cung so trang thai 6-bit, 8-bit).
    """
    best = None
    for k in range(1, 64, 2):
        kT = [(k * x) & 63 for x in T]
        for x0 in kT:
            cand = tuple(sorted((x - x0) & 63 for x in kT))
            if best is None or cand < best:
                best = cand
    return best


def canonical_translation_T(T: tuple[int, ...]) -> tuple[int, ...]:
    """Chuan hoa tinh tien T theo (x - t) mod 64 (co dinh moc t0 = 0)."""
    return min(tuple(sorted((x - t) & 63 for x in T)) for t in T)


def canonical_mirror_T(T: tuple[int, ...]) -> tuple[int, ...]:
    """Chuan hoa guong T <-> (-T) mod 64 ket hop tinh tien."""
    return min(
        canonical_translation_T(T),
        canonical_translation_T(tuple((-x) & 63 for x in T)),
    )


def canonical_mirror_sT(s_val: int, T: tuple[int, ...]) -> tuple[int, tuple[int, ...]]:
    """Chuan hoa guong cap (s, T) <-> (-s, -T) mod 64 ket hop tinh tien."""
    return min(
        (s_val & 63, canonical_translation_T(T)),
        ((-s_val) & 63, canonical_translation_T(tuple((-x) & 63 for x in T))),
    )


def canonical_shift32_T(T: tuple[int, ...]) -> tuple[int, ...]:
    """Khu trung lap T va T + 32 (cho cung do lech tuong doi 2c mod 64 trong Step 4)."""
    return min(T, tuple(sorted((x + 32) & 63 for x in T)))


def min_dist_diag_to_01(T: tuple[int, ...], r: int = 1) -> int:
    """Khoang cach vong tron nho nhat tu 5 do lech duong cheo (2*t_i mod 64) toi {0, r}."""
    diag = {(2 * t) & 63 for t in T}
    return min(min((x - p) & 63, (p - x) & 63) for x in diag for p in (0, r & 63))


def min_dist_sums15_to_01(T: tuple[int, ...], r: int = 1) -> int:
    """Khoang cach vong tron nho nhat tu 15 tong (t_i + t_j mod 64) toi {0, r}."""
    sums15 = {(T[i] + T[j]) & 63 for i in range(5) for j in range(i, 5)}
    return min(min((x - p) & 63, (p - x) & 63) for x in sums15 for p in (0, r & 63))


def stcpm_apply(rows: tuple[int, ...], u: int, r: int, s: int, T: tuple[int, ...]) -> tuple[int, ...]:
    """
    Ap dung bo tron chan le cot sinh doi doi xung STCPM:
        P = sum(A_k),                  Q = sum(A_k <<< t_k)
        E = P + (P <<< r),             F = Q + (Q <<< s)
        B_i = A_i + ((E + (F <<< t_i)) <<< u),   voi i = 0..4
    """
    P = rows[0] ^ rows[1] ^ rows[2] ^ rows[3] ^ rows[4]
    E = P ^ rotl64(P, r)
    Q = 0
    for k in range(5):
        Q ^= rotl64(rows[k], T[k])
    F = Q ^ rotl64(Q, s)
    return tuple(rows[i] ^ rotl64(E ^ rotl64(F, T[i]), u) for i in range(5))


# ==============================================================================
# BUOC 1: PHAN LOP TUONG DUONG & TINH KHA NGHICH (DINH LY 7)
# ==============================================================================

def step1_generate_equivalence_space():
    """
    [BUOC 1 - DINH LY 7 & PHAN LOP TUONG DUONG THU TU HANG]
    - Dinh ly 7 (kha nghich khi m = 5 le, n = 64): (r + s) mod 2 = 1.
      Co dinh r = 1 va chon s chan.
    - Dinh ly 9 (s != 0) va loai s = 32 (vi s = 32 tao trang thai 4-bit
      trong kernel do F = Q + (Q <<< 32) = 0).
    - Phan lop thu tu hang: sap xep 0 <= t0 < t1 < t2 < t3 < t4 < 64.
      Giam khong gian tim kiem 7 tham so tu 64^7 = 2^42 xuong ~ 2^28.
    """
    triples_list = []
    start_idx = [0] * 65
    for a in range(64):
        start_idx[a] = len(triples_list)
        for b in range(a + 1, 64):
            for c in range(b + 1, 64):
                triples_list.append((a, b, c))
    start_idx[64] = len(triples_list)

    triples = np.array(triples_list, dtype=np.uint64)
    even_s = np.array([sv for sv in range(2, 64, 2) if sv != 32], dtype=np.uint64)
    return triples, start_idx, even_s


# ==============================================================================
# BUOC 2: LOC THEO CAC DIEU KIEN LY THUYET (BO DE 1-3, DINH LY 9, DINH LY 1)
# ==============================================================================

def step2_theoretical_filter(triples: np.ndarray, start_idx: list[int], even_s: np.ndarray):
    """
    [BUOC 2 - BO DE 1, 2, 3, DINH LY 9 VA DINH LY 1 (PHAN KHONG CHUA u)]
    Loc toan bo C(64, 5) = 7.624.512 bo T = (t0..t4) va 30 gia tri s chan:
      1. Bo de 1 (loai trang thai 2-bit/4-bit trong kernel):
            t_i != t_j (mod 32) voi moi i < j.
      2. Bo de 2 (loai trang thai 4-bit trong kernel):
            2*t_i != t_j + t_k (mod 64) voi moi i, j, k doi mot khac nhau.
      3. Bo de 3 (loai trang thai 4-bit trong kernel):
            t_i + t_j != t_k + t_l (mod 64) voi moi i, j, k, l doi mot khac nhau.
      4. Dinh ly 9 (so nhanh trang thai 1-bit >= 4m - 3 = 17):
            r, s != 0 va cac t_i phan biet.
      5. Dinh ly 1 (phan khong chua u - dam bao moi hang/cot ma tran L co 21 bit 1):
            t_i + t_j != 0, 1 (mod 64) va t_i + t_j + s != 0, 1 (mod 64).
    """
    T2_all, T3_all, T4_all = triples[:, 0], triples[:, 1], triples[:, 2]
    one = np.uint64(1)

    # Tien tinh mat na Bo de 1 (mod 32) cho bo 3 (t2, t3, t4)
    m32_2 = one << (T2_all & np.uint64(31))
    m32_3 = one << (T3_all & np.uint64(31))
    m32_4 = one << (T4_all & np.uint64(31))
    ok_L1_234 = ((m32_2 & m32_3) == 0) & (((m32_2 | m32_3) & m32_4) == 0)
    m32_234 = m32_2 | m32_3 | m32_4

    # Mat na cam cua tung gia tri s theo Dinh ly 1: t_i + t_j != (-s), (1 - s) mod 64
    s_forb_masks = (one << ((np.uint64(64) - even_s) & np.uint64(63))) | (
        one << ((np.uint64(65) - even_s) & np.uint64(63))
    )

    T_chunks = []
    S15_chunks = []
    smat_chunks = []

    cnt_L1 = 0
    cnt_L123 = 0
    cnt_th1_T = 0
    cnt_th1_Ts = 0

    for t0 in range(60):
        u0 = np.uint64(t0)
        m32_0 = one << np.uint64(t0 & 31)
        d0 = one << np.uint64((2 * t0) & 63)

        for t1 in range(t0 + 1, 61):
            st = start_idx[t1 + 1]
            m32_1 = one << np.uint64(t1 & 31)
            if m32_0 & m32_1:
                continue
            m32_01 = m32_0 | m32_1

            # Loc Bo de 1 cho toan bo 5 phan tu
            ok1 = ok_L1_234[st:] & ((m32_234[st:] & m32_01) == 0)
            idx1 = np.nonzero(ok1)[0]
            if idx1.size == 0:
                continue
            cnt_L1 += idx1.size

            t2 = T2_all[st:][idx1]
            t3 = T3_all[st:][idx1]
            t4 = T4_all[st:][idx1]
            u1 = np.uint64(t1)

            # Mat na 5 tong gap doi: 2*t_i mod 64
            d1 = one << np.uint64((2 * t1) & 63)
            mask_double = (
                d0
                | d1
                | (one << ((t2 << one) & np.uint64(63)))
                | (one << ((t3 << one) & np.uint64(63)))
                | (one << ((t4 << one) & np.uint64(63)))
            )

            # 10 tong cap phan biet: (t_i + t_j) mod 64 voi i < j
            b01 = one << np.uint64((t0 + t1) & 63)
            b02 = one << ((u0 + t2) & np.uint64(63))
            b03 = one << ((u0 + t3) & np.uint64(63))
            b04 = one << ((u0 + t4) & np.uint64(63))
            b12 = one << ((u1 + t2) & np.uint64(63))
            b13 = one << ((u1 + t3) & np.uint64(63))
            b14 = one << ((u1 + t4) & np.uint64(63))
            b23 = one << ((t2 + t3) & np.uint64(63))
            b24 = one << ((t2 + t4) & np.uint64(63))
            b34 = one << ((t3 + t4) & np.uint64(63))

            mp = np.full(t2.shape, b01, dtype=np.uint64)
            coll = np.zeros(t2.shape, dtype=np.uint64)
            for b in (b02, b03, b04, b12, b13, b14, b23, b24, b34):
                coll |= mp & b
                mp |= b

            # Bo de 2: (mp & mask_double) == 0  |  Bo de 3: coll == 0
            ok_L23 = ((mp & mask_double) == 0) & (coll == 0)
            if not np.any(ok_L23):
                continue
            cnt_L123 += int(np.count_nonzero(ok_L23))

            # Dinh ly 1 cho T: tap 15 tong S15 = {t_i + t_j} khong chua 0 (bit 0) va 1 (bit 1)
            mask_S15 = mp[ok_L23] | mask_double[ok_L23]
            ok_th1T = (mask_S15 & np.uint64(3)) == 0
            if not np.any(ok_th1T):
                continue

            t2_v = t2[ok_L23][ok_th1T]
            t3_v = t3[ok_L23][ok_th1T]
            t4_v = t4[ok_L23][ok_th1T]
            S15_v = mask_S15[ok_th1T]
            n_v = S15_v.size
            cnt_th1_T += n_v

            # Dinh ly 1 cho s: (S15 & s_forb_mask) == 0
            valid_s_mat = (S15_v[:, None] & s_forb_masks[None, :]) == 0
            cnt_th1_Ts += int(np.count_nonzero(valid_s_mat))

            block_T = np.empty((n_v, 5), dtype=np.uint8)
            block_T[:, 0] = t0
            block_T[:, 1] = t1
            block_T[:, 2] = t2_v
            block_T[:, 3] = t3_v
            block_T[:, 4] = t4_v
            T_chunks.append(block_T)
            S15_chunks.append(S15_v)
            smat_chunks.append(valid_s_mat)

    T_valid = np.vstack(T_chunks)
    S15_valid = np.concatenate(S15_chunks)
    valid_s_all = np.vstack(smat_chunks)
    stats = {
        "total_T_step1": 7_624_512,
        "after_lemma1": cnt_L1,
        "after_lemma123": cnt_L123,
        "after_thm1_T": cnt_th1_T,
        "after_thm1_Ts": cnt_th1_Ts,
    }
    return T_valid, S15_valid, valid_s_all, stats


# ==============================================================================
# BUOC 3a: DEM TRANG THAI 6-BIT TRONG KERNEL (DA TAP 3 PHAN TU)
# ==============================================================================

def step3a_filter_6bit_kernel(
    T_valid: np.ndarray,
    S15_valid: np.ndarray,
    valid_s_all: np.ndarray,
    even_s: np.ndarray,
):
    """
    [BUOC 3a - LOC THUC NGHIEM TRANG THAI 6-BIT TRONG KERNEL (P = 0, Q = 0)]
    - Luon co 10 trang thai xoay bat kha khang (Vortices).
    - Cac trang thai 6-bit phu sinh ra tu va cham giua 35 tong 3 phan tu (t_i + t_j + t_k) mod 64.
    - Cuc tieu toan cuc = 11 trang thai 6-bit <=> dung 1 va cham dang Type B:
          2*t_a + t_b = 3*t_c (mod 64).
    - Bo sung loai cac bo co trang thai 2-bit ngoai kernel xau: |t_j - t_i| != r (= 1), s.
    """
    one = np.uint64(1)
    n_all = T_valid.shape[0]
    T_u64 = T_valid.astype(np.uint64)

    ms3 = list(combinations_with_replacement(range(5), 3))
    typeB_rels = [
        (a, b, c)
        for a in range(5)
        for b in range(5)
        if b != a
        for c in range(5)
        if c != a and c != b
    ]

    batch_size = 200_000
    cnt_10 = 0
    cnt_11_all = 0
    cand_11_clean: list[tuple[tuple[int, ...], int, list[int]]] = []

    for start in range(0, n_all, batch_size):
        end = min(start + batch_size, n_all)
        Tb = T_u64[start:end]
        nv = end - start

        m35 = np.zeros(nv, dtype=np.uint64)
        n_coll35 = np.zeros(nv, dtype=np.uint8)
        for i, j, k in ms3:
            bit = one << ((Tb[:, i] + Tb[:, j] + Tb[:, k]) & np.uint64(63))
            n_coll35 += ((m35 & bit) != 0).astype(np.uint8)
            m35 |= bit

        cnt_10 += int(np.count_nonzero(n_coll35 == 0))

        idx11 = np.nonzero(n_coll35 == 1)[0]
        if idx11.size == 0:
            continue

        Tc = Tb[idx11]
        is_typeB = np.zeros(idx11.size, dtype=bool)
        for a, b, c in typeB_rels:
            is_typeB |= (((Tc[:, a] << one) + Tc[:, b] - np.uint64(3) * Tc[:, c]) & np.uint64(63)) == 0

        for li in np.nonzero(is_typeB)[0]:
            gi = start + int(idx11[li])
            cnt_11_all += 1
            T_tup = tuple(int(x) for x in T_valid[gi])
            dists = {
                min((T_tup[j] - T_tup[i]) & 63, (T_tup[i] - T_tup[j]) & 63)
                for i in range(5)
                for j in range(i + 1, 5)
            }
            if 1 in dists:
                continue
            s_list = [
                int(even_s[si])
                for si in np.nonzero(valid_s_all[gi])[0]
                if min(int(even_s[si]), 64 - int(even_s[si])) not in dists
            ]
            if s_list:
                cand_11_clean.append((T_tup, int(S15_valid[gi]), s_list))

    stats_3a = {
        "count_10_6bit": cnt_10,
        "total_T_11_6bit": cnt_11_all,
        "clean_T_11": len(cand_11_clean),
        "clean_Ts_11": sum(len(x[2]) for x in cand_11_clean),
    }
    return cand_11_clean, stats_3a


# ==============================================================================
# BUOC 3b: DEM TRANG THAI 8-BIT TRONG KERNEL (BO DE 3 + MEET-IN-THE-MIDDLE)
# ==============================================================================

def count_8bit_kernel(T: tuple[int, ...]) -> int:
    """
    Dem chinh xac so trang thai 8-bit trong kernel (P = 0, Q = 0) cua bo T
    bang Meet-in-the-Middle (tach 2 nua chu trinh 2 buoc) + chuan hoa dich vong.
    """
    pairs = [(a, b) for a in range(5) for b in range(5) if a != b]
    diffs = [(T[b] - T[a]) & 63 for a, b in pairs]

    sum2_all: list[list[tuple[int, int, int, int, int, int, int]]] = [[] for _ in range(64)]
    for p1, (a1, b1) in enumerate(pairs):
        d1 = diffs[p1]
        tb1 = T[b1]
        for p2, (a2, b2) in enumerate(pairs):
            c2 = (tb1 - T[a2]) & 63
            sum2_all[(d1 + diffs[p2]) & 63].append((p1, p2, a1, b1, a2, b2, c2))

    seen8: set[tuple[int, ...]] = set()
    for s_val in range(64):
        list1 = sum2_all[s_val]
        if not list1:
            continue
        list2 = sum2_all[(-s_val) & 63]
        if not list2:
            continue
        for p1, p2, a1, b1, a2, b2, c2 in list1:
            if p1 > p2:
                continue
            tb2 = T[b2]
            b2_mask = 1 << c2
            for p3, p4, a3, b3, a4, b4, _ in list2:
                if p1 > p3 or p1 > p4:
                    continue
                c3 = (c2 + tb2 - T[a3]) & 63
                c4 = (c3 + T[b3] - T[a4]) & 63
                rows = [0, 0, 0, 0, 0]
                rows[a1] ^= 1
                rows[b1] ^= 1
                rows[a2] ^= b2_mask
                rows[b2] ^= b2_mask
                m3 = 1 << c3
                rows[a3] ^= m3
                rows[b3] ^= m3
                m4 = 1 << c4
                rows[a4] ^= m4
                rows[b4] ^= m4
                if (
                    rows[0].bit_count()
                    + rows[1].bit_count()
                    + rows[2].bit_count()
                    + rows[3].bit_count()
                    + rows[4].bit_count()
                    == 8
                ):
                    seen8.add(canonical_state(rows))
    return len(seen8)


def _worker_8bit(chunk: list[tuple[int, ...]]) -> list[tuple[tuple[int, ...], int]]:
    return [(T, count_8bit_kernel(T)) for T in chunk]


def step3b_filter_8bit_kernel(cand_11_clean: list[tuple[tuple[int, ...], int, list[int]]], n_workers: int):
    """Dieu phoi dem trang thai 8-bit trong kernel song song da tien trinh (dung bat bien tinh tien)."""
    T_only = [x[0] for x in cand_11_clean]
    rep_by_tr: dict[tuple[int, ...], tuple[int, ...]] = {}
    for T in T_only:
        tr = canonical_translation_T(T)
        if tr not in rep_by_tr:
            rep_by_tr[tr] = T

    reps = list(rep_by_tr.values())
    chunk_size = max(1, (len(reps) + n_workers * 4 - 1) // (n_workers * 4))
    chunks = [reps[i : i + chunk_size] for i in range(0, len(reps), chunk_size)]

    n8_by_tr: dict[tuple[int, ...], int] = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res_chunk in ex.map(_worker_8bit, chunks):
            for rep_T, n8 in res_chunk:
                n8_by_tr[canonical_translation_T(rep_T)] = n8

    return [(n8_by_tr[canonical_translation_T(T)], T) for T in T_only]


# ==============================================================================
# BUOC 3c: DEM CHINH XAC 100% TRANG THAI 4-BIT GAN KERNEL (DINH LY 8)
# ==============================================================================

def _worker_4bit_exact(chunk: list[tuple[tuple[int, ...], list[int]]]) -> list[tuple[int, tuple[int, ...], int]]:
    """
    [BUOC 3c - DINH LY 8: DEM TRANG THAI 4-BIT GAN KERNEL]
    Dem moi lop trang thai 4-bit co (Q = 0, wb(E) = 2) hoac (P = 0, wb(F) = 2)
    (cho trong so ra = 14), bao gom day du ca Dang 1 (wb = 2) va Dang 2 (wb = 4).
    """
    upairs = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    out = []

    for T, s_list in chunk:
        # Nhanh 1: Q = 0, wb(E) = 2 (khong phu thuoc s)
        seen_q0: set[tuple[int, ...]] = set()
        for a1, b1 in upairs:
            ta1, tb1 = T[a1], T[b1]
            c_a1 = (-ta1) & 63
            c_b1 = (-tb1) & 63
            dist1 = min((tb1 - ta1) & 63, (ta1 - tb1) & 63)
            for a2, b2 in upairs:
                ta2, tb2 = T[a2], T[b2]
                dist2 = min((tb2 - ta2) & 63, (ta2 - tb2) & 63)

                cand_d = {
                    (ta2 - ta1) & 63,
                    (ta2 - tb1) & 63,
                    (tb2 - ta1) & 63,
                    (tb2 - tb1) & 63,
                }
                if dist1 <= 3 and dist2 <= 3:
                    for off in (-3, -2, -1, 1, 2, 3):
                        cand_d.add((c_a1 + off + ta2) & 63)
                        cand_d.add((c_b1 + off + ta2) & 63)

                for d in cand_d:
                    rows = [0, 0, 0, 0, 0]
                    rows[a1] ^= 1 << c_a1
                    rows[b1] ^= 1 << c_b1
                    rows[a2] ^= 1 << ((d - ta2) & 63)
                    rows[b2] ^= 1 << ((d - tb2) & 63)
                    if (
                        rows[0].bit_count()
                        + rows[1].bit_count()
                        + rows[2].bit_count()
                        + rows[3].bit_count()
                        + rows[4].bit_count()
                        != 4
                    ):
                        continue
                    P = rows[0] ^ rows[1] ^ rows[2] ^ rows[3] ^ rows[4]
                    if (P ^ rotl64(P, 1)).bit_count() == 2:
                        seen_q0.add(canonical_state(rows))
        n_q0 = len(seen_q0)

        # Nhanh 2: P = 0, wb(F) = 2 (Dang 1: wb(Q) = 2)
        seen_p0_d1: set[tuple[int, ...]] = set()
        q_dist_count = [0] * 64
        for a1, b1 in upairs:
            for a2, b2 in upairs:
                for x1, x2 in ((a1, a2), (a1, b2), (b1, a2), (b1, b2)):
                    c2 = (T[x1] - T[x2]) & 63
                    rows = [0, 0, 0, 0, 0]
                    rows[a1] ^= 1
                    rows[b1] ^= 1
                    rows[a2] ^= 1 << c2
                    rows[b2] ^= 1 << c2
                    if (
                        rows[0].bit_count()
                        + rows[1].bit_count()
                        + rows[2].bit_count()
                        + rows[3].bit_count()
                        + rows[4].bit_count()
                        != 4
                    ):
                        continue
                    Q = 0
                    for i in range(5):
                        Q ^= rotl64(rows[i], T[i])
                    if Q.bit_count() == 2:
                        st = canonical_state(rows)
                        if st not in seen_p0_d1:
                            seen_p0_d1.add(st)
                            lsb1 = Q & -Q
                            p1 = lsb1.bit_length() - 1
                            p2 = (Q ^ lsb1).bit_length() - 1
                            dist = (p2 - p1) & 63
                            q_dist_count[dist] += 1
                            if dist != 32:
                                q_dist_count[64 - dist] += 1

        # Nhanh 2 (Dang 2: wb(Q) = 4 tao cap so cong cong sai s)
        for sv in s_list:
            allowed_d = {
                sv & 63,
                (2 * sv) & 63,
                (3 * sv) & 63,
                (-sv) & 63,
                (-2 * sv) & 63,
                (-3 * sv) & 63,
            }
            seen_p0_d2: set[tuple[int, ...]] = set()
            valid_pairs_s = [
                (a, b) for a, b in upairs if ((T[b] - T[a]) & 63) in allowed_d
            ]
            if valid_pairs_s:
                for a1, b1 in valid_pairs_s:
                    ta1 = T[a1]
                    for a2, b2 in valid_pairs_s:
                        ta2 = T[a2]
                        for k in (-3, -2, -1, 1, 2, 3):
                            c2 = (ta1 + k * sv - ta2) & 63
                            rows = [0, 0, 0, 0, 0]
                            rows[a1] ^= 1
                            rows[b1] ^= 1
                            rows[a2] ^= 1 << c2
                            rows[b2] ^= 1 << c2
                            if (
                                rows[0].bit_count()
                                + rows[1].bit_count()
                                + rows[2].bit_count()
                                + rows[3].bit_count()
                                + rows[4].bit_count()
                                != 4
                            ):
                                continue
                            Q = 0
                            for i in range(5):
                                Q ^= rotl64(rows[i], T[i])
                            if Q.bit_count() == 4 and (Q ^ rotl64(Q, sv)).bit_count() == 2:
                                seen_p0_d2.add(canonical_state(rows))

            out.append((n_q0 + q_dist_count[sv] + len(seen_p0_d2), T, sv))
    return out


def step3c_filter_4bit_near_kernel(
    items_4bit: list[tuple[tuple[int, ...], list[int]]],
    n_workers: int,
) -> list[tuple[int, tuple[int, ...], int]]:
    """Dieu phoi dem trang thai 4-bit gan kernel song song da tien trinh (dung bat bien tinh tien)."""
    s_union_by_tr: dict[tuple[int, ...], set[int]] = {}
    for T, s_list in items_4bit:
        tr = canonical_translation_T(T)
        s_union_by_tr.setdefault(tr, set()).update(s_list)

    unique_items = [(tr, sorted(sv_set)) for tr, sv_set in sorted(s_union_by_tr.items())]
    c4_size = max(1, (len(unique_items) + n_workers * 4 - 1) // (n_workers * 4))
    chunks_4 = [unique_items[i : i + c4_size] for i in range(0, len(unique_items), c4_size)]

    n4_cache: dict[tuple[tuple[int, ...], int], int] = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res_chunk in ex.map(_worker_4bit_exact, chunks_4):
            for n4, tr, sv in res_chunk:
                n4_cache[(tr, sv)] = n4

    results_4bit: list[tuple[int, tuple[int, ...], int]] = []
    for T, s_list in items_4bit:
        tr = canonical_translation_T(T)
        for sv in s_list:
            results_4bit.append((n4_cache[(tr, sv)], T, sv))
    return results_4bit


# ==============================================================================
# BUOC 4: LOC THAM SO u (DINH LY 1 + PHAN TAN COT 4-BIT & 6-BIT NGOAI KERNEL)
# ==============================================================================

def enumerate_4bit_near_kernel(T: tuple[int, ...], s: int, r: int = 1) -> list[tuple[int, ...]]:
    """Liet ke day du cac lop trang thai 4-bit gan kernel de kiem tra tham so u."""
    upairs = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    seen4: set[tuple[int, ...]] = set()

    for a1, b1 in upairs:
        for a2, b2 in upairs:
            for c2 in range(64):
                rows = [0, 0, 0, 0, 0]
                rows[a1] ^= 1
                rows[b1] ^= 1
                rows[a2] ^= 1 << c2
                rows[b2] ^= 1 << c2
                if sum(row.bit_count() for row in rows) != 4:
                    continue
                Q = 0
                for i in range(5):
                    Q ^= rotl64(rows[i], T[i])
                if (Q ^ rotl64(Q, s)).bit_count() == 2:
                    seen4.add(canonical_state(rows))

    for a1, b1 in upairs:
        for a2, b2 in upairs:
            for d in range(64):
                rows = [0, 0, 0, 0, 0]
                rows[a1] ^= 1 << ((-T[a1]) & 63)
                rows[b1] ^= 1 << ((-T[b1]) & 63)
                rows[a2] ^= 1 << ((d - T[a2]) & 63)
                rows[b2] ^= 1 << ((d - T[b2]) & 63)
                if sum(row.bit_count() for row in rows) != 4:
                    continue
                P = rows[0] ^ rows[1] ^ rows[2] ^ rows[3] ^ rows[4]
                if (P ^ rotl64(P, r)).bit_count() == 2:
                    seen4.add(canonical_state(rows))

    return sorted(seen4)


def enumerate_6bit_near_kernel(T: tuple[int, ...], s: int, r: int = 1) -> list[tuple[int, ...]]:
    """Liet ke cac lop trang thai 6-bit ngoai kernel co (E=0, wb(F)=2) hoac (wb(E)=2, F=0)."""
    pairs = [(a, b) for a in range(5) for b in range(5) if a != b]
    seen6: set[tuple[int, ...]] = set()

    for a1, b1 in pairs:
        for a2, b2 in pairs:
            c2 = (T[b1] - T[a2]) & 63
            for a3, b3 in pairs:
                c3 = (c2 + T[b2] - T[a3]) & 63
                diff = ((c3 + T[b3]) - T[a1]) & 63
                if diff != s and diff != (64 - s):
                    continue
                rows = [0, 0, 0, 0, 0]
                rows[a1] ^= 1
                rows[b1] ^= 1
                rows[a2] ^= 1 << c2
                rows[b2] ^= 1 << c2
                rows[a3] ^= 1 << c3
                rows[b3] ^= 1 << c3
                if sum(row.bit_count() for row in rows) == 6:
                    seen6.add(canonical_state(rows))

    for a1, b1 in pairs:
        for a2, b2 in pairs:
            q2 = (T[a2] - T[b1]) & 63
            for a3, b3 in pairs:
                q3 = (q2 + T[a3] - T[b2]) & 63
                diff = ((q3 - T[b3]) - (-T[a1])) & 63
                if diff != r and diff != (64 - r):
                    continue
                rows = [0, 0, 0, 0, 0]
                rows[a1] ^= 1 << ((-T[a1]) & 63)
                rows[b1] ^= 1 << ((-T[b1]) & 63)
                rows[a2] ^= 1 << ((q2 - T[a2]) & 63)
                rows[b2] ^= 1 << ((q2 - T[b2]) & 63)
                rows[a3] ^= 1 << ((q3 - T[a3]) & 63)
                rows[b3] ^= 1 << ((q3 - T[b3]) & 63)
                if sum(row.bit_count() for row in rows) == 6:
                    seen6.add(canonical_state(rows))

    return sorted(seen6)


def step4_filter_param_u(T: tuple[int, ...], s: int, s15_mask: int, r: int = 1):
    """
    [BUOC 4 - DINH LY 1 (PHAN CHUA u) VA LOC THUC NGHIEM CHO u]
      1. Dinh ly 1: u != 0, u + r != 0, u + t_i + t_j != 0, u + t_i + t_j + s != 0 (mod 64).
      2. Loc tren trang thai 4-bit gan kernel: giu cac u khong triet tieu bit (wb_ra >= 14).
      3. Cham diem toi da hoa so cot phan tan tren trang thai 4-bit va 6-bit ngoai kernel.
    """
    bad_u = (1 << 0) | (1 << ((64 - r) & 63))
    for x in range(64):
        if (s15_mask >> x) & 1:
            bad_u |= 1 << ((64 - x) & 63)
            bad_u |= 1 << ((64 - ((x + s) & 63)) & 63)
    valid_u = [u for u in range(64) if not ((bad_u >> u) & 1)]

    st4 = enumerate_4bit_near_kernel(T, s, r)
    u_pass_4bit = []
    for u in valid_u:
        ok_u = True
        for st in st4:
            out = stcpm_apply(st, u, r, s, T)
            if sum(row.bit_count() for row in out) < 14:
                ok_u = False
                break
        if ok_u:
            u_pass_4bit.append(u)

    st6 = enumerate_6bit_near_kernel(T, s, r)
    u_scores = []
    for u in u_pass_4bit:
        min_wb_out6 = 999
        total_out_cols6 = 0
        for st in st6:
            out = stcpm_apply(st, u, r, s, T)
            wb_out = sum(row.bit_count() for row in out)
            if wb_out < min_wb_out6:
                min_wb_out6 = wb_out
            total_out_cols6 += (out[0] | out[1] | out[2] | out[3] | out[4]).bit_count()
        total_out_cols4 = sum(
            (out[0] | out[1] | out[2] | out[3] | out[4]).bit_count()
            for st in st4
            for out in [stcpm_apply(st, u, r, s, T)]
        )
        u_scores.append((min_wb_out6, total_out_cols4, total_out_cols6, u))
    u_scores.sort(reverse=True)
    return valid_u, u_pass_4bit, len(st4), len(st6), u_scores


def _worker_step4(
    chunk: list[tuple[tuple[int, ...], int, int]],
) -> list[tuple[tuple[int, ...], int, list[int], list[int], int, int, list[tuple[int, int, int, int]]]]:
    out = []
    for T_tup, sv, s15_mask in chunk:
        valid_u, u_pass4, n_st4, n_st6, u_scores = step4_filter_param_u(T_tup, sv, s15_mask, r=1)
        out.append((T_tup, sv, valid_u, u_pass4, n_st4, n_st6, u_scores))
    return out


def step4_search_all_u(
    cands: list[tuple[tuple[int, ...], int, int]],
    n_workers: int,
) -> list[tuple[tuple[int, ...], int, list[int], list[int], int, int, list[tuple[int, int, int, int]]]]:
    """Danh gia vet can Buoc 4 cho toan bo cac bo (1, s, T) toi uu tu Buoc 3c."""
    if not cands:
        return []
    chunk_size = max(1, (len(cands) + n_workers * 4 - 1) // (n_workers * 4))
    chunks = [cands[i : i + chunk_size] for i in range(0, len(cands), chunk_size)]
    results = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res_chunk in ex.map(_worker_step4, chunks):
            results.extend(res_chunk)
    return results


# ==============================================================================
# HAM CHINH: CHAY TUAN TU 4 BUOC & LUU KET QUA TUNG BUOC
# ==============================================================================

def main() -> None:
    t0_wall = time.perf_counter()
    out_dir = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "results",
        "R_theta",
    )
    os.makedirs(out_dir, exist_ok=True)
    n_workers = max(1, os.cpu_count() or 4)

    print("=" * 94, flush=True)
    print("  TIM KIEM BO THAM SO R_theta = (u, r, s, t0..t4) CHO BO TRON STCPM 5x64 BIT (GASTON-S)", flush=True)
    print("=" * 94, flush=True)

    # BUOC 1 & BUOC 2: LOC LY THUYET
    print("\n[BUOC 1] Phan lop tuong duong & Dinh ly 7 (r = 1, s chan != 0, 32; t0 < t1 < t2 < t3 < t4)...", flush=True)
    triples, start_idx, even_s = step1_generate_equivalence_space()
    print("  -> Khong gian 5-bo T tang dan : C(64, 5) = 7,624,512 bo", flush=True)
    print(
        f"  -> Khong gian 7-bo (1, s, T)  : 7,624,512 x {len(even_s)} = {7_624_512 * len(even_s):,} "
        f"(xap xi 2^{math.log2(7_624_512 * len(even_s)):.2f})",
        flush=True,
    )

    print("\n[BUOC 2] Loc ly thuyet (Bo de 1-3, Dinh ly 9, Dinh ly 1)...", flush=True)
    t_b2 = time.perf_counter()
    T_valid, S15_valid, valid_s_all, st2 = step2_theoretical_filter(triples, start_idx, even_s)
    print(f"  -> Hoan tat Buoc 2 trong {time.perf_counter() - t_b2:.2f} giay!", flush=True)
    print(f"     * Sau Bo de 1 (t_i != t_j mod 32)       : {st2['after_lemma1']:,} bo T", flush=True)
    print(f"     * Sau Bo de 1 + 2 + 3                   : {st2['after_lemma123']:,} bo T", flush=True)
    print(f"     * Sau Dinh ly 1 (phan cho T)            : {st2['after_thm1_T']:,} bo T", flush=True)
    print(
        f"     * Sau Dinh ly 1 (ca T va s != 0, 32)    : {st2['after_thm1_Ts']:,} bo (1, s, T) "
        f"(xap xi 2^{math.log2(st2['after_thm1_Ts']):.2f})",
        flush=True,
    )

    # BUOC 3a: LOC 6-BIT TRONG KERNEL
    print("\n[BUOC 3a] Loc thuc nghiem trang thai 6-bit trong kernel (da tap 3 phan tu)...", flush=True)
    t_b3a = time.perf_counter()
    cand_11_clean, st3a = step3a_filter_6bit_kernel(T_valid, S15_valid, valid_s_all, even_s)
    print(f"  -> Hoan tat Buoc 3a trong {time.perf_counter() - t_b3a:.2f} giay!", flush=True)
    print(
        f"     * So bo T chi co 10 trang thai 6-bit    : {st3a['count_10_6bit']} "
        f"(=> cuc tieu toan cuc = 11!)",
        flush=True,
    )
    print(f"     * Tong bo T dat 11 trang thai 6-bit     : {st3a['total_T_11_6bit']:,} bo T", flush=True)
    print(
        f"     * Sau loai 2-bit xau (|ti - tj| != r, s): {st3a['clean_T_11']:,} bo T "
        f"({st3a['clean_Ts_11']:,} bo (1, s, T))",
        flush=True,
    )

    file_3a = os.path.join(out_dir, "step3a_kernel_6bit.txt")
    with open(file_3a, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# Danh sach day du {len(cand_11_clean)} bo T dat 11 trang thai 6-bit trong kernel (sach 2-bit)\n")
        for idx, (T_tup, _, s_list) in enumerate(cand_11_clean, 1):
            f.write(f"{idx:4d}. T = {T_tup} | so s = {len(s_list):2d} | s = {s_list}\n")

    print(
        f"  -> Hien thi 10 bo dau (day du luu tai {os.path.basename(file_3a)}):",
        flush=True,
    )
    for idx, (T_tup, _, s_list) in enumerate(cand_11_clean[:10], 1):
        print(f"     {idx:2d}. T = {T_tup} | s hop le ({len(s_list):2d}): {s_list}", flush=True)

    # BUOC 3b: LOC 8-BIT TRONG KERNEL
    print(
        f"\n[BUOC 3b] Loc thuc nghiem trang thai 8-bit trong kernel "
        f"(Bo de 3 + Meet-in-the-Middle, {n_workers} luong CPU)...",
        flush=True,
    )
    t_b3b = time.perf_counter()
    results_8bit = step3b_filter_8bit_kernel(cand_11_clean, n_workers)
    meta_map = {x[0]: (x[1], x[2]) for x in cand_11_clean}
    n8_map = {T: n8 for n8, T in results_8bit}
    by_n8: dict[int, list[tuple[int, ...]]] = {}
    aff_by_n8: dict[int, set[tuple[int, ...]]] = {}
    for n8, T in results_8bit:
        by_n8.setdefault(n8, []).append(T)
        aff_by_n8.setdefault(n8, set()).add(canonical_affine_T(T))

    print(f"  -> Hoan tat Buoc 3b trong {time.perf_counter() - t_b3b:.2f} giay!", flush=True)
    print("  -> Cac muc so trang thai 8-bit trong kernel (phan theo lop tuong duong afin):", flush=True)

    file_3b = os.path.join(out_dir, "step3b_kernel_8bit.txt")
    with open(file_3b, "w", encoding="utf-8", newline="\n") as f:
        for n8_val in sorted(by_n8):
            T_list = by_n8[n8_val]
            by_tr: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
            for T_tup in T_list:
                by_tr.setdefault(canonical_translation_T(T_tup), []).append(T_tup)

            mir_groups: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
            for tr in sorted(by_tr):
                mir_groups.setdefault(canonical_mirror_T(tr), []).append(tr)

            n_tr = len(by_tr)
            n_mir = len(mir_groups)
            reps = sorted(aff_by_n8[n8_val])
            print(
                f"     * n8 = {n8_val:3d} : {n_tr:2d} lop tinh tien ({n_mir:2d} cap guong, {len(T_list):4d} bo T) "
                f"| Dai dien afin: {reps}",
                flush=True,
            )
            f.write(
                f"\n=== Lop n8 = {n8_val} ({n_tr} lop tinh tien | {n_mir} cap guong | tong {len(T_list)} bo T) "
                f"| Dai dien afin: {reps} ===\n"
            )

            idx_3b = 0
            for mir_rep in sorted(mir_groups):
                trs = sorted(mir_groups[mir_rep])
                for pos, tr in enumerate(trs):
                    idx_3b += 1
                    shifts = by_tr[tr]
                    best_rep = max(shifts, key=lambda x: (len(meta_map[x][1]), tuple(-v for v in x)))
                    s_union = sorted({sv for x in shifts for sv in meta_map[x][1]})
                    tag = "[goc]" if pos == 0 else "[guong]"
                    f.write(
                        f"{idx_3b:3d}. {tag:7s} T_goc = {str(tr):20s} | {len(shifts):2d} dich +c "
                        f"| dai dien = {str(best_rep):20s} | s = {s_union}\n"
                    )

    # BUOC 3c: LOC 4-BIT GAN KERNEL
    print(
        "\n[BUOC 3c] Loc thuc nghiem trang thai 4-bit gan kernel "
        "(Dinh ly 8, day du Dang 1 & Dang 2)...",
        flush=True,
    )
    t_b3c = time.perf_counter()
    top_T_list = [T for n8, T in results_8bit if n8 <= 140]
    items_4bit = [(T, meta_map[T][1]) for T in top_T_list]
    results_4bit = step3c_filter_4bit_near_kernel(items_4bit, n_workers)
    print(f"  -> Hoan tat Buoc 3c trong {time.perf_counter() - t_b3c:.2f} giay!", flush=True)

    best_by_n8: dict[int, tuple[int, list[tuple[tuple[int, ...], int]]]] = {}
    file_3c = os.path.join(out_dir, "step3c_near_kernel_4bit.txt")
    with open(file_3c, "w", encoding="utf-8", newline="\n") as f:
        for n8_val in (137, 138, 140):
            sub = [(n4, T, sv) for n4, T, sv in results_4bit if n8_map[T] == n8_val]
            min4 = min(x[0] for x in sub)
            cands = sorted((T, sv) for n4, T, sv in sub if n4 == min4)
            best_by_n8[n8_val] = (min4, cands)

            tr_groups: dict[tuple[int, tuple[int, ...]], list[tuple[tuple[int, ...], int]]] = {}
            mir_st_groups: dict[tuple[int, tuple[int, ...]], list[tuple[int, tuple[int, ...]]]] = {}
            for T_tup, sv in cands:
                tr_key = (sv, canonical_translation_T(T_tup))
                tr_groups.setdefault(tr_key, []).append((T_tup, sv))
            for tr_key in sorted(tr_groups):
                sv, tr = tr_key
                mir_st_groups.setdefault(canonical_mirror_sT(sv, tr), []).append(tr_key)

            n_tr_4 = len(tr_groups)
            n_mir_4 = len(mir_st_groups)
            f.write(
                f"\n=== Lop n8 = {n8_val} | cuc tieu 4-bit = {min4} | {n_mir_4} bo goc "
                f"({n_tr_4} lop tinh tien, tong {len(cands)} cap (1, s, T)) ===\n"
            )
            f.write("[Tom tat cac bo goc & anh guong]\n")
            ordered_groups = sorted(
                (sorted(members, key=lambda x: (x[1], -x[0])) for members in mir_st_groups.values()),
                key=lambda grp: (grp[0][1], -grp[0][0]),
            )
            for g_idx, members in enumerate(ordered_groups, 1):
                sv0, tr0 = members[0]
                if len(members) == 2:
                    sv1, tr1 = members[1]
                    f.write(
                        f"  Bo goc #{g_idx}: (s = {sv0:2d}, T = {str(tr0):18s}) [{len(tr_groups[members[0]]):2d} dich +c] "
                        f"<-> guong: (s = {sv1:2d}, T = {str(tr1):18s}) [{len(tr_groups[members[1]]):2d} dich +c]\n"
                    )
                else:
                    f.write(
                        f"  Bo goc #{g_idx}: (s = {sv0:2d}, T = {str(tr0):18s}) [{len(tr_groups[members[0]]):2d} dich +c]\n"
                    )

            f.write("[Danh sach day du cac cap (1, s, T) hop le]\n")
            for idx, (T_tup, sv) in enumerate(cands, 1):
                mark = "  <-- Gaston-S" if (sv == 36 and T_tup == (6, 10, 27, 41, 50)) else ""
                f.write(f"{idx:4d}. (r = 1, s = {sv:2d}, T = {T_tup}){mark}\n")

    print(f"  -> Cac bo (1, s, T) toi uu sau Buoc 3c (day du luu tai {os.path.basename(file_3c)}):", flush=True)
    for n8_val in (137, 138, 140):
        min4, cands = best_by_n8[n8_val]
        n_tr_4 = len({(sv, canonical_translation_T(T_tup)) for T_tup, sv in cands})
        n_mir_4 = len({canonical_mirror_sT(sv, T_tup) for T_tup, sv in cands})
        print(
            f"     * Lop n8 = {n8_val} -> cuc tieu 4-bit = {min4} "
            f"({n_mir_4} bo goc, {n_tr_4} lop tinh tien, {len(cands)} cap (1, s, T)):",
            flush=True,
        )
        for T_tup, sv in cands[:5]:
            print(f"       - (r = 1, s = {sv:2d}, T = {T_tup})", flush=True)

    # BUOC 4: LOC THAM SO u (VET CAN TOAN BO CAC UNG VIEN BUOC 3c)
    print(
        "\n[BUOC 4] Loc tham so u vet can tren toan bo ung vien Buoc 3c (Dinh ly 1 + phan tan cot 4-bit, 6-bit)...",
        flush=True,
    )
    t_b4 = time.perf_counter()

    file_4 = os.path.join(out_dir, "step4_R_theta_final.txt")
    with open(file_4, "w", encoding="utf-8", newline="\n") as f:
        for n8_val in (137, 138, 140):
            n4_val, cands = best_by_n8[n8_val]
            step4_input = [(T_tup, sv, meta_map[T_tup][0]) for T_tup, sv in cands]
            raw_results = step4_search_all_u(step4_input, n_workers)
            valid_results = [res for res in raw_results if res[6]]
            valid_results.sort(
                key=lambda res: (
                    res[6][0][0],
                    res[6][0][1],
                    min_dist_diag_to_01(res[0]),
                    min_dist_sums15_to_01(res[0]),
                    res[6][0][2],
                    len(res[3]),
                    tuple(-v for v in res[0]),
                    -res[1],
                ),
                reverse=True,
            )

            seen_shift32: set[tuple[int, tuple[int, ...]]] = set()
            top5_distinct = []
            for res in valid_results:
                key32 = (res[1], canonical_shift32_T(res[0]))
                if key32 not in seen_shift32:
                    seen_shift32.add(key32)
                    top5_distinct.append(res)
                    if len(top5_distinct) == 5:
                        break

            win_T, win_sv, win_valid_u, win_u_pass4, _, win_nst6, win_scores = valid_results[0]
            best_u = win_scores[0][3]
            win_r_theta = (best_u, 1, win_sv, win_T[0], win_T[1], win_T[2], win_T[3], win_T[4])
            gs_tag = " (Gaston-S)" if win_r_theta == (26, 1, 36, 6, 10, 27, 41, 50) else ""

            lines = [
                f"\n  [LOP n8 = {n8_val}]",
                f"    - Da danh gia vet can        : {len(cands)} / {len(cands)} cap (1, s, T) tu Buoc 3c",
                f"    - Chi so kernel & gan kernel    : n6 = 11, n8 = {n8_val}, n4 = {n4_val}",
                f"    - Top 5 bo R_theta toi uu (min_wb6, cot_4b, d_diag, d15, cot_6b | khu trung +32):",
            ]
            for rank, (T_r, sv_r, _, pass4_r, _, _, scores_r) in enumerate(top5_distinct, 1):
                m6, c4, c6, u_r = scores_r[0]
                dd_r = min_dist_diag_to_01(T_r)
                d15_r = min_dist_sums15_to_01(T_r)
                r_theta_r = (u_r, 1, sv_r, T_r[0], T_r[1], T_r[2], T_r[3], T_r[4])
                r_tag = "  <-- Gaston-S" if r_theta_r == (26, 1, 36, 6, 10, 27, 41, 50) else ""
                lines.append(
                    f"        #{rank}: R_theta = {r_theta_r} | "
                    f"min_wb6={m6}, cot_4b={c4}, d_diag={dd_r}, d15={d15_r}, cot_6b={c6}, so_u={len(pass4_r)}{r_tag}"
                )
            lines.extend(
                [
                    f"    - Chi tiet bo #1                : r = 1, s = {win_sv}, T = {win_T}",
                    f"    - Sau Dinh ly 1 (loc u)         : con {len(win_valid_u)} / 64 gia tri: {win_valid_u}",
                    f"    - Sau loc 4-bit (wb_ra = 14)    : con {len(win_u_pass4)} gia tri: {win_u_pass4}",
                    f"    - Top 5 u cua bo #1 ({win_nst6} trang thai 6-bit): {win_scores[:5]}",
                    f"    => BO TOI UU NHAT LOP n8 = {n8_val}: R_theta = {win_r_theta}{gs_tag}",
                ]
            )

            for ln in lines:
                print(ln, flush=True)
                f.write(ln + "\n")

    print(f"\n  -> Hoan tat Buoc 4 trong {time.perf_counter() - t_b4:.2f} giay!", flush=True)
    print(f"  -> Toan bo danh sach tung buoc da duoc luu tai: {out_dir}", flush=True)
    print("\n" + "=" * 94, flush=True)
    print(f"  TONG THOI GIAN CHAY TOAN BO CHUONG TRINH: {time.perf_counter() - t0_wall:.2f} GIAY!", flush=True)
    print("=" * 94, flush=True)


if __name__ == "__main__":
    main()
