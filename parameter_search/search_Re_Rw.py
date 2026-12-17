"""
================================================================================
CHUONG TRINH TIM KIEM BO THAM SO DICH VONG HANG R_e = R_w = (e0, e1, e2, e3, e4)
CHO TANG DICH rho_east VA rho_west TREN CA 3 BO THAM SO R_theta TU GIAI DOAN 1
================================================================================
Thu muc: D:/STCPM/Trien_Khai/parameter_search/search_Re_Rw.py

Dau vao gom 3 bo tham so STCPM R_theta = (u, r, s, t0, t1, t2, t3, t4) thu duoc
tu Giai doan 1 (search_R_theta.py):
  1. Bo 1 - Lop moi n8 = 137    : (19, 1, 60, 9, 14, 20, 23, 47)
  2. Bo 2 - Lop moi n8 = 138    : (11, 1, 38, 9, 24, 46, 48, 54)
  3. Bo 3 - Gaston-S (n8 = 140) : (26, 1, 36, 6, 10, 27, 41, 50)

Cach chay (mac dinh chay ca 3 bo):
    python search_Re_Rw.py          # Chay ca 3 bo R_theta va in bang so sanh
    python search_Re_Rw.py all      # Chay ca 3 bo R_theta
    python search_Re_Rw.py 1        # Chi chay Bo 1 (n8 = 137)
    python search_Re_Rw.py 2        # Chi chay Bo 2 (n8 = 138)
    python search_Re_Rw.py 3        # Chi chay Bo 3 (Gaston-S, n8 = 140)

Quy trinh tim kiem bam sat Muc 3.1.4 trong do an:
  - Buoc 1  (Loc ly thuyet - dung chung cho ca 3 bo):
      1. Dinh ly 5 & 6: Dat doi xung R_e = R_w va co dinh e0 = w0 = 0
         -> khong gian 64^4 = 16.777.216 bo.
      2. Chong vet lap: e_i + w_i != 64 (mod 64) <=> e_i not in {0, 32}.
      3. Phan tan 2 cot (truong hop F = 0, wb(E) = 2): 10 bit tren 2 cot bat ky
         phai dich sang it nhat 9 cot khac nhau <=> toan bo 20 hieu co thu tu
         (e_i - e_j) mod 64 (i != j) doi mot phan biet (tap Golomb mod 64).
  - Buoc 2a (Loc tren cac trang thai 6-bit trong kernel):
      Giu lai cac bo dich toan bo 6 bit sang 6 cot phan biet o ca 2 phia
      (truoc rho_east va sau rho_west) -> dam bao B_c(lambda) = B_c(lambda^T) = 12.
  - Buoc 2b (Loc tren cac trang thai 8-bit trong kernel):
      Kiem chung rang buoc 8 cot phan biet, sau do noi long xuong >= 7 cot
      phan biet o ca 2 phia (cho phep toi da 1 cap trung cot).
  - Buoc 2c (Sang loc mo rong tren cac trang thai 10-bit kernel + 4-bit gan kernel):
      Danh gia duoi trai bieu do nhanh cot va chon ra top bo tham so toi uu nhat
      cho tung bo R_theta.
================================================================================
"""

from collections import Counter
import os
import sys
import time
import numpy as np


# ==============================================================================
# DANH SACH 3 BO THAM SO R_theta TU GIAI DOAN 1 (search_R_theta.py)
# ==============================================================================
NUM_ROWS = 5
ROW_BITS = 64
TARGET_B14 = 1  # Chi chon nhom co dung 1 trang thai B_c = 14 tren 8-bit kernel (B14 = 1)

R_THETA_SETS = [
    {
        "key": "1",
        "id": "set1_n8_137",
        "name": "Bo 1 - Lop moi n8 = 137",
        "r_theta": (19, 1, 60, 9, 14, 20, 23, 47),
    },
    {
        "key": "2",
        "id": "set2_n8_138",
        "name": "Bo 2 - Lop moi n8 = 138",
        "r_theta": (11, 1, 38, 9, 24, 46, 48, 54),
    },
    {
        "key": "3",
        "id": "gaston_s",
        "aliases": ("set3_gaston_s",),
        "name": "Bo 3 - Gaston-S (n8 = 140)",
        "r_theta": (26, 1, 36, 6, 10, 27, 41, 50),
    },
]


# ==============================================================================
# NHOM 0: HAM HO TRO BITMASK, BO TRON STCPM VA LIET KE KERNEL (6, 8, 10 BIT)
# ==============================================================================

def rotr64(x: int, k: int) -> int:
    """Dich vong phai 64-bit: (x >>> k) mod 2^64 (dong nhat voi RRot)."""
    k &= 63
    if k == 0:
        return x & 0xFFFFFFFFFFFFFFFF
    return ((x >> k) | (x << (64 - k))) & 0xFFFFFFFFFFFFFFFF


def popcount64_numpy(arr: np.ndarray) -> np.ndarray:
    """Tinh so bit 1 (Hamming weight) cho mang uint64 bang thuat toan SWAR."""
    x = arr - ((arr >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return ((x * np.uint64(0x0101010101010101)) >> np.uint64(56)).astype(np.uint8)


def stcpm_apply(rows: tuple[int, ...], u: int, r: int, s: int, T: tuple[int, ...]) -> tuple[int, ...]:
    """Ap dung bo tron STCPM theta len trang thai 5x64 bit."""
    P = rows[0] ^ rows[1] ^ rows[2] ^ rows[3] ^ rows[4]
    E = P ^ rotr64(P, r)
    Q = 0
    for k in range(5):
        Q ^= rotr64(rows[k], T[k])
    F = Q ^ rotr64(Q, s)
    return tuple(rows[i] ^ rotr64(E ^ rotr64(F, T[i]), u) for i in range(5))


def canonicalize_bit_set(bit_set) -> tuple[tuple[int, int], ...]:
    """Chuan hoa tap bit (r, x) bat bien theo phep dich vong ngang 64 cot."""
    cols = {x for _, x in bit_set}
    best = None
    for base_col in cols:
        cand = tuple(sorted((r, (x - base_col) & 63) for r, x in bit_set))
        if best is None or cand < best:
            best = cand
    return best


def enumerate_kernel_6_8_10(T: tuple[int, ...]) -> dict[int, list[tuple[tuple[int, int], ...]]]:
    """
    Liet ke day du 100% cac trang thai kernel chuan (P = 0, Q = 0) trong so
    6, 8, 10 bit cua STCPM bang chu trinh Euler tren do thi hai phia.
    """
    steps_by_delta: dict[int, list[tuple[int, int]]] = {}
    all_pairs = []
    for r1 in range(NUM_ROWS):
        for r2 in range(NUM_ROWS):
            if r1 == r2:
                continue
            delta = (T[r2] - T[r1]) & 63
            all_pairs.append((r1, r2, delta))
            steps_by_delta.setdefault(delta, []).append((r1, r2))

    results: dict[int, set[tuple[tuple[int, int], ...]]] = {6: set(), 8: set(), 10: set()}
    used: set[tuple[int, int]] = set()

    def dfs(cur_col: int, num_steps: int) -> None:
        next_weight = (num_steps + 1) * 2
        if next_weight in results:
            need_delta = (-cur_col) & 63
            for r1, r2 in steps_by_delta.get(need_delta, ()):
                c1 = (r1, cur_col)
                c2 = (r2, 0)
                if c1 not in used and c2 not in used:
                    used.add(c1)
                    used.add(c2)
                    results[next_weight].add(canonicalize_bit_set(used))
                    used.remove(c2)
                    used.remove(c1)
        if num_steps >= 4:
            return
        for r1, r2, delta in all_pairs:
            c1 = (r1, cur_col)
            if c1 in used:
                continue
            next_col = (cur_col + delta) & 63
            c2 = (r2, next_col)
            if c2 in used:
                continue
            used.add(c1)
            used.add(c2)
            dfs(next_col, num_steps + 1)
            used.remove(c2)
            used.remove(c1)

    dfs(0, 0)
    return {w: sorted(states) for w, states in results.items()}


def enumerate_4bit_near_kernel(u: int, r: int, s: int, T: tuple[int, ...]) -> list[tuple[list[tuple[int, int]], list[tuple[int, int]]]]:
    """
    Liet ke tat ca cac lop trang thai 4-bit gan kernel (4 -> 14) cua STCPM,
    tra ve cap (danh sach bit dau vao D, danh sach bit dau ra theta(D)).
    """
    upairs = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    seen = set()
    states = []

    def try_add(rows: list[int]) -> None:
        bits_in = [(ri, x) for ri in range(5) for x in range(64) if (rows[ri] >> x) & 1]
        if len(bits_in) != 4:
            return
        canon = canonicalize_bit_set(bits_in)
        if canon in seen:
            return
        seen.add(canon)
        in_rows = [0] * 5
        for ri, x in canon:
            in_rows[ri] |= 1 << x
        out_rows = stcpm_apply(tuple(in_rows), u, r, s, T)
        bits_out = [(ri, x) for ri in range(5) for x in range(64) if (out_rows[ri] >> x) & 1]
        states.append((list(canon), bits_out))

    # Nhanh 1: P = 0, wb(F) = 2
    for a1, b1 in upairs:
        for a2, b2 in upairs:
            for c2 in range(64):
                rows = [0] * 5
                rows[a1] ^= 1
                rows[b1] ^= 1
                rows[a2] ^= 1 << c2
                rows[b2] ^= 1 << c2
                if sum(x.bit_count() for x in rows) != 4:
                    continue
                Q = 0
                for i in range(5):
                    Q ^= rotr64(rows[i], T[i])
                if (Q ^ rotr64(Q, s)).bit_count() == 2:
                    try_add(rows)

    # Nhanh 2: Q = 0, wb(E) = 2
    for a1, b1 in upairs:
        for a2, b2 in upairs:
            for d in range(64):
                rows = [0] * 5
                rows[a1] ^= 1 << (T[a1] & 63)
                rows[b1] ^= 1 << (T[b1] & 63)
                rows[a2] ^= 1 << ((d + T[a2]) & 63)
                rows[b2] ^= 1 << ((d + T[b2]) & 63)
                if sum(x.bit_count() for x in rows) != 4:
                    continue
                P = rows[0] ^ rows[1] ^ rows[2] ^ rows[3] ^ rows[4]
                if (P ^ rotr64(P, r)).bit_count() == 2:
                    try_add(rows)

    return states


# ==============================================================================
# BUOC 1 & 2a: LOC LY THUYET (GOLOMB MOD 64) + LOC 11 TRANG THAI 6-BIT KERNEL
# ==============================================================================

def count_step1_space() -> int:
    """
    Dem chinh xac so bo (0, e1, e2, e3, e4) thoa Buoc 1:
      - e_i not in {0, 32} (chong vet lap e_i + w_i != 64)
      - 20 hieu co thu tu (e_i - e_j) mod 64 doi mot phan biet
        (tuong duong 10 bit tren 2 cot bat ky dich sang >= 9 cot khac nhau).
    Dem tap 4 phan tu tang dan roi nhan 4! = 24 de chay chi trong ~0.2 giay.
    """
    valid_e = [e for e in range(1, 64) if e != 32]
    n = len(valid_e)
    set_count = 0
    for i1 in range(n):
        e1 = valid_e[i1]
        d01 = (1 << e1) | (1 << ((64 - e1) & 63))
        for i2 in range(i1 + 1, n):
            e2 = valid_e[i2]
            df12 = (e2 - e1) & 63
            if df12 == 32:
                continue
            d02 = (1 << e2) | (1 << ((64 - e2) & 63))
            if d01 & d02:
                continue
            d12 = (1 << df12) | (1 << ((64 - df12) & 63))
            m2 = d01 | d02
            if m2 & d12:
                continue
            m2 |= d12
            for i3 in range(i2 + 1, n):
                e3 = valid_e[i3]
                df13 = (e3 - e1) & 63
                df23 = (e3 - e2) & 63
                if df13 == 32 or df23 == 32:
                    continue
                d03 = (1 << e3) | (1 << ((64 - e3) & 63))
                if m2 & d03:
                    continue
                m3 = m2 | d03
                d13 = (1 << df13) | (1 << ((64 - df13) & 63))
                if m3 & d13:
                    continue
                m3 |= d13
                d23 = (1 << df23) | (1 << ((64 - df23) & 63))
                if m3 & d23:
                    continue
                m3 |= d23
                for i4 in range(i3 + 1, n):
                    e4 = valid_e[i4]
                    df14 = (e4 - e1) & 63
                    df24 = (e4 - e2) & 63
                    df34 = (e4 - e3) & 63
                    if df14 == 32 or df24 == 32 or df34 == 32:
                        continue
                    d04 = (1 << e4) | (1 << ((64 - e4) & 63))
                    if m3 & d04:
                        continue
                    m4 = m3 | d04
                    d14 = (1 << df14) | (1 << ((64 - df14) & 63))
                    if m4 & d14:
                        continue
                    m4 |= d14
                    d24 = (1 << df24) | (1 << ((64 - df24) & 63))
                    if m4 & d24:
                        continue
                    m4 |= d24
                    d34 = (1 << df34) | (1 << ((64 - df34) & 63))
                    if m4 & d34:
                        continue
                    set_count += 1
    return set_count * 24


def step2a_filter_6bit_kernel(k6: list[tuple[tuple[int, int], ...]]) -> list[tuple[int, int, int, int, int]]:
    """
    [BUOC 2a - SANG LOC TREN 11 TRANG THAI 6-BIT TRONG KERNEL]
    Hai bit (r1, x1) va (r2, x2) trong cung 1 trang thai D bi trung cot o:
      - truoc rho_east iff (e[r2] - e[r1]) mod 64 == (x1 - x2) mod 64
      - sau rho_west   iff (e[r2] - e[r1]) mod 64 == (x2 - x1) mod 64
    Lap 10 mat na cam 64-bit forb6[r1][r2] va cat nhanh truc tiep khi duyet
    (0, e1, e2, e3, e4) thoa Buoc 1 -> tim toan bo ung vien dat B_c = 12.
    """
    forb6 = [[0] * 5 for _ in range(5)]
    for D in k6:
        for i in range(len(D)):
            r1, x1 = D[i]
            for j in range(i + 1, len(D)):
                r2, x2 = D[j]
                if r1 == r2:
                    continue
                if r1 > r2:
                    r1_, x1_, r2_, x2_ = r2, x2, r1, x1
                else:
                    r1_, x1_, r2_, x2_ = r1, x1, r2, x2
                forb6[r1_][r2_] |= (1 << ((x1_ - x2_) & 63)) | (1 << ((x2_ - x1_) & 63))

    valid_e = [e for e in range(1, 64) if e != 32]
    cand_2a = []
    for e1 in valid_e:
        if (forb6[0][1] >> e1) & 1:
            continue
        d01 = (1 << e1) | (1 << ((64 - e1) & 63))
        for e2 in valid_e:
            if e2 == e1 or ((forb6[0][2] >> e2) & 1):
                continue
            df12 = (e2 - e1) & 63
            if df12 == 32 or ((forb6[1][2] >> df12) & 1):
                continue
            d02 = (1 << e2) | (1 << ((64 - e2) & 63))
            if d01 & d02:
                continue
            d12 = (1 << df12) | (1 << ((64 - df12) & 63))
            m2 = d01 | d02
            if m2 & d12:
                continue
            m2 |= d12
            for e3 in valid_e:
                if e3 == e1 or e3 == e2 or ((forb6[0][3] >> e3) & 1):
                    continue
                df13 = (e3 - e1) & 63
                df23 = (e3 - e2) & 63
                if df13 == 32 or df23 == 32:
                    continue
                if ((forb6[1][3] >> df13) & 1) or ((forb6[2][3] >> df23) & 1):
                    continue
                d03 = (1 << e3) | (1 << ((64 - e3) & 63))
                if m2 & d03:
                    continue
                m3 = m2 | d03
                d13 = (1 << df13) | (1 << ((64 - df13) & 63))
                if m3 & d13:
                    continue
                m3 |= d13
                d23 = (1 << df23) | (1 << ((64 - df23) & 63))
                if m3 & d23:
                    continue
                m3 |= d23
                for e4 in valid_e:
                    if e4 == e1 or e4 == e2 or e4 == e3 or ((forb6[0][4] >> e4) & 1):
                        continue
                    df14 = (e4 - e1) & 63
                    df24 = (e4 - e2) & 63
                    df34 = (e4 - e3) & 63
                    if df14 == 32 or df24 == 32 or df34 == 32:
                        continue
                    if (
                        ((forb6[1][4] >> df14) & 1)
                        or ((forb6[2][4] >> df24) & 1)
                        or ((forb6[3][4] >> df34) & 1)
                    ):
                        continue
                    d04 = (1 << e4) | (1 << ((64 - e4) & 63))
                    if m3 & d04:
                        continue
                    m4 = m3 | d04
                    d14 = (1 << df14) | (1 << ((64 - df14) & 63))
                    if m4 & d14:
                        continue
                    m4 |= d14
                    d24 = (1 << df24) | (1 << ((64 - df24) & 63))
                    if m4 & d24:
                        continue
                    m4 |= d24
                    d34 = (1 << df34) | (1 << ((64 - df34) & 63))
                    if m4 & d34:
                        continue
                    cand_2a.append((0, e1, e2, e3, e4))
    return cand_2a, forb6


# ==============================================================================
# BUOC 2b: LOC TREN 140 TRANG THAI 8-BIT TRONG KERNEL (VECTOR HOA NUMPY)
# ==============================================================================

def step2b_filter_8bit_kernel(cand_2a: list[tuple[int, int, int, int, int]], k8: list[tuple[tuple[int, int], ...]]):
    """
    [BUOC 2b - SANG LOC TREN CAC TRANG THAI 8-BIT TRONG KERNEL]
      1. Kiem chung dieu kien chat (ca 8 bit sang 8 cot phan biet).
      2. Noi long thanh >= 7 cot phan biet o ca 2 phia (cho phep toi da 2 bit
         cung cot) -> giu lai cac bo hop le kem so trang thai co B_c = 14 va 15.
    """
    if not cand_2a:
        return 0, []

    E_arr = np.array(cand_2a, dtype=np.int16)
    N = E_arr.shape[0]
    r8 = np.array([[r for r, _ in D] for D in k8], dtype=np.int16)
    x8 = np.array([[x for _, x in D] for D in k8], dtype=np.int16)

    one = np.uint64(1)
    ok_all8 = np.ones(N, dtype=bool)
    ok_ge7 = np.ones(N, dtype=bool)
    cnt8_bc14 = np.zeros(N, dtype=np.uint16)  # (7, 7) -> B_c = 14
    cnt8_bc15 = np.zeros(N, dtype=np.uint16)  # (7, 8) hoac (8, 7) -> B_c = 15

    batch = 50_000
    for s_idx in range(0, N, batch):
        e_idx = min(N, s_idx + batch)
        Eb = E_arr[s_idx:e_idx]
        B = e_idx - s_idx
        a8 = np.ones(B, dtype=bool)
        g7 = np.ones(B, dtype=bool)
        c14 = np.zeros(B, dtype=np.uint16)
        c15 = np.zeros(B, dtype=np.uint16)
        for si in range(len(k8)):
            me = np.zeros(B, dtype=np.uint64)
            mw = np.zeros(B, dtype=np.uint64)
            for bi in range(8):
                ri = r8[si, bi]
                xi = x8[si, bi]
                me |= one << ((xi + Eb[:, ri]) & 63).astype(np.uint64)
                mw |= one << ((xi - Eb[:, ri]) & 63).astype(np.uint64)
            ce = popcount64_numpy(me)
            cw = popcount64_numpy(mw)
            a8 &= (ce == 8) & (cw == 8)
            g7 &= (ce >= 7) & (cw >= 7)
            c14 += ((ce == 7) & (cw == 7)).astype(np.uint16)
            c15 += (((ce == 7) & (cw == 8)) | ((ce == 8) & (cw == 7))).astype(np.uint16)
        ok_all8[s_idx:e_idx] = a8
        ok_ge7[s_idx:e_idx] = g7
        cnt8_bc14[s_idx:e_idx] = c14
        cnt8_bc15[s_idx:e_idx] = c15

    idx_ge7 = np.nonzero(ok_ge7)[0]
    cand_2b = [
        (cand_2a[i], int(cnt8_bc14[i]), int(cnt8_bc15[i]))
        for i in idx_ge7
    ]
    return int(np.count_nonzero(ok_all8)), cand_2b


# ==============================================================================
# BUOC 2c: SANG LOC MO RONG (TRANG THAI 10-BIT KERNEL + 4-BIT GAN KERNEL)
# ==============================================================================

def step2c_extended_filter(
    cand_2b: list[tuple[tuple[int, int, int, int, int], int, int]],
    k10: list[tuple[tuple[int, int], ...]],
    st4_near: list,
    target_b14: int = TARGET_B14,
):
    """
    [BUOC 2c - SANG LOC MO RONG TREN CAC TRANG THAI 10-BIT KERNEL + 4-BIT GAN KERNEL]
    Loc nhom ung vien sau Buoc 2b co B14 = target_b14 tren 8-bit
    va danh gia tren toan bo trang thai 10-bit kernel + 4-bit gan kernel
    bang vector hoa NumPy.
    """
    if not cand_2b:
        return None, 0, []

    # Chon nhom ung vien co c14 == target_b14 (neu rong thi lui ve min(c14))
    selected_group = [x for x in cand_2b if x[1] == target_b14]
    effective_b14 = target_b14
    if not selected_group:
        effective_b14 = min(x[1] for x in cand_2b)
        selected_group = [x for x in cand_2b if x[1] == effective_b14]

    E_arr = np.array([x[0] for x in selected_group], dtype=np.int16)
    N = E_arr.shape[0]

    r10 = np.array([[r for r, _ in D] for D in k10], dtype=np.int16)
    x10 = np.array([[x for _, x in D] for D in k10], dtype=np.int16)
    one = np.uint64(1)

    min_c10_arr = np.full(N, 10, dtype=np.uint8)
    min_bc10_arr = np.full(N, 20, dtype=np.uint8)
    cnt10_le15 = np.zeros(N, dtype=np.uint16)
    cnt10_16 = np.zeros(N, dtype=np.uint16)
    cnt10_17 = np.zeros(N, dtype=np.uint16)

    for si in range(len(k10)):
        me = np.zeros(N, dtype=np.uint64)
        mw = np.zeros(N, dtype=np.uint64)
        for bi in range(10):
            ri = r10[si, bi]
            xi = x10[si, bi]
            me |= one << ((xi + E_arr[:, ri]) & 63).astype(np.uint64)
            mw |= one << ((xi - E_arr[:, ri]) & 63).astype(np.uint64)
        ce = popcount64_numpy(me)
        cw = popcount64_numpy(mw)
        bc = ce + cw
        min_c10_arr = np.minimum(min_c10_arr, np.minimum(ce, cw))
        min_bc10_arr = np.minimum(min_bc10_arr, bc)
        cnt10_le15 += (bc <= 15).astype(np.uint16)
        cnt10_16 += (bc == 16).astype(np.uint16)
        cnt10_17 += (bc == 17).astype(np.uint16)

    # Tinh diem 4-bit gan kernel va sap xep theo duoi trai bieu do nhanh cot nho nhat
    ranked = []
    for i, (R_vec, c8_14, c8_15) in enumerate(selected_group):
        min_bc4 = 99
        total_bc4 = 0
        for bits_in, bits_out in st4_near:
            cin = len({(x + R_vec[r]) & 63 for r, x in bits_in})
            cout = len({(x - R_vec[r]) & 63 for r, x in bits_out})
            bc = cin + cout
            if bc < min_bc4:
                min_bc4 = bc
            total_bc4 += bc
        # Uu tien: (1) min_bc10 cao, (2) min_bc4 cao, (3) it trang thai B_c<=15,
        # (4) it B_c=15 va B_c=14 tren 8-bit, (5) it B_c=16, 17 tren 10-bit
        sort_key = (
            -int(min_bc10_arr[i]),
            -min_bc4,
            int(cnt10_le15[i]),
            c8_15,
            c8_14,
            int(cnt10_16[i]),
            int(cnt10_17[i]),
            -total_bc4,
            R_vec,
        )
        ranked.append((
            sort_key,
            R_vec,
            c8_14,
            c8_15,
            int(min_c10_arr[i]),
            int(min_bc10_arr[i]),
            int(cnt10_le15[i]),
            int(cnt10_16[i]),
            int(cnt10_17[i]),
            min_bc4,
            total_bc4,
        ))

    ranked.sort(key=lambda item: item[0])
    return effective_b14, len(selected_group), ranked


def format_ranked_line(rank_idx: int, item: tuple, width: int = 2) -> str:
    """Dinh dang 1 dong ket qua xep hang R_e = R_w."""
    _, R_vec, c8_14, c8_15, min_c10, min_bc10, c10_le15, c10_16, c10_17, min_bc4, total_bc4 = item
    return (
        f"{rank_idx:{width}d}. R_e = R_w = {str(R_vec):20s} "
        f"| 8b(B14={c8_14}, B15={c8_15:2d}) "
        f"| 10b(minC={min_c10}, minBc={min_bc10}, B<=15={c10_le15:2d}, B16={c10_16:2d}, B17={c10_17:3d}) "
        f"| 4b_gan(minBc={min_bc4}, tongBc={total_bc4})"
    )


def search_for_r_theta(param_set: dict, count_step1: int, base_out_dir: str) -> dict:
    """Chay tron ven Buoc 2a -> 2b -> 2c cho 1 bo tham so R_theta va luu ket qua tung buoc vao thu muc rieng."""
    t_set = time.perf_counter()
    u, r, s, t0, t1, t2, t3, t4 = param_set["r_theta"]
    T = (t0, t1, t2, t3, t4)

    set_id = param_set["id"]
    set_dir = os.path.join(base_out_dir, set_id)
    os.makedirs(set_dir, exist_ok=True)

    print("\n" + "=" * 104, flush=True)
    print(f"  [{param_set['name']}] R_theta = {param_set['r_theta']}", flush=True)
    print(f"  Thu muc luu ket qua: results/Re_Rw/{set_id}/", flush=True)
    print("=" * 104, flush=True)

    # Chuan bi du lieu kernel (6, 8, 10 bit) va 4-bit gan kernel
    t_ker = time.perf_counter()
    ker = enumerate_kernel_6_8_10(T)
    k6, k8, k10 = ker[6], ker[8], ker[10]
    st4_near = enumerate_4bit_near_kernel(u, r, s, T)
    print(
        f"  [CHUAN BI] ({time.perf_counter() - t_ker:.2f}s) "
        f"n6 = {len(k6)}, n8 = {len(k8)}, n10 = {len(k10)} (kernel) | n4 = {len(st4_near)} (4-bit gan kernel)",
        flush=True,
    )

    # BUOC 2a: LOC TRANG THAI 6-BIT KERNEL
    t_b2a = time.perf_counter()
    cand_2a, forb6 = step2a_filter_6bit_kernel(k6)
    file_2a = os.path.join(set_dir, "step2a_kernel_6bit.txt")
    with open(file_2a, "w", encoding="utf-8", newline="\n") as f:
        f.write(
            f"# {param_set['name']} | R_theta = {param_set['r_theta']}\n"
            f"# Buoc 1 (Golomb mod 64): {64**4:,} -> {count_step1:,} bo\n"
            f"# Buoc 2a ({len(k6)} trang thai 6-bit kernel, B_c = 12): {len(cand_2a):,} bo R_e = R_w\n"
            f"# 10 mat na cam hieu (e_r2 - e_r1) mod 64:\n"
        )
        for r1 in range(NUM_ROWS):
            for r2 in range(r1 + 1, NUM_ROWS):
                diffs = [d for d in range(ROW_BITS) if (forb6[r1][r2] >> d) & 1]
                f.write(f"#   ({r1}, {r2}) [{len(diffs):2d}]: {diffs}\n")
        f.write(
            "".join(f"{idx:6d}. {R_vec}\n" for idx, R_vec in enumerate(cand_2a, 1))
        )
    print(
        f"  [BUOC 2a]  ({time.perf_counter() - t_b2a:.2f}s) "
        f"Loc {len(k6)} trang thai 6-bit kernel (B_c = 12): -> {len(cand_2a):,} bo "
        f"(luu tai {set_id}/step2a_kernel_6bit.txt)",
        flush=True,
    )
    print(f"     * 5 bo dau: {cand_2a[:5]}", flush=True)

    # BUOC 2b: LOC TRANG THAI 8-BIT KERNEL
    t_b2b = time.perf_counter()
    count_all8, cand_2b = step2b_filter_8bit_kernel(cand_2a, k8)
    cand_2b_sorted = sorted(cand_2b, key=lambda x: (x[1], x[2], x[0]))
    b14_dist = Counter(x[1] for x in cand_2b_sorted)
    dist_str = ", ".join(f"B14={k}: {b14_dist[k]:,}" for k in sorted(b14_dist))
    file_2b = os.path.join(set_dir, "step2b_kernel_8bit.txt")
    with open(file_2b, "w", encoding="utf-8", newline="\n") as f:
        f.write(
            f"# {param_set['name']} | R_theta = {param_set['r_theta']}\n"
            f"# Buoc 2b ({len(k8)} trang thai 8-bit kernel):\n"
            f"#   - Dieu kien chat (8 cot = B_c 16)    : {count_all8:,} bo\n"
            f"#   - Noi long (>= 7 cot = B_c >= 14)    : {len(cand_2b_sorted):,} bo\n"
            f"#   - Phan bo theo so trang thai B14     : {dist_str}\n"
        )
        f.write(
            "".join(
                f"{idx:5d}. R_e = R_w = {str(R_vec):20s} | B14={c14:2d}, B15={c15:2d}\n"
                for idx, (R_vec, c14, c15) in enumerate(cand_2b_sorted, 1)
            )
        )
    print(
        f"  [BUOC 2b]  ({time.perf_counter() - t_b2b:.2f}s) "
        f"Loc {len(k8)} trang thai 8-bit kernel: 8 cot = {count_all8:,} bo | >= 7 cot = {len(cand_2b_sorted):,} bo "
        f"(luu tai {set_id}/step2b_kernel_8bit.txt)",
        flush=True,
    )
    print(f"     * Phan bo B14: {dist_str}", flush=True)

    # BUOC 2c: LOC MO RONG TREN 10-BIT KERNEL & 4-BIT GAN KERNEL
    t_b2c = time.perf_counter()
    eff_b14, count_2c, ranked = step2c_extended_filter(cand_2b, k10, st4_near, target_b14=TARGET_B14)
    print(
        f"  [BUOC 2c]  ({time.perf_counter() - t_b2c:.2f}s) "
        f"Loc {len(k10):,} trang thai 10-bit kernel + {len(st4_near)} trang thai 4-bit gan kernel: "
        f"nhom B14 = {eff_b14} co {count_2c:,} bo",
        flush=True,
    )

    # Luu day du toan bo danh sach Buoc 2c va tom tat Top 10 vao thu muc con cua bo R_theta nay
    file_2c_all = os.path.join(set_dir, "step2c_all_Re_Rw.txt")
    with open(file_2c_all, "w", encoding="utf-8", newline="\n") as f:
        f.write(
            f"# {param_set['name']} | R_theta = {param_set['r_theta']}\n"
            f"# Kernel: n6={len(k6)}, n8={len(k8)}, n10={len(k10)} | 4-bit gan kernel: n4={len(st4_near)}\n"
            f"# Buoc 1: {count_step1:,} -> Buoc 2a: {len(cand_2a):,} -> Buoc 2b (>=7 cot): {len(cand_2b_sorted):,} "
            f"-> Buoc 2c (nhom B14 = {eff_b14}): {len(ranked):,} bo\n"
        )
        f.write(
            "".join(format_ranked_line(rank_idx, item, width=4) + "\n" for rank_idx, item in enumerate(ranked, 1))
        )

    file_2c_top10 = os.path.join(set_dir, "step2c_top10_Re_Rw.txt")
    top_10 = ranked[:10]

    with open(file_2c_top10, "w", encoding="utf-8", newline="\n") as f:
        f.write("=" * 112 + "\n")
        f.write(f"  KET QUA TIM KIEM R_e = R_w - {param_set['name']}\n")
        f.write("=" * 112 + "\n")
        f.write(f"  Tham so STCPM            : R_theta = {param_set['r_theta']}\n")
        f.write(f"  Kernel & 4-bit gan kernel: n6={len(k6)}, n8={len(k8)}, n10={len(k10):,}, n4={len(st4_near)}\n")
        f.write(f"  Buoc 1  (Golomb mod 64)  : {64**4:,} -> {count_step1:,} bo\n")
        f.write(f"  Buoc 2a (6-bit kernel)   : -> {len(cand_2a):,} bo (file: step2a_kernel_6bit.txt)\n")
        f.write(f"  Buoc 2b (8-bit kernel)   : 8 cot = {count_all8:,} | >= 7 cot = {len(cand_2b_sorted):,} bo (file: step2b_kernel_8bit.txt)\n")
        f.write(f"  Buoc 2c (nhom B14 = {eff_b14})   : -> {len(ranked):,} bo (file: step2c_all_Re_Rw.txt)\n")
        f.write(f"\n--- TOP 10 BO THAM SO R_e = R_w TOI UU NHAT (B14 = {eff_b14}) ---\n")
        for rank_idx, item in enumerate(top_10, 1):
            f.write("  " + format_ranked_line(rank_idx, item, width=2) + "\n")
        f.write("=" * 112 + "\n")

    elapsed = time.perf_counter() - t_set
    print(f"  -> Da luu du 4 file buoc 2a/2b/2c tai: {set_id}/ (tong {elapsed:.2f}s)", flush=True)
    if ranked:
        print(f"  -> TOP #1 (B14={eff_b14}) : {format_ranked_line(1, ranked[0], width=1)}", flush=True)

    return {
        "param_set": param_set,
        "n6": len(k6),
        "n8": len(k8),
        "n10": len(k10),
        "n4": len(st4_near),
        "count_2a": len(cand_2a),
        "count_all8": count_all8,
        "count_2b": len(cand_2b_sorted),
        "b14_dist": dict(sorted(b14_dist.items())),
        "target_b14": eff_b14,
        "count_2c": count_2c,
        "top_10": top_10,
        "set_dir_name": set_id,
        "elapsed": elapsed,
    }


# ==============================================================================
# HAM CHINH
# ==============================================================================

def main() -> None:
    arg = sys.argv[1].strip().lower() if len(sys.argv) > 1 else "all"
    if arg == "all":
        selected_sets = R_THETA_SETS
    else:
        selected_sets = [
            s
            for s in R_THETA_SETS
            if s["key"] == arg or s["id"] == arg or arg in s.get("aliases", ())
        ]
        if not selected_sets:
            print("Cach dung: python search_Re_Rw.py [all|1|2|3|set1_n8_137|set2_n8_138|gaston_s]")
            print("  all : Chay ca 3 bo R_theta (mac dinh)")
            print("  1   : Bo 1 - Lop moi n8 = 137")
            print("  2   : Bo 2 - Lop moi n8 = 138")
            print("  3   : Bo 3 - Gaston-S (n8 = 140)")
            sys.exit(1)

    t0_wall = time.perf_counter()
    out_dir = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "results",
        "Re_Rw",
    )
    os.makedirs(out_dir, exist_ok=True)

    print("=" * 104, flush=True)
    print("  TIM KIEM BO THAM SO DICH HANG R_e = R_w = (e0..e4) CHO CA 3 BO THAM SO R_theta", flush=True)
    print("=" * 104, flush=True)

    # BUOC 1: LOC LY THUYET (doc lap voi R_theta, tinh 1 lan dung chung)
    print("\n[BUOC 1] Loc ly thuyet (Dinh ly 5 & 6: R_e = R_w, e0 = 0, e_i != 0, 32, 20 hieu phan biet)...", flush=True)
    t_b1 = time.perf_counter()
    count_step1 = count_step1_space()
    print(f"  -> Hoan tat Buoc 1 trong {time.perf_counter() - t_b1:.2f} giay!", flush=True)
    print(f"     * Khong gian tho (e0 = 0, 64^4)      : {64**4:,} bo", flush=True)
    print(f"     * Sau Buoc 1 (tap Golomb mod 64)     : {count_step1:,} bo ({count_step1 // 24:,} tap khong thu tu x 24)", flush=True)

    summaries = [search_for_r_theta(ps, count_step1, out_dir) for ps in selected_sets]

    # Xay dung bao cao tong hop & Top 10 cho tung bo
    report_lines = [
        "=" * 116,
        "  TONG HOP KET QUA TIM KIEM R_e = R_w TREN CAC BO THAM SO R_theta TU GIAI DOAN 1",
        "=" * 116,
        f"  Khong gian Buoc 1 (chung): {64**4:,} -> {count_step1:,} bo ({count_step1 // 24:,} tap khong thu tu x 24)",
        "",
        "--- BANG SO SANH TONG QUAN GIUA CAC BO R_theta ---",
        f"  {'Bo tham so':<28} | {'(n6,n8,n10,n4)':<18} | {'Buoc 2a':>9} | {'2b(>=7)':>8} | {'2c(B14=1)':>10} | {'Top #1 (B14=1)'}",
        "  " + "-" * 108,
    ]

    for s in summaries:
        ps = s["param_set"]
        ker_str = f"({s['n6']},{s['n8']},{s['n10']},{s['n4']})"
        b2c_str = f"{s['count_2c']:,}" if s["target_b14"] is not None else "0"
        top_vec = str(s["top_10"][0][1]) if s["top_10"] else "(khong co)"
        report_lines.append(
            f"  {ps['name']:<28} | {ker_str:<18} | {s['count_2a']:>9,} | {s['count_2b']:>8,} | {b2c_str:>10} | {top_vec}"
        )

    for s in summaries:
        ps = s["param_set"]
        report_lines.extend([
            "",
            "=" * 116,
            f"  {ps['name']} | R_theta = {ps['r_theta']}",
            f"  Kernel: n6={s['n6']}, n8={s['n8']}, n10={s['n10']:,} | 4-bit gan kernel: n4={s['n4']}",
            f"  Buoc 2a: {s['count_2a']:,} bo | Buoc 2b: 8 cot = {s['count_all8']:,}, >=7 cot = {s['count_2b']:,} bo "
            f"| Buoc 2c (nhom B14 = {s['target_b14']}): {s['count_2c']:,} bo (thu muc: {s['set_dir_name']}/)",
            f"--- TOP 10 BO THAM SO R_e = R_w TOI UU NHAT (B14 = {s['target_b14']}) ---",
        ])
        if s["top_10"]:
            for rank_idx, item in enumerate(s["top_10"], 1):
                report_lines.append("  " + format_ranked_line(rank_idx, item, width=2))
        else:
            report_lines.append("  (Khong tim thay bo R_e = R_w nao thoa man Buoc 2b)")

    report_lines.append("=" * 116)

    print("", flush=True)
    if arg == "all":
        file_summary = os.path.join(out_dir, "summary_comparison.txt")
        with open(file_summary, "w", encoding="utf-8", newline="\n") as f:
            for line in report_lines:
                print(line, flush=True)
                f.write(line + "\n")
    else:
        for line in report_lines:
            print(line, flush=True)

    print(f"\n  -> Da luu ket qua tai thu muc: {out_dir}", flush=True)
    for s in summaries:
        print(
            f"     * {s['param_set']['name']:<28}: {s['set_dir_name']}/ "
            f"(step2a={s['count_2a']:,}, step2b={s['count_2b']:,}, step2c={s['count_2c']:,})",
            flush=True,
        )
    if arg == "all":
        print("     * Bang so sanh tong hop     : summary_comparison.txt", flush=True)
    print(f"  -> TONG THOI GIAN CHAY: {time.perf_counter() - t0_wall:.2f} GIAY!", flush=True)


if __name__ == "__main__":
    main()
