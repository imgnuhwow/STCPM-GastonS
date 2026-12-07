"""
================================================================================
CHUONG TRINH TIM KIEM BO THAM SO DICH VONG HANG R_e = R_w = (e0, e1, e2, e3, e4)
CHO TANG DICH rho_east VA rho_west CUA HOAN VI GASTON-S (5 x 64 = 320 BIT)
================================================================================
Thu muc: D:/STCPM/Trien_Khai/parameter_search/search_Re_Rw.py

Dau vao co dinh tu Giai doan 1 (search_R_theta.py):
    R_theta = (u, r, s, t0, t1, t2, t3, t4) = (26, 1, 36, 6, 10, 27, 41, 50)

Quy trinh tim kiem bam sat Muc 3.1.4 trong do an:
  - Buoc 1  (Loc ly thuyet):
      1. Dinh ly 5 & 6: Dat doi xung R_e = R_w va co dinh e0 = w0 = 0
         -> khong gian 64^4 = 16.777.216 bo.
      2. Chong vet lap: e_i + w_i != 64 (mod 64) <=> e_i not in {0, 32}.
      3. Phan tan 2 cot (truong hop F = 0, wb(E) = 2): 10 bit tren 2 cot bat ky
         phai dich sang it nhat 9 cot khac nhau <=> toan bo 20 hieu co thu tu
         (e_i - e_j) mod 64 (i != j) doi mot phan biet (tap Golomb mod 64).
  - Buoc 2a (Loc tren 11 trang thai 6-bit trong kernel):
      Giu lai cac bo dich toan bo 6 bit sang 6 cot phan biet o ca 2 phia
      (truoc rho_east va sau rho_west) -> dam bao B_c(lambda) = B_c(lambda^T) = 12.
  - Buoc 2b (Loc tren 140 trang thai 8-bit trong kernel):
      Kiem chung rang buoc 8 cot phan biet (= 0 ung vien), sau do noi long
      xuong >= 7 cot phan biet o ca 2 phia (cho phep toi da 1 cap trung cot).
  - Buoc 2c (Sang loc mo rong tren 1.653 trang thai 10-bit kernel + 7 trang thai
      4-bit gan kernel):
      Danh gia duoi trai bieu do nhanh cot va chon ra top bo tham so toi uu nhat.
================================================================================
"""

import os
import time
import numpy as np


# ==============================================================================
# THAM SO CO DINH TU GIAI DOAN 1 (BO TRON STCPM CUA GASTON-S)
# ==============================================================================
NUM_ROWS = 5
ROW_BITS = 64
U_GASTON = 26
R_GASTON = 1
S_GASTON = 36
T_GASTON = (6, 10, 27, 41, 50)


# ==============================================================================
# NHOM 0: HAM HO TRO BITMASK, BO TRON STCPM VA LIET KE KERNEL (6, 8, 10 BIT)
# ==============================================================================

def rotl64(x: int, k: int) -> int:
    """Dich vong trai 64-bit: (x <<< k) mod 2^64."""
    k &= 63
    if k == 0:
        return x & 0xFFFFFFFFFFFFFFFF
    return ((x << k) | (x >> (64 - k))) & 0xFFFFFFFFFFFFFFFF


def popcount64_numpy(arr: np.ndarray) -> np.ndarray:
    """Tinh so bit 1 (Hamming weight) cho mang uint64 bang thuat toan SWAR."""
    x = arr - ((arr >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return ((x * np.uint64(0x0101010101010101)) >> np.uint64(56)).astype(np.uint8)


def stcpm_apply(rows: tuple[int, ...], u: int, r: int, s: int, T: tuple[int, ...]) -> tuple[int, ...]:
    """Ap dung bo tron STCPM theta len trang thai 5x64 bit."""
    P = rows[0] ^ rows[1] ^ rows[2] ^ rows[3] ^ rows[4]
    E = P ^ rotl64(P, r)
    Q = 0
    for k in range(5):
        Q ^= rotl64(rows[k], T[k])
    F = Q ^ rotl64(Q, s)
    return tuple(rows[i] ^ rotl64(E ^ rotl64(F, T[i]), u) for i in range(5))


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
    Liet ke tat ca 7 lop trang thai 4-bit gan kernel (4 -> 14) cua STCPM,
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
                    Q ^= rotl64(rows[i], T[i])
                if (Q ^ rotl64(Q, s)).bit_count() == 2:
                    try_add(rows)

    # Nhanh 2: Q = 0, wb(E) = 2
    for a1, b1 in upairs:
        for a2, b2 in upairs:
            for d in range(64):
                rows = [0] * 5
                rows[a1] ^= 1 << ((-T[a1]) & 63)
                rows[b1] ^= 1 << ((-T[b1]) & 63)
                rows[a2] ^= 1 << ((d - T[a2]) & 63)
                rows[b2] ^= 1 << ((d - T[b2]) & 63)
                if sum(x.bit_count() for x in rows) != 4:
                    continue
                P = rows[0] ^ rows[1] ^ rows[2] ^ rows[3] ^ rows[4]
                if (P ^ rotl64(P, r)).bit_count() == 2:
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
    return cand_2a


# ==============================================================================
# BUOC 2b: LOC TREN 140 TRANG THAI 8-BIT TRONG KERNEL (VECTOR HOA NUMPY)
# ==============================================================================

def step2b_filter_8bit_kernel(cand_2a: list[tuple[int, int, int, int, int]], k8: list[tuple[tuple[int, int], ...]]):
    """
    [BUOC 2b - SANG LOC TREN 140 TRANG THAI 8-BIT TRONG KERNEL]
      1. Kiem chung dieu kien chat (ca 8 bit sang 8 cot phan biet) -> 0 ung vien.
      2. Noi long thanh >= 7 cot phan biet o ca 2 phia (cho phep toi da 2 bit
         cung cot) -> giu lai cac bo hop le kem so trang thai co B_c = 14 va 15.
    """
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
# BUOC 2c: SANG LOC MO RONG (1.653 TRANG THAI 10-BIT KERNEL + 4-BIT GAN KERNEL)
# ==============================================================================

def step2c_extended_filter(
    cand_2b: list[tuple[tuple[int, int, int, int, int], int, int]],
    k10: list[tuple[tuple[int, int], ...]],
    st4_near: list,
):
    """
    [BUOC 2c - SANG LOC MO RONG TREN 1.653 TRANG THAI 10-BIT KERNEL + 4-BIT GAN KERNEL]
    Loc cac ung vien sau Buoc 2b co duoi trai tot nhat tren 8-bit (c14 == 0)
    va danh gia tren toan bo 1.653 trang thai 10-bit kernel bang vector hoa NumPy.
    """
    # Chon nhom tot nhat tren 8-bit: khong co trang thai nao B_c = 14 (c14 == 0)
    group_c14_0 = [x for x in cand_2b if x[1] == 0]
    E_arr = np.array([x[0] for x in group_c14_0], dtype=np.int16)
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
    for i, (R_vec, c8_14, c8_15) in enumerate(group_c14_0):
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
        # (4) it trang thai B_c=15 tren 8-bit, (5) it trang thai B_c=16, 17 tren 10-bit
        sort_key = (
            -int(min_bc10_arr[i]),
            -min_bc4,
            int(cnt10_le15[i]),
            c8_15,
            int(cnt10_16[i]),
            int(cnt10_17[i]),
            -total_bc4,
            R_vec,
        )
        ranked.append((sort_key, R_vec, c8_14, c8_15, int(min_c10_arr[i]), int(min_bc10_arr[i]), int(cnt10_16[i]), int(cnt10_17[i]), min_bc4, total_bc4))

    ranked.sort(key=lambda item: item[0])
    return len(group_c14_0), ranked


# ==============================================================================
# HAM CHINH
# ==============================================================================

def main() -> None:
    t0_wall = time.perf_counter()
    out_dir = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "results",
        "Re_Rw",
    )
    os.makedirs(out_dir, exist_ok=True)

    print("=" * 94, flush=True)
    print("  TIM KIEM BO THAM SO DICH HANG R_e = R_w = (e0..e4) CHO HOAN VI GASTON-S", flush=True)
    print("=" * 94, flush=True)
    print(f"Tham so STCPM co dinh: R_theta = ({U_GASTON}, {R_GASTON}, {S_GASTON}, {T_GASTON[0]}, {T_GASTON[1]}, {T_GASTON[2]}, {T_GASTON[3]}, {T_GASTON[4]})", flush=True)

    # Chuan bi du lieu kernel (6, 8, 10 bit) va 4-bit gan kernel
    t_ker = time.perf_counter()
    ker = enumerate_kernel_6_8_10(T_GASTON)
    k6, k8, k10 = ker[6], ker[8], ker[10]
    st4_near = enumerate_4bit_near_kernel(U_GASTON, R_GASTON, S_GASTON, T_GASTON)
    print(
        f"\n[CHUAN BI] Da liet ke xong trong {time.perf_counter() - t_ker:.2f} giay: "
        f"{len(k6)} trang thai 6-bit, {len(k8)} trang thai 8-bit, {len(k10)} trang thai 10-bit kernel "
        f"va {len(st4_near)} trang thai 4-bit gan kernel.",
        flush=True,
    )

    # BUOC 1: LOC LY THUYET
    print("\n[BUOC 1] Loc ly thuyet (Dinh ly 5 & 6: R_e = R_w, e0 = 0, e_i != 0, 32, 20 hieu phan biet)...", flush=True)
    t_b1 = time.perf_counter()
    count_step1 = count_step1_space()
    print(f"  -> Hoan tat Buoc 1 trong {time.perf_counter() - t_b1:.2f} giay!", flush=True)
    print(f"     * Khong gian tho (e0 = 0, 64^4)      : {64**4:,} bo", flush=True)
    print(f"     * Sau Buoc 1 (tap Golomb mod 64)     : {count_step1:,} bo ({count_step1 // 24:,} tap khong thu tu x 24)", flush=True)

    # BUOC 2a: LOC 11 TRANG THAI 6-BIT KERNEL
    print("\n[BUOC 2a] Sang loc tren 11 trang thai 6-bit trong kernel (6 bit -> 6 cot, B_c = 12)...", flush=True)
    t_b2a = time.perf_counter()
    cand_2a = step2a_filter_6bit_kernel(k6)
    print(f"  -> Hoan tat Buoc 2a trong {time.perf_counter() - t_b2a:.2f} giay!", flush=True)
    print(f"     * So bo dat B_c = 12 tren ca 11 trang thai 6-bit: {len(cand_2a):,} bo", flush=True)

    # BUOC 2b: LOC 140 TRANG THAI 8-BIT KERNEL
    print("\n[BUOC 2b] Sang loc tren 140 trang thai 8-bit trong kernel (vector hoa NumPy)...", flush=True)
    t_b2b = time.perf_counter()
    count_all8, cand_2b = step2b_filter_8bit_kernel(cand_2a, k8)
    print(f"  -> Hoan tat Buoc 2b trong {time.perf_counter() - t_b2b:.2f} giay!", flush=True)
    print(f"     * Dieu kien chat (ca 140 trang thai -> 8 cot)   : {count_all8:,} bo (khong ton tai bo nao!)", flush=True)
    print(f"     * Dieu kien noi long (ca 140 trang thai >= 7 cot): {len(cand_2b):,} bo", flush=True)

    # BUOC 2c: LOC MO RONG TREN 1.653 TRANG THAI 10-BIT KERNEL & 7 TRANG THAI 4-BIT GAN KERNEL
    print("\n[BUOC 2c] Sang loc mo rong tren 1.653 trang thai 10-bit kernel & 7 trang thai 4-bit gan kernel...", flush=True)
    t_b2c = time.perf_counter()
    count_c14_0, ranked = step2c_extended_filter(cand_2b, k10, st4_near)
    print(f"  -> Hoan tat Buoc 2c trong {time.perf_counter() - t_b2c:.2f} giay!", flush=True)
    print(f"     * So bo co 0 trang thai B_c = 14 tren 8-bit kernel: {count_c14_0:,} bo", flush=True)

    top_10 = ranked[:10]

    # Luu day du toan bo ket qua tu Buoc 2c vao thu muc results/Re_Rw/
    file_2c_all = os.path.join(out_dir, "step2c_all_Re_Rw.txt")
    with open(file_2c_all, "w", encoding="utf-8", newline="\n") as f:
        f.write(
            f"# Danh sach day du {len(ranked)} bo R_e = R_w tu Buoc 2c "
            f"(da xep hang theo duoi trai bieu do nhanh cot)\n"
        )
        f.write(
            f"# Tham so STCPM co dinh: R_theta = ({U_GASTON}, {R_GASTON}, {S_GASTON}, "
            f"{T_GASTON[0]}, {T_GASTON[1]}, {T_GASTON[2]}, {T_GASTON[3]}, {T_GASTON[4]})\n"
        )
        for rank_idx, item in enumerate(ranked, 1):
            _, R_vec, c8_14, c8_15, min_c10, min_bc10, c10_16, c10_17, min_bc4, total_bc4 = item
            f.write(
                f"{rank_idx:4d}. R_e = R_w = {str(R_vec):20s} | 8b(B14={c8_14}, B15={c8_15:2d}) "
                f"| 10b(minC={min_c10}, minBc={min_bc10}, B16={c10_16:2d}, B17={c10_17:3d}) "
                f"| 4b_gan(minBc={min_bc4}, tongBc={total_bc4})\n"
            )

    file_summary = os.path.join(out_dir, "step2c_top10_Re_Rw.txt")
    report_lines = [
        "==============================================================================================",
        "  KET QUA TIM KIEM BO THAM SO R_e = R_w CHO HOAN VI GASTON-S",
        "==============================================================================================",
        f"  Tham so STCPM : R_theta = ({U_GASTON}, {R_GASTON}, {S_GASTON}, {T_GASTON[0]}, {T_GASTON[1]}, {T_GASTON[2]}, {T_GASTON[3]}, {T_GASTON[4]})",
        f"  Buoc 1 (ly thuyet)        : {64**4:,} -> {count_step1:,} bo",
        f"  Buoc 2a (11 kernel 6-bit) : -> {len(cand_2a):,} bo (dam bao B_c = 12)",
        f"  Buoc 2b (140 kernel 8-bit): 8 cot = {count_all8} bo | >= 7 cot = {len(cand_2b):,} bo",
        f"  Buoc 2c (nhom 0 trang thai B_c=14 tren 8-bit): {count_c14_0:,} bo",
        "",
        "--- TOP 10 BO THAM SO R_e = R_w TOI UU NHAT THEO DUOI TRAI NHANH COT ---",
    ]

    for rank_idx, item in enumerate(top_10, 1):
        _, R_vec, c8_14, c8_15, min_c10, min_bc10, c10_16, c10_17, min_bc4, total_bc4 = item
        report_lines.append(
            f"  {rank_idx:2d}. R_e = R_w = {str(R_vec):20s} | 8b(B14={c8_14}, B15={c8_15:2d}) "
            f"| 10b(minC={min_c10}, minBc={min_bc10}, B16={c10_16:2d}, B17={c10_17:3d}) "
            f"| 4b_gan(minBc={min_bc4}, tongBc={total_bc4})"
        )

    report_lines.append("==============================================================================================")

    with open(file_summary, "w", encoding="utf-8", newline="\n") as f:
        for line in report_lines:
            print(line, flush=True)
            f.write(line + "\n")

    print(f"\n  -> Da luu ket qua Buoc 2c tai thu muc: {out_dir}", flush=True)
    print(f"     * Danh sach day du ({len(ranked)} bo): {os.path.basename(file_2c_all)}", flush=True)
    print(f"     * Tom tat & Top 10          : {os.path.basename(file_summary)}", flush=True)
    print(f"  -> TONG THOI GIAN CHAY: {time.perf_counter() - t0_wall:.2f} GIAY!", flush=True)


if __name__ == "__main__":
    main()
