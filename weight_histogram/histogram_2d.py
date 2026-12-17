"""
================================================================================
CHƯƠNG TRÌNH TÍNH HÌNH 3.1: BIỂU ĐỒ TRỌNG SỐ BIT 2 CHIỀU (MỤC 3.1.3)
CHO CẢ 3 BỘ THAM SỐ R_theta TÌM ĐƯỢC CỦA STCPM (5 x 64 BIT)
================================================================================
Lưu tại: D:/STCPM/Trien_Khai/weight_histogram/histogram_2d.py
Đồ án tốt nghiệp - Chương 3 (Mục 3.1.3): Đánh giá biểu đồ trọng số bit 2 chiều.

Ba bộ tham số đầu vào (từ kết quả Bước 4 - search_R_theta.py):
  - Bộ 1 (Lớp mới n8 = 137)   : R_theta = (19, 1, 60, 9, 14, 20, 23, 47)
  - Bộ 2 (Lớp mới n8 = 138)   : R_theta = (11, 1, 38, 9, 24, 46, 48, 54)
  - Bộ 3 (Gaston-S, n8 = 140) : R_theta = (26, 1, 36, 6, 10, 27, 41, 50)

Phương pháp kết hợp (Định lý 8 + Meet-in-the-Middle + Vector hóa NumPy đa luồng):
  1. Vét cạn chính xác 100% toàn bộ trạng thái đầu vào trọng số 1, 2, 3 và 4 bit.
  2. Trong kernel (E = 0, F = 0): đếm chính xác trạng thái 6-bit, 8-bit, 10-bit (MITM 2+3).
  3. Sát kernel (E=0, wb(F)=2 hoặc wb(E)=2, F=0): sinh đầy đủ 4-bit, 6-bit và 8-bit (MITM 2+2).
  4. Đối chiếu đối xứng theo Định lý 3 & Định lý 4 (H(w_in, w_out) = H(w_out, w_in)),
     xuất biểu đồ trọng số bit 2 chiều (Hình 3.1, vùng B_b <= 22).
================================================================================
"""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import os
import sys
import time
import numpy as np

# Danh sách 3 bộ tham số dùng chung cho cả histogram_2d.py và histogram_diff.py
PARAMETER_SETS = [
    ("Bộ 1 — Lớp mới n8 = 137", (19, 1, 60, 9, 14, 20, 23, 47)),
    ("Bộ 2 — Lớp mới n8 = 138", (11, 1, 38, 9, 24, 46, 48, 54)),
    ("Bộ 3 — Gaston-S (n8 = 140)", (26, 1, 36, 6, 10, 27, 41, 50)),
]


# ==============================================================================
# CÁC HÀM NỀN TẢNG
# ==============================================================================

def rotl64(x: int, k: int) -> int:
    k &= 63
    if k == 0:
        return x & 0xFFFFFFFFFFFFFFFF
    return ((x << k) | (x >> (64 - k))) & 0xFFFFFFFFFFFFFFFF


def canonical_state(rows: list[int] | tuple[int, ...]) -> tuple[int, ...]:
    """Chuẩn hóa trạng thái 5x64 bit bất biến theo phép dịch vòng cột."""
    r0, r1, r2, r3, r4 = rows
    if (r0 | r1 | r2 | r3 | r4) == 0:
        return (0, 0, 0, 0, 0)
    first = r0 if r0 else (r1 if r1 else (r2 if r2 else (r3 if r3 else r4)))
    best = None
    u = first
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


def stcpm_apply(rows: tuple[int, ...], u: int, r: int, s: int, T: tuple[int, ...]) -> tuple[int, ...]:
    """Áp dụng bộ trộn STCPM (Công thức (10)) lên trạng thái 5x64 bit."""
    P = rows[0] ^ rows[1] ^ rows[2] ^ rows[3] ^ rows[4]
    E = P ^ rotl64(P, r)
    Q = 0
    for k in range(5):
        Q ^= rotl64(rows[k], T[k])
    F = Q ^ rotl64(Q, s)
    return tuple(rows[i] ^ rotl64(E ^ rotl64(F, T[i]), u) for i in range(5))


def wb_state(rows: tuple[int, ...]) -> int:
    return (
        rows[0].bit_count()
        + rows[1].bit_count()
        + rows[2].bit_count()
        + rows[3].bit_count()
        + rows[4].bit_count()
    )


# ==============================================================================
# PHẦN 1: TRONG KERNEL (E = 0, F = 0) — 6-BIT, 8-BIT, 10-BIT (MITM)
# ==============================================================================

def count_6bit_kernel(T: tuple[int, ...]) -> int:
    """Đếm chính xác lớp trạng thái 6-bit trong kernel (chu trình 3 bước)."""
    pairs = [(a, b) for a in range(5) for b in range(5) if a != b]
    seen: set[tuple[int, ...]] = set()
    for a1, b1 in pairs:
        for a2, b2 in pairs:
            c2 = (T[b1] - T[a2]) & 63
            for a3, b3 in pairs:
                c3 = (c2 + T[b2] - T[a3]) & 63
                if ((c3 + T[b3] - T[a1]) & 63) != 0:
                    continue
                rows = [0, 0, 0, 0, 0]
                rows[a1] ^= 1
                rows[b1] ^= 1
                rows[a2] ^= 1 << c2
                rows[b2] ^= 1 << c2
                rows[a3] ^= 1 << c3
                rows[b3] ^= 1 << c3
                if wb_state(rows) == 6:
                    seen.add(canonical_state(rows))
    return len(seen)


def count_8bit_kernel(T: tuple[int, ...]) -> int:
    """Đếm chính xác lớp trạng thái 8-bit trong kernel (Meet-in-the-Middle 2+2)."""
    pairs = [(a, b) for a in range(5) for b in range(5) if a != b]
    diffs = [(T[b] - T[a]) & 63 for a, b in pairs]
    sum2: list[list[tuple[int, int, int, int, int, int, int]]] = [[] for _ in range(64)]
    for p1, (a1, b1) in enumerate(pairs):
        d1 = diffs[p1]
        tb1 = T[b1]
        for p2, (a2, b2) in enumerate(pairs):
            c2 = (tb1 - T[a2]) & 63
            sum2[(d1 + diffs[p2]) & 63].append((p1, p2, a1, b1, a2, b2, c2))

    seen: set[tuple[int, ...]] = set()
    for s_val in range(64):
        l1 = sum2[s_val]
        l2 = sum2[(-s_val) & 63]
        if not l1 or not l2:
            continue
        for p1, p2, a1, b1, a2, b2, c2 in l1:
            if p1 > p2:
                continue
            tb2 = T[b2]
            m2 = 1 << c2
            for p3, p4, a3, b3, a4, b4, _ in l2:
                if p1 > p3 or p1 > p4:
                    continue
                c3 = (c2 + tb2 - T[a3]) & 63
                c4 = (c3 + T[b3] - T[a4]) & 63
                rows = [0, 0, 0, 0, 0]
                rows[a1] ^= 1
                rows[b1] ^= 1
                rows[a2] ^= m2
                rows[b2] ^= m2
                m3 = 1 << c3
                rows[a3] ^= m3
                rows[b3] ^= m3
                m4 = 1 << c4
                rows[a4] ^= m4
                rows[b4] ^= m4
                if wb_state(rows) == 8:
                    seen.add(canonical_state(rows))
    return len(seen)


def _worker_10bit_kernel(args: tuple[tuple[int, ...], list[int]]) -> set[tuple[int, ...]]:
    """
    Worker Meet-in-the-Middle (2 + 3 bước) đếm chính xác trạng thái 10-bit trong kernel (P=0, Q=0).
    Vì Bổ đề 1-3 cấm 2-chu trình nên mọi trạng thái 10-bit (gồm cả (2,2,2,2,2), (4,2,2,2), (4,4,2))
    đều là một chu trình 5 bước duy nhất. Cắt đối xứng không mất nghiệm: p1 <= p2, p3, p4, p5.
    """
    T, s_vals = args
    pairs = [(a, b) for a in range(5) for b in range(5) if a != b]
    diffs = [(T[b] - T[a]) & 63 for a, b in pairs]

    # Nửa đầu 2 bước (chỉ giữ p1 <= p2 để cắt đối xứng xoay vòng)
    sum2: list[list[tuple[int, int, int, int, int, int, int]]] = [[] for _ in range(64)]
    for p1, (a1, b1) in enumerate(pairs):
        d1 = diffs[p1]
        tb1 = T[b1]
        for p2 in range(p1, 20):
            a2, b2 = pairs[p2]
            if b1 == a2:
                continue  # tránh đè khít cột 1 & cột 2 làm sập bit
            c2 = (tb1 - T[a2]) & 63
            sum2[(d1 + diffs[p2]) & 63].append((p1, p2, a1, b1, a2, b2, c2))

    # Nửa sau 3 bước: (min_p345, a3, b3, a4, b4, a5, b5, dc34, dc45)
    sum3: list[list[tuple[int, int, int, int, int, int, int, int, int]]] = [[] for _ in range(64)]
    for p3, (a3, b3) in enumerate(pairs):
        d3 = diffs[p3]
        tb3 = T[b3]
        for p4, (a4, b4) in enumerate(pairs):
            if b3 == a4:
                continue
            d34 = (d3 + diffs[p4]) & 63
            dc34 = (tb3 - T[a4]) & 63
            tb4 = T[b4]
            mp34 = p3 if p3 < p4 else p4
            for p5, (a5, b5) in enumerate(pairs):
                if b4 == a5:
                    continue
                dc45 = (tb4 - T[a5]) & 63
                mp345 = mp34 if mp34 < p5 else p5
                sum3[(d34 + diffs[p5]) & 63].append((mp345, a3, b3, a4, b4, a5, b5, dc34, dc45))

    seen: set[tuple[int, ...]] = set()
    for s_val in s_vals:
        l1 = sum2[s_val]
        l2 = sum3[(-s_val) & 63]
        if not l1 or not l2:
            continue
        for p1, p2, a1, b1, a2, b2, c2 in l1:
            tb2 = T[b2]
            m2 = 1 << c2
            for mp345, a3, b3, a4, b4, a5, b5, dc34, dc45 in l2:
                if p1 > mp345 or b2 == a3 or b5 == a1:
                    continue
                c3 = (c2 + tb2 - T[a3]) & 63
                c4 = (c3 + dc34) & 63
                c5 = (c4 + dc45) & 63
                rows = [0, 0, 0, 0, 0]
                rows[a1] ^= 1
                rows[b1] ^= 1
                rows[a2] ^= m2
                rows[b2] ^= m2
                m3 = 1 << c3
                rows[a3] ^= m3
                rows[b3] ^= m3
                m4 = 1 << c4
                rows[a4] ^= m4
                rows[b4] ^= m4
                m5 = 1 << c5
                rows[a5] ^= m5
                rows[b5] ^= m5
                if (
                    rows[0].bit_count()
                    + rows[1].bit_count()
                    + rows[2].bit_count()
                    + rows[3].bit_count()
                    + rows[4].bit_count()
                    == 10
                ):
                    seen.add(canonical_state(rows))
    return seen


def count_10bit_kernel(T: tuple[int, ...], ex: ProcessPoolExecutor, n_workers: int) -> int:
    """Điều phối đếm chính xác trạng thái 10-bit trong kernel song song đa luồng."""
    chunks = [list(range(i, 64, n_workers)) for i in range(n_workers)]
    args = [(T, ch) for ch in chunks if ch]
    seen_all: set[tuple[int, ...]] = set()
    for sub in ex.map(_worker_10bit_kernel, args):
        seen_all.update(sub)
    return len(seen_all)


# ==============================================================================
# PHẦN 2: VÉT CẠN CHÍNH XÁC 100% CHO TRẠNG THÁI 1-BIT, 2-BIT, 3-BIT, 4-BIT
# ==============================================================================

_LUT16 = np.array([bin(i).count("1") for i in range(65536)], dtype=np.uint8)


def _popcount64_vec(arr: np.ndarray) -> np.ndarray:
    return (
        _LUT16[arr & np.uint64(0xFFFF)].astype(np.uint16)
        + _LUT16[(arr >> np.uint64(16)) & np.uint64(0xFFFF)].astype(np.uint16)
        + _LUT16[(arr >> np.uint64(32)) & np.uint64(0xFFFF)].astype(np.uint16)
        + _LUT16[(arr >> np.uint64(48)) & np.uint64(0xFFFF)].astype(np.uint16)
    )


def _rotl64_vec(arr: np.ndarray, k: int) -> np.ndarray:
    k &= 63
    if k == 0:
        return arr
    return (arr << np.uint64(k)) | (arr >> np.uint64(64 - k))


def _stcpm_wb_out_vec(
    R0: np.ndarray,
    R1: np.ndarray,
    R2: np.ndarray,
    R3: np.ndarray,
    R4: np.ndarray,
    u: int,
    r: int,
    s: int,
    T: tuple[int, ...],
) -> np.ndarray:
    P = R0 ^ R1 ^ R2 ^ R3 ^ R4
    E = P ^ _rotl64_vec(P, r)
    Q = (
        _rotl64_vec(R0, T[0])
        ^ _rotl64_vec(R1, T[1])
        ^ _rotl64_vec(R2, T[2])
        ^ _rotl64_vec(R3, T[3])
        ^ _rotl64_vec(R4, T[4])
    )
    F = Q ^ _rotl64_vec(Q, s)
    O0 = R0 ^ _rotl64_vec(E ^ _rotl64_vec(F, T[0]), u)
    O1 = R1 ^ _rotl64_vec(E ^ _rotl64_vec(F, T[1]), u)
    O2 = R2 ^ _rotl64_vec(E ^ _rotl64_vec(F, T[2]), u)
    O3 = R3 ^ _rotl64_vec(E ^ _rotl64_vec(F, T[3]), u)
    O4 = R4 ^ _rotl64_vec(E ^ _rotl64_vec(F, T[4]), u)
    return (
        _popcount64_vec(O0)
        + _popcount64_vec(O1)
        + _popcount64_vec(O2)
        + _popcount64_vec(O3)
        + _popcount64_vec(O4)
    )


def exhaust_1_2_3_bit(u: int, r: int, s: int, T: tuple[int, ...], max_bb: int = 32) -> Counter:
    """Vét cạn chính xác 100% toàn bộ trạng thái 1-bit, 2-bit và 3-bit."""
    hist: Counter = Counter()

    # 1-bit (5 trạng thái)
    for i in range(5):
        st = [0, 0, 0, 0, 0]
        st[i] = 1
        wo = wb_state(stcpm_apply(tuple(st), u, r, s, T))
        if 1 + wo <= max_bb:
            hist[(1, wo)] += 1

    # 2-bit (800 lớp: bit 1 cố định ở (r1, 0), mọi bit 2 > (r1, 0), chuẩn hóa)
    seen2: set[tuple[int, ...]] = set()
    for r1 in range(5):
        for r2 in range(r1, 5):
            for c2 in range(64):
                if r1 == r2 and c2 == 0:
                    continue
                st = [0, 0, 0, 0, 0]
                st[r1] ^= 1
                st[r2] ^= 1 << c2
                cs = canonical_state(st)
                if cs not in seen2:
                    seen2.add(cs)
                    wo = wb_state(stcpm_apply(cs, u, r, s, T))
                    if 2 + wo <= max_bb:
                        hist[(2, wo)] += 1

    # 3-bit (chọn bit đầu ở hàng r1, cột 0; 2 bit sau ở vị trí p2 < p3 trong 320 ô)
    # Lưu ý: tổng mỗi lớp dịch vòng cột có đúng 64 phiên bản dịch (vì 3 và 64 nguyên tố cùng nhau!)
    # => cố định 1 trong 3 bit ở cột 0 và chia trọng số cuối cho số bit nằm trong hàng đầu r1!
    # Để tránh đếm trùng 100% không cần canonicalize: chọn bit đầu tiên là bit có cột nhỏ nhất
    # thuộc hàng đầu tiên khác 0 (r1), đặt ở cột 0; nếu hàng r1 có k bit thì mỗi lớp xuất hiện k lần -> nhân 1/k!
    pos_r = np.arange(320, dtype=np.int32) // 64
    pos_c = np.arange(320, dtype=np.int32) % 64
    one = np.uint64(1)

    for r1 in range(5):
        p1 = r1 * 64
        # 2 bit còn lại p2 < p3 nằm trong [p1 + 1 .. 319]
        p2_list = []
        p3_list = []
        for p2 in range(p1 + 1, 320):
            cnt = 319 - p2
            if cnt <= 0:
                continue
            p2_list.append(np.full(cnt, p2, dtype=np.int32))
            p3_list.append(np.arange(p2 + 1, 320, dtype=np.int32))
        if not p2_list:
            continue
        P2 = np.concatenate(p2_list)
        P3 = np.concatenate(p3_list)
        n = P2.size

        Rs = [np.zeros(n, dtype=np.uint64) for _ in range(5)]
        Rs[r1] |= one
        R2_idx = pos_r[P2]
        C2_val = pos_c[P2].astype(np.uint64)
        R3_idx = pos_r[P3]
        C3_val = pos_c[P3].astype(np.uint64)
        for row_k in range(5):
            m2 = R2_idx == row_k
            if np.any(m2):
                Rs[row_k][m2] ^= one << C2_val[m2]
            m3 = R3_idx == row_k
            if np.any(m3):
                Rs[row_k][m3] ^= one << C3_val[m3]

        wo_arr = _stcpm_wb_out_vec(Rs[0], Rs[1], Rs[2], Rs[3], Rs[4], u, r, s, T)
        k_in_r1 = 1 + (R2_idx == r1).astype(np.int32) + (R3_idx == r1).astype(np.int32)
        mask_low = wo_arr <= (max_bb - 3)
        if np.any(mask_low):
            # Nhóm theo (wo, k_in_r1) -> mỗi lớp có k bit ở hàng r1 xuất hiện đúng k lần!
            # (Trường hợp 3 bit cùng hàng r1 chia đều 64 không tồn tại vì 64 không chia hết cho 3!)
            for wo_v in np.unique(wo_arr[mask_low]):
                sub = k_in_r1[wo_arr == wo_v]
                # Tổng 1/k = chính xác số lớp tương đương dịch vòng!
                c1 = int(np.count_nonzero(sub == 1))
                c2 = int(np.count_nonzero(sub == 2))
                c3 = int(np.count_nonzero(sub == 3))
                exact_classes = c1 + c2 // 2 + c3 // 3
                hist[(3, int(wo_v))] += exact_classes
    return hist


def _worker_4bit_bincount(args: tuple[int, int, int, tuple[int, ...], int, int, list[int]]) -> np.ndarray:
    """
    Worker vét cạn chính xác 100% toàn bộ trạng thái 4-bit cho MỌI w_out <= max_wo (tới 32+):
      - Dùng np.bincount đếm nhanh tất cả trạng thái không tuần hoàn chu kỳ 32 theo (k_in_r1, w_out)
        (mỗi lớp có k bit ở hàng đầu r1 xuất hiện đúng k lần -> chia đúng cho k).
      - Các trạng thái tuần hoàn chu kỳ 32 (< 1.300 trạng thái) được loại khỏi bincount và đếm riêng chính xác.
    """
    u, r, s, T, max_wo, r1, p2_vals = args
    one = np.uint64(1)
    # counts[k, wo] với k in {1, 2, 3, 4}, wo in 0..max_wo
    counts = np.zeros((5, max_wo + 1), dtype=np.int64)

    pos_r = np.arange(320, dtype=np.int32) // 64
    pos_c = np.arange(320, dtype=np.int32) % 64

    for p2 in p2_vals:
        r2 = p2 // 64
        c2 = p2 % 64
        p3_list = []
        p4_list = []
        for p3 in range(p2 + 1, 319):
            cnt = 319 - p3
            p3_list.append(np.full(cnt, p3, dtype=np.int32))
            p4_list.append(np.arange(p3 + 1, 320, dtype=np.int32))
        if not p3_list:
            continue
        P3 = np.concatenate(p3_list)
        P4 = np.concatenate(p4_list)
        n = P3.size

        Rs = [np.zeros(n, dtype=np.uint64) for _ in range(5)]
        Rs[r1] |= one
        Rs[r2] ^= one << np.uint64(c2)

        R3_idx = pos_r[P3]
        C3_val = pos_c[P3].astype(np.uint64)
        R4_idx = pos_r[P4]
        C4_val = pos_c[P4].astype(np.uint64)
        for row_k in range(5):
            m3 = R3_idx == row_k
            if np.any(m3):
                Rs[row_k][m3] ^= one << C3_val[m3]
            m4 = R4_idx == row_k
            if np.any(m4):
                Rs[row_k][m4] ^= one << C4_val[m4]

        wo_arr = _stcpm_wb_out_vec(Rs[0], Rs[1], Rs[2], Rs[3], Rs[4], u, r, s, T)
        valid = wo_arr <= max_wo
        if not np.any(valid):
            continue

        # Loại các trạng thái tuần hoàn dịch 32 (sẽ đếm riêng bằng canonical_state để chính xác 100%)
        per32 = (
            (Rs[0] ^ _rotl64_vec(Rs[0], 32))
            | (Rs[1] ^ _rotl64_vec(Rs[1], 32))
            | (Rs[2] ^ _rotl64_vec(Rs[2], 32))
            | (Rs[3] ^ _rotl64_vec(Rs[3], 32))
            | (Rs[4] ^ _rotl64_vec(Rs[4], 32))
        ) == 0
        keep = valid & (~per32)
        if not np.any(keep):
            continue

        k_arr = (
            1
            + (1 if r2 == r1 else 0)
            + (R3_idx == r1).astype(np.int32)
            + (R4_idx == r1).astype(np.int32)
        )
        wo_k = wo_arr[keep].astype(np.int64)
        kk = k_arr[keep]
        for kv in (1, 2, 3, 4):
            mk = kk == kv
            if np.any(mk):
                counts[kv] += np.bincount(wo_k[mk], minlength=max_wo + 1)[: max_wo + 1]
    return counts


def exhaust_4bit_exact(
    u: int, r: int, s: int, T: tuple[int, ...], ex: ProcessPoolExecutor, max_wo: int = 32
) -> Counter:
    """
    Vét cạn chính xác 100% toàn bộ 6,7 triệu lớp trạng thái 4-bit cho MỌI w_out <= max_wo (1..32).
    """
    tasks = []
    for r1 in range(5):
        p1 = r1 * 64
        all_p2 = list(range(p1 + 1, 318))
        n_buckets = 16 if r1 <= 2 else 4
        for b in range(n_buckets):
            sub = all_p2[b::n_buckets]
            if sub:
                tasks.append((u, r, s, T, max_wo, r1, sub))

    total = np.zeros((5, max_wo + 1), dtype=np.int64)
    for c_arr in ex.map(_worker_4bit_bincount, tasks):
        total += c_arr

    hist: Counter = Counter()
    for wo in range(1, max_wo + 1):
        exact = int(total[1, wo] + total[2, wo] // 2 + total[3, wo] // 3 + total[4, wo] // 4)
        if exact > 0:
            hist[(4, wo)] = exact

    # Cộng chính xác các trạng thái 4-bit tuần hoàn dịch 32 (2 cặp cách nhau 32)
    seen_per: set[tuple[int, ...]] = set()
    for r1 in range(5):
        for r2 in range(r1, 5):
            for c2 in range(32):
                if r1 == r2 and c2 == 0:
                    continue
                st = [0, 0, 0, 0, 0]
                st[r1] ^= 1 | (1 << 32)
                st[r2] ^= (1 << c2) | (1 << (c2 + 32))
                if wb_state(st) == 4:
                    cs = canonical_state(st)
                    if cs not in seen_per:
                        seen_per.add(cs)
                        wo = wb_state(stcpm_apply(cs, u, r, s, T))
                        if wo <= max_wo:
                            hist[(4, wo)] += 1
    return hist


# ==============================================================================
# PHẦN 3: SÁT KERNEL 6-BIT & 8-BIT (E=0, wb(F)=2 HOẶC wb(E)=2, F=0) — MITM
# ==============================================================================

def count_6bit_near_kernel(u: int, r: int, s: int, T: tuple[int, ...], max_bb: int = 22) -> Counter:
    """
    Đếm chính xác mọi trạng thái 6-bit sát kernel (E=0, wb(F)=2 hoặc wb(E)=2, F=0),
    bao gồm ĐẦY ĐỦ cả Dạng 1 (wb(Q)=2 / wb(P)=2) và Dạng 2 (wb(Q)=4 / wb(P)=4 cấp số cộng).
    """
    pairs = [(a, b) for a in range(5) for b in range(5) if a != b]
    upairs = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    seen: set[tuple[int, ...]] = set()
    hist: Counter = Counter()

    def _add(rows: list[int]) -> None:
        if wb_state(rows) == 6:
            cs = canonical_state(rows)
            if cs not in seen:
                seen.add(cs)
                wo = wb_state(stcpm_apply(cs, u, r, s, T))
                if 6 + wo <= max_bb:
                    hist[(6, wo)] += 1

    # 1a. P = 0, Dạng 1: wb(Q) = 2 cách nhau s (hoặc 64-s) — đường đi mở 3 bước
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
                _add(rows)

    # 1b. P = 0, Dạng 2: wb(Q) = 4 tạo cấp số cộng công sai s (c1+c2 triệt tiêu 1 bit Q, c3 ghép thêm 2 bit)
    allowed_s = {s & 63, (2 * s) & 63, (3 * s) & 63, (-s) & 63, (-2 * s) & 63, (-3 * s) & 63}
    valid_p3_s = [(a, b) for a, b in upairs if ((T[b] - T[a]) & 63) in allowed_s]
    if valid_p3_s:
        for a1, b1 in upairs:
            for a2, b2 in upairs:
                for x1, x2 in ((a1, a2), (a1, b2), (b1, a2), (b1, b2)):
                    c2 = (T[x1] - T[x2]) & 63
                    q_rem = (1 << T[a1]) ^ (1 << T[b1]) ^ (1 << ((c2 + T[a2]) & 63)) ^ (1 << ((c2 + T[b2]) & 63))
                    if q_rem.bit_count() != 2:
                        continue
                    l1 = q_rem & -q_rem
                    p1 = l1.bit_length() - 1
                    p2 = (q_rem ^ l1).bit_length() - 1
                    if ((p2 - p1) & 63) not in allowed_s:
                        continue
                    for a3, b3 in valid_p3_s:
                        for k in (-3, -2, -1, 1, 2, 3):
                            c3 = (p1 + k * s - T[a3]) & 63
                            rows = [0, 0, 0, 0, 0]
                            rows[a1] ^= 1
                            rows[b1] ^= 1
                            rows[a2] ^= 1 << c2
                            rows[b2] ^= 1 << c2
                            rows[a3] ^= 1 << c3
                            rows[b3] ^= 1 << c3
                            if wb_state(rows) != 6:
                                continue
                            Q = 0
                            for i in range(5):
                                Q ^= rotl64(rows[i], T[i])
                            if Q.bit_count() == 4 and (Q ^ rotl64(Q, s)).bit_count() == 2:
                                _add(rows)

    # 2a. Q = 0, Dạng 1: wb(P) = 2 cách nhau r (= 1) — đường đi mở 3 bước trên P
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
                _add(rows)

    # 2b. Q = 0, Dạng 2: wb(P) = 4 tạo 4 cột liên tiếp công sai r = 1
    allowed_r = {r & 63, (2 * r) & 63, (3 * r) & 63, (-r) & 63, (-2 * r) & 63, (-3 * r) & 63}
    valid_p3_r = [(a, b) for a, b in upairs if ((T[b] - T[a]) & 63) in allowed_r]
    if valid_p3_r:
        for a1, b1 in upairs:
            c_a1, c_b1 = (-T[a1]) & 63, (-T[b1]) & 63
            for a2, b2 in upairs:
                for x1, x2 in ((a1, a2), (a1, b2), (b1, a2), (b1, b2)):
                    q2 = (T[x2] - T[x1]) & 63
                    p_rem = (1 << c_a1) ^ (1 << c_b1) ^ (1 << ((q2 - T[a2]) & 63)) ^ (1 << ((q2 - T[b2]) & 63))
                    if p_rem.bit_count() != 2:
                        continue
                    l1 = p_rem & -p_rem
                    p1 = l1.bit_length() - 1
                    p2 = (p_rem ^ l1).bit_length() - 1
                    if ((p2 - p1) & 63) not in allowed_r:
                        continue
                    for a3, b3 in valid_p3_r:
                        for k in (-3, -2, -1, 1, 2, 3):
                            q3 = (p1 + k * r + T[a3]) & 63
                            rows = [0, 0, 0, 0, 0]
                            rows[a1] ^= 1 << c_a1
                            rows[b1] ^= 1 << c_b1
                            rows[a2] ^= 1 << ((q2 - T[a2]) & 63)
                            rows[b2] ^= 1 << ((q2 - T[b2]) & 63)
                            rows[a3] ^= 1 << ((q3 - T[a3]) & 63)
                            rows[b3] ^= 1 << ((q3 - T[b3]) & 63)
                            if wb_state(rows) != 6:
                                continue
                            P = rows[0] ^ rows[1] ^ rows[2] ^ rows[3] ^ rows[4]
                            if P.bit_count() == 4 and (P ^ rotl64(P, r)).bit_count() == 2:
                                _add(rows)
    return hist


def count_8bit_near_kernel(u: int, r: int, s: int, T: tuple[int, ...], max_bb: int = 22) -> Counter:
    """
    Đếm chính xác trạng thái 8-bit sát kernel có số nhánh <= max_bb (chủ yếu ô (8, 14) với B_b = 22)
    bằng Meet-in-the-Middle 2 + 2 bước cho cả 2 nhánh (P=0, wb(F)=2) và (Q=0, wb(E)=2).
    """
    pairs = [(a, b) for a in range(5) for b in range(5) if a != b]
    seen: set[tuple[int, ...]] = set()
    hist: Counter = Counter()

    # Nhánh 1: P = 0, đường đi mở 4 bước có tổng độ dịch == s hoặc 64 - s
    diffs_p = [(T[b] - T[a]) & 63 for a, b in pairs]
    sum2_p: list[list[tuple[int, int, int, int, int]]] = [[] for _ in range(64)]
    for p1, (a1, b1) in enumerate(pairs):
        d1 = diffs_p[p1]
        tb1 = T[b1]
        for p2, (a2, b2) in enumerate(pairs):
            if b1 == a2:
                continue
            c2 = (tb1 - T[a2]) & 63
            sum2_p[(d1 + diffs_p[p2]) & 63].append((a1, b1, a2, b2, c2))

    for target in (s, (64 - s) & 63):
        for sv in range(64):
            l1 = sum2_p[sv]
            l2 = sum2_p[(target - sv) & 63]
            if not l1 or not l2:
                continue
            for a1, b1, a2, b2, c2 in l1:
                tb2 = T[b2]
                m2 = 1 << c2
                for a3, b3, a4, b4, _ in l2:
                    if b2 == a3:
                        continue
                    c3 = (c2 + tb2 - T[a3]) & 63
                    c4 = (c3 + T[b3] - T[a4]) & 63
                    rows = [0, 0, 0, 0, 0]
                    rows[a1] ^= 1
                    rows[b1] ^= 1
                    rows[a2] ^= m2
                    rows[b2] ^= m2
                    m3 = 1 << c3
                    rows[a3] ^= m3
                    rows[b3] ^= m3
                    m4 = 1 << c4
                    rows[a4] ^= m4
                    rows[b4] ^= m4
                    if wb_state(rows) == 8:
                        wo = wb_state(stcpm_apply(tuple(rows), u, r, s, T))
                        if 8 + wo <= max_bb:
                            cs = canonical_state(rows)
                            if cs not in seen:
                                seen.add(cs)
                                hist[(8, wo)] += 1

    # Nhánh 2: Q = 0, đường đi mở 4 bước trên P có khoảng cách 2 đầu == r hoặc 64 - r
    diffs_q = [(T[a] - T[b]) & 63 for a, b in pairs]
    sum2_q: list[list[tuple[int, int, int, int, int]]] = [[] for _ in range(64)]
    for p1, (a1, b1) in enumerate(pairs):
        d1 = diffs_q[p1]
        tb1 = T[b1]
        for p2, (a2, b2) in enumerate(pairs):
            if b1 == a2:
                continue
            q2 = (T[a2] - tb1) & 63
            sum2_q[(d1 + diffs_q[p2]) & 63].append((a1, b1, a2, b2, q2))

    for target in (r, (64 - r) & 63):
        for sv in range(64):
            l1 = sum2_q[sv]
            l2 = sum2_q[(target - sv) & 63]
            if not l1 or not l2:
                continue
            for a1, b1, a2, b2, q2 in l1:
                tb2 = T[b2]
                m1a = 1 << ((-T[a1]) & 63)
                m1b = 1 << ((-T[b1]) & 63)
                m2a = 1 << ((q2 - T[a2]) & 63)
                m2b = 1 << ((q2 - tb2) & 63)
                for a3, b3, a4, b4, _ in l2:
                    if b2 == a3:
                        continue
                    q3 = (q2 + T[a3] - tb2) & 63
                    q4 = (q3 + T[a4] - T[b3]) & 63
                    rows = [0, 0, 0, 0, 0]
                    rows[a1] ^= m1a
                    rows[b1] ^= m1b
                    rows[a2] ^= m2a
                    rows[b2] ^= m2b
                    rows[a3] ^= 1 << ((q3 - T[a3]) & 63)
                    rows[b3] ^= 1 << ((q3 - T[b3]) & 63)
                    rows[a4] ^= 1 << ((q4 - T[a4]) & 63)
                    rows[b4] ^= 1 << ((q4 - T[b4]) & 63)
                    if wb_state(rows) == 8:
                        wo = wb_state(stcpm_apply(tuple(rows), u, r, s, T))
                        if 8 + wo <= max_bb:
                            cs = canonical_state(rows)
                            if cs not in seen:
                                seen.add(cs)
                                hist[(8, wo)] += 1
    return hist


def _worker_10bit_near_kernel(args: tuple[int, int, int, tuple[int, ...], int, list[int]]) -> dict[tuple[int, ...], int]:
    """
    Worker Meet-in-the-Middle (2 + 3 bước) sinh trạng thái 10-bit sát kernel
    (P=0, wb(F)=2 hoặc Q=0, wb(E)=2) cho cả hai nhánh, giúp lấy đầy đủ các ô (10, 14..20).
    """
    u, r, s, T, max_wo, sv_list = args
    pairs = [(a, b) for a in range(5) for b in range(5) if a != b]
    found: dict[tuple[int, ...], int] = {}

    # Nhánh 1: P = 0, đường đi mở 5 bước có tổng độ dịch == s hoặc 64 - s
    diffs_p = [(T[b] - T[a]) & 63 for a, b in pairs]
    sum2_p: list[list[tuple[int, int, int, int, int]]] = [[] for _ in range(64)]
    for p1, (a1, b1) in enumerate(pairs):
        d1 = diffs_p[p1]
        tb1 = T[b1]
        for p2, (a2, b2) in enumerate(pairs):
            if b1 == a2:
                continue
            c2 = (tb1 - T[a2]) & 63
            sum2_p[(d1 + diffs_p[p2]) & 63].append((a1, b1, a2, b2, c2))

    sum3_p: list[list[tuple[int, int, int, int, int, int, int, int]]] = [[] for _ in range(64)]
    for p3, (a3, b3) in enumerate(pairs):
        d3 = diffs_p[p3]
        tb3 = T[b3]
        for p4, (a4, b4) in enumerate(pairs):
            if b3 == a4:
                continue
            d34 = (d3 + diffs_p[p4]) & 63
            dc34 = (tb3 - T[a4]) & 63
            tb4 = T[b4]
            for p5, (a5, b5) in enumerate(pairs):
                if b4 == a5:
                    continue
                dc45 = (tb4 - T[a5]) & 63
                sum3_p[(d34 + diffs_p[p5]) & 63].append((a3, b3, a4, b4, a5, b5, dc34, dc45))

    for target in (s, (64 - s) & 63):
        for sv in sv_list:
            l1 = sum2_p[sv]
            l2 = sum3_p[(target - sv) & 63]
            if not l1 or not l2:
                continue
            for a1, b1, a2, b2, c2 in l1:
                tb2 = T[b2]
                m2 = 1 << c2
                for a3, b3, a4, b4, a5, b5, dc34, dc45 in l2:
                    if b2 == a3:
                        continue
                    c3 = (c2 + tb2 - T[a3]) & 63
                    c4 = (c3 + dc34) & 63
                    c5 = (c4 + dc45) & 63
                    rows = [0, 0, 0, 0, 0]
                    rows[a1] ^= 1
                    rows[b1] ^= 1
                    rows[a2] ^= m2
                    rows[b2] ^= m2
                    m3 = 1 << c3
                    rows[a3] ^= m3
                    rows[b3] ^= m3
                    m4 = 1 << c4
                    rows[a4] ^= m4
                    rows[b4] ^= m4
                    m5 = 1 << c5
                    rows[a5] ^= m5
                    rows[b5] ^= m5
                    if wb_state(rows) == 10:
                        wo = wb_state(stcpm_apply(tuple(rows), u, r, s, T))
                        if wo <= max_wo:
                            cs = canonical_state(rows)
                            if cs not in found:
                                found[cs] = wo

    # Nhánh 2: Q = 0, đường đi mở 5 bước trên P có khoảng cách 2 đầu == r hoặc 64 - r
    diffs_q = [(T[a] - T[b]) & 63 for a, b in pairs]
    sum2_q: list[list[tuple[int, int, int, int, int]]] = [[] for _ in range(64)]
    for p1, (a1, b1) in enumerate(pairs):
        d1 = diffs_q[p1]
        tb1 = T[b1]
        for p2, (a2, b2) in enumerate(pairs):
            if b1 == a2:
                continue
            q2 = (T[a2] - tb1) & 63
            sum2_q[(d1 + diffs_q[p2]) & 63].append((a1, b1, a2, b2, q2))

    sum3_q: list[list[tuple[int, int, int, int, int, int, int, int]]] = [[] for _ in range(64)]
    for p3, (a3, b3) in enumerate(pairs):
        d3 = diffs_q[p3]
        tb3 = T[b3]
        for p4, (a4, b4) in enumerate(pairs):
            if b3 == a4:
                continue
            d34 = (d3 + diffs_q[p4]) & 63
            dq34 = (T[a4] - tb3) & 63
            tb4 = T[b4]
            for p5, (a5, b5) in enumerate(pairs):
                if b4 == a5:
                    continue
                dq45 = (T[a5] - tb4) & 63
                sum3_q[(d34 + diffs_q[p5]) & 63].append((a3, b3, a4, b4, a5, b5, dq34, dq45))

    for target in (r, (64 - r) & 63):
        for sv in sv_list:
            l1 = sum2_q[sv]
            l2 = sum3_q[(target - sv) & 63]
            if not l1 or not l2:
                continue
            for a1, b1, a2, b2, q2 in l1:
                tb2 = T[b2]
                m1a = 1 << ((-T[a1]) & 63)
                m1b = 1 << ((-T[b1]) & 63)
                m2a = 1 << ((q2 - T[a2]) & 63)
                m2b = 1 << ((q2 - tb2) & 63)
                for a3, b3, a4, b4, a5, b5, dq34, dq45 in l2:
                    if b2 == a3:
                        continue
                    q3 = (q2 + T[a3] - tb2) & 63
                    q4 = (q3 + dq34) & 63
                    q5 = (q4 + dq45) & 63
                    rows = [0, 0, 0, 0, 0]
                    rows[a1] ^= m1a
                    rows[b1] ^= m1b
                    rows[a2] ^= m2a
                    rows[b2] ^= m2b
                    rows[a3] ^= 1 << ((q3 - T[a3]) & 63)
                    rows[b3] ^= 1 << ((q3 - T[b3]) & 63)
                    rows[a4] ^= 1 << ((q4 - T[a4]) & 63)
                    rows[b4] ^= 1 << ((q4 - T[b4]) & 63)
                    rows[a5] ^= 1 << ((q5 - T[a5]) & 63)
                    rows[b5] ^= 1 << ((q5 - T[b5]) & 63)
                    if wb_state(rows) == 10:
                        wo = wb_state(stcpm_apply(tuple(rows), u, r, s, T))
                        if wo <= max_wo:
                            cs = canonical_state(rows)
                            if cs not in found:
                                found[cs] = wo
    return found


def count_10bit_near_kernel(
    u: int, r: int, s: int, T: tuple[int, ...], ex: ProcessPoolExecutor, n_workers: int, max_wo: int = 20
) -> Counter:
    """Điều phối đếm trạng thái 10-bit sát kernel song song đa luồng."""
    chunks = [list(range(i, 64, n_workers)) for i in range(n_workers)]
    args = [(u, r, s, T, max_wo, ch) for ch in chunks if ch]
    global_found: dict[tuple[int, ...], int] = {}
    for sub in ex.map(_worker_10bit_near_kernel, args):
        for cs, wo in sub.items():
            if cs not in global_found:
                global_found[cs] = wo
    hist: Counter = Counter()
    for wo in global_found.values():
        hist[(10, wo)] += 1
    return hist


# ==============================================================================
# TỔNG HỢP ĐÁNH GIÁ & IN HÌNH 3.1 (w_in = 1..10, w_out = 6..32)
# ==============================================================================

def evaluate_parameter_set(
    name: str,
    R_theta: tuple[int, ...],
    ex: ProcessPoolExecutor,
    n_workers: int,
    max_wo: int = 32,
):
    """
    Tính biểu đồ trọng số bit 2 chiều cho đầu vào w_in = 1..10 và đầu ra w_out <= 32:
      - Hàng w_in = 1, 2, 3, 4: vét cạn chính xác 100% toàn bộ w_out = 1..32.
      - Hàng w_in = 6, 8, 10  : trong kernel (6, 8, 10-bit) + sát kernel (6, 8, 10-bit).
      - Đồng thời lưu biểu đồ nhánh 1 chiều chính xác H_b(w) cho vùng w <= 22.
    """
    u, r, s = R_theta[0], R_theta[1], R_theta[2]
    T = R_theta[3:]
    t0 = time.perf_counter()

    # 1. Vét cạn chính xác 100% cho w_in = 1, 2, 3, 4 trên toàn bộ w_out <= 32
    h123 = exhaust_1_2_3_bit(u, r, s, T, max_bb=max_wo + 3)
    h4 = exhaust_4bit_exact(u, r, s, T, ex, max_wo=max_wo)

    # 2. Trong kernel: 6-bit, 8-bit, 10-bit
    n6_k = count_6bit_kernel(T)
    n8_k = count_8bit_kernel(T)
    n10_k = count_10bit_kernel(T, ex, n_workers)

    # 3. Sát kernel: 6-bit (w_out <= 16), 8-bit (w_out <= 18), 10-bit (w_out <= 20)
    h6_sk = count_6bit_near_kernel(u, r, s, T, max_bb=26)
    h8_sk = count_8bit_near_kernel(u, r, s, T, max_bb=28)
    h10_sk = count_10bit_near_kernel(u, r, s, T, ex, n_workers, max_wo=20)

    # Hợp nhất bảng 2 chiều cho w_in = 1..10, w_out = 1..32
    grid10: Counter = Counter()
    for (wi, wo), cnt in h123.items():
        if 1 <= wi <= 10 and wo <= max_wo:
            grid10[(wi, wo)] = cnt
    for (wi, wo), cnt in h4.items():
        if wo <= max_wo:
            grid10[(4, wo)] = cnt

    grid10[(6, 6)] = n6_k
    grid10[(8, 8)] = n8_k
    grid10[(10, 10)] = n10_k
    for (wi, wo), cnt in h6_sk.items():
        if wo <= max_wo:
            grid10[(6, wo)] = cnt
    for (wi, wo), cnt in h8_sk.items():
        if wo <= max_wo:
            grid10[(8, wo)] = cnt
    for (wi, wo), cnt in h10_sk.items():
        if wo <= max_wo:
            grid10[(10, wo)] = cnt

    # Tính biểu đồ số nhánh 1 chiều H_b(w) chính xác cho vùng w <= 22 (dùng đối xứng Định lý 3)
    hb_1d: Counter = Counter()
    for (wi, wo), cnt in grid10.items():
        if wi <= wo and wi + wo <= 22:
            hb_1d[wi + wo] += cnt if wi == wo else 2 * cnt

    elapsed = time.perf_counter() - t0
    return {
        "name": name,
        "R_theta": R_theta,
        "grid10": grid10,
        "hb_1d": hb_1d,
        "kernel": (n6_k, n8_k, n10_k),
        "elapsed": elapsed,
    }


def format_histogram_2d(res: dict) -> str:
    """
    Định dạng biểu đồ trọng số bit 2 chiều (Hình 3.1) liền 1 khung ngang duy nhất:
      - Hàng: trọng số đầu vào w_in = 1..10.
      - Cột : trọng số đầu ra w_out = 1..23.
    """
    g = res["grid10"]
    cols = list(range(1, 24))
    width = 6
    sep = "  " + "-" * (10 + width * len(cols))
    lines = [
        f"\n  HÌNH 3.1 — {res['name']}",
        f"  R_theta = {res['R_theta']}  |  Kernel: (6-bit = {res['kernel'][0]}, 8-bit = {res['kernel'][1]}, 10-bit = {res['kernel'][2]})  |  Thời gian: {res['elapsed']:.2f}s",
        sep,
        "  in \\ out |" + "".join(f"{c:>{width}d}" for c in cols),
        sep,
    ]
    for wi in range(1, 11):
        row_s = f"  {wi:>6d}   |"
        for wo in cols:
            v = g.get((wi, wo), 0)
            row_s += f"{v:>{width}d}" if v > 0 else f"{'.':>{width}s}"
        lines.append(row_s)
    lines.append(sep)
    return "\n".join(lines) + "\n"


def main() -> None:
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

    t_wall = time.perf_counter()
    n_workers = max(1, os.cpu_count() or 4)

    print("=" * 116, flush=True)
    print("  CHƯƠNG TRÌNH TÍNH HÌNH 3.1 — BIỂU ĐỒ TRỌNG SỐ BIT 2 CHIỀU (w_in = 1..10, w_out = 1..23)", flush=True)
    print("=" * 116, flush=True)

    results = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for name, r_th in PARAMETER_SETS:
            print(f"  Đang tính toán chính xác cho: {name} {r_th} ...", flush=True)
            res = evaluate_parameter_set(name, r_th, ex, n_workers, max_wo=23)
            results.append(res)
            print(f"  -> Hoàn tất trong {res['elapsed']:.2f} giây!", flush=True)

    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
    os.makedirs(out_dir, exist_ok=True)

    hist_parts = [
        "=" * 116,
        "  HÌNH 3.1: BIỂU ĐỒ TRỌNG SỐ BIT 2 CHIỀU CHO STCPM (w_in = 1..10, w_out = 1..23)",
        "  - Hàng w_in = 1, 2, 3, 4: vét cạn chính xác 100% trên toàn bộ w_out = 1..23.",
        "  - Hàng w_in = 6, 8, 10  : chính xác 100% phần trong kernel (0,0) + sát kernel (0,2)/(2,0).",
        "  - Toàn bộ vùng số nhánh B_b = w_in + w_out <= 22 là CHÍNH XÁC TUYỆT ĐỐI 100%.",
        "=" * 116,
    ]
    for res in results:
        hist_parts.append(format_histogram_2d(res))

    hist_text = "\n".join(hist_parts)
    print("\n" + hist_text, flush=True)

    out_file = os.path.join(out_dir, "histogram_2d.txt")
    with open(out_file, "w", encoding="utf-8") as f:
        f.write(hist_text + "\n")

    print(f"\n  -> Đã lưu Hình 3.1 tại : {out_file}", flush=True)
    print(f"  -> Tổng thời gian chạy : {time.perf_counter() - t_wall:.2f} giây!", flush=True)


if __name__ == "__main__":
    main()
