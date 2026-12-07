"""
================================================================================
CHƯƠNG TRÌNH TÍNH HIỆU BIỂU ĐỒ TRỌNG SỐ BIT 2 CHIỀU (w_in = 1..10, w_out = 6..32)
VÀ TỔNG HỢP 1 CHIỀU H_b(w) SO SÁNH TRỰC TIẾP 3 BỘ THAM SỐ R_theta TÌM ĐƯỢC
================================================================================
Lưu tại: D:/STCPM/Trien_Khai/weight_histogram/histogram_diff.py
Đồ án tốt nghiệp - Chương 3 (Mục 3.1.3): Đối chiếu hiệu biểu đồ nhánh bit giữa 3 bộ tham số.
================================================================================
"""

from concurrent.futures import ProcessPoolExecutor
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from histogram_2d import PARAMETER_SETS, evaluate_parameter_set


def format_histogram_diff_2d(res_a: dict, res_b: dict, title: str) -> str:
    """
    Định dạng hiệu biểu đồ trọng số bit 2 chiều liền 1 khung ngang duy nhất (w_in = 1..10, w_out = 1..23):
      - Giá trị âm (-) nghĩa là A ÍT trạng thái yếu hơn B (TỐT HƠN);
      - Giá trị dương (+) nghĩa là A NHIỀU trạng thái yếu hơn B (KÉM HƠN);
      - Ô '.' là bằng nhau (hiệu = 0).
    """
    ga, gb = res_a["grid10"], res_b["grid10"]
    cols = list(range(1, 24))
    width = 6
    sep = "  " + "-" * (10 + width * len(cols))
    lines = [
        f"\n  {title}",
        f"  A = {res_a['name']} {res_a['R_theta']}",
        f"  B = {res_b['name']} {res_b['R_theta']}",
        sep,
        "  in \\ out |" + "".join(f"{c:>{width}d}" for c in cols),
        sep,
    ]
    for wi in range(1, 11):
        row_s = f"  {wi:>6d}   |"
        for wo in cols:
            diff = ga.get((wi, wo), 0) - gb.get((wi, wo), 0)
            row_s += f"{'.':>{width}s}" if diff == 0 else f"{diff:>+{width}d}"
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
    print("  CHƯƠNG TRÌNH TÍNH HIỆU BIỂU ĐỒ TRỌNG SỐ BIT GIỮA 3 BỘ R_theta (w_in = 1..10, w_out = 1..23)", flush=True)
    print("=" * 116, flush=True)

    results = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for name, r_th in PARAMETER_SETS:
            print(f"  Đang tính toán chính xác cho: {name} {r_th} ...", flush=True)
            res = evaluate_parameter_set(name, r_th, ex, n_workers, max_wo=23)
            results.append(res)
            print(f"  -> Hoàn tất trong {res['elapsed']:.2f} giây!", flush=True)

    r1, r2, r3 = results[0], results[1], results[2]
    diff_parts = [
        "=" * 116,
        "  HIỆU BIỂU ĐỒ TRỌNG SỐ BIT 2 CHIỀU GIỮA 3 BỘ THAM SỐ R_theta (w_in = 1..10, w_out = 1..23)",
        "  Ghi chú: Giá trị âm (-) là A TỐT HƠN B; dương (+) là KÉM HƠN; '.' là bằng nhau.",
        "=" * 116,
        format_histogram_diff_2d(r1, r3, "PHẦN 1 — HIỆU 2 CHIỀU: Bộ 1 (n8 = 137)  −  Bộ 3 (Gaston-S, n8 = 140)"),
        format_histogram_diff_2d(r2, r3, "PHẦN 2 — HIỆU 2 CHIỀU: Bộ 2 (n8 = 138)  −  Bộ 3 (Gaston-S, n8 = 140)"),
        format_histogram_diff_2d(r1, r2, "PHẦN 3 — HIỆU 2 CHIỀU: Bộ 1 (n8 = 137)  −  Bộ 2 (n8 = 138)"),
    ]

    ws = sorted({w for r in results for w in r["hb_1d"].keys()})
    diff_parts.append("  PHẦN 4 — TỔNG HỢP 1 CHIỀU THEO SỐ NHÁNH BIT H_b(w) (VÙNG CHÍNH XÁC w <= 22)")
    diff_parts.append("  " + "-" * 100)
    diff_parts.append(
        f"  {'Số nhánh B_b':^12s} | {'Bộ 1 (n8=137)':>14s} | {'Bộ 2 (n8=138)':>14s} | "
        f"{'Bộ 3 (Gaston-S)':>15s} | {'Bộ 1 - GastonS':>15s} | {'Bộ 2 - GastonS':>15s}"
    )
    diff_parts.append("  " + "-" * 100)
    for w in ws:
        v1 = r1["hb_1d"].get(w, 0)
        v2 = r2["hb_1d"].get(w, 0)
        v3 = r3["hb_1d"].get(w, 0)
        diff_parts.append(
            f"  {w:^12d} | {v1:>14,d} | {v2:>14,d} | {v3:>15,d} | {v1 - v3:>+15,d} | {v2 - v3:>+15,d}"
        )
    diff_parts.append("  " + "-" * 100)
    tot1, tot2, tot3 = sum(r1["hb_1d"].values()), sum(r2["hb_1d"].values()), sum(r3["hb_1d"].values())
    diff_parts.append(
        f"  {'TỔNG <= 22':^12s} | {tot1:>14,d} | {tot2:>14,d} | {tot3:>15,d} | "
        f"{tot1 - tot3:>+15,d} | {tot2 - tot3:>+15,d}"
    )
    diff_parts.append("  " + "=" * 100)

    diff_text = "\n".join(diff_parts)
    print("\n" + diff_text, flush=True)

    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
    os.makedirs(out_dir, exist_ok=True)
    out_file = os.path.join(out_dir, "histogram_diff.txt")
    with open(out_file, "w", encoding="utf-8") as f:
        f.write(diff_text + "\n")

    print(f"\n  -> Đã lưu kết quả tại  : {out_file}", flush=True)
    print(f"  -> Tổng thời gian chạy : {time.perf_counter() - t_wall:.2f} giây!", flush=True)


if __name__ == "__main__":
    main()
