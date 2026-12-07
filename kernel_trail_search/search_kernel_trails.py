# ==============================================================================
# Chuong trinh tim vet tuyen tinh va vet vi sai 3 vong cho hoan vi Gaston-S
# su dung quy hoach rang buoc (MiniZinc + Chuffed) tren cac trang thai kernel
# cua bo tron STCPM.
#
# Pham vi: Chi ho tro bo hoan vi Gaston-S (da loai bo hoan toan SBD).
# Moi truong chay: Linux hoac Git Bash tren Windows.
# ==============================================================================

import math
import os
import re
import sys

# Bang S-box 5 bit (tang phi tuyen chi) cua bo hoan vi Gaston-S
GASTON_S_SBOX = [
    0, 5, 10, 11, 20, 17, 22, 23,
    9, 12, 3, 2, 13, 8, 15, 14,
    18, 21, 24, 27, 6, 1, 4, 7,
    26, 29, 16, 19, 30, 25, 28, 31,
]

# Thu muc luu ket qua cua Gaston-S
RESULTS_DIR = "results"

# Doc hai file khung mo hinh MiniZinc (chua co bang DDT/LAT)
with open("linear_template.mzn", "r", encoding="utf-8") as f:
    LINEAR_TEMPLATE = f.readlines()

with open("diff_template.mzn", "r", encoding="utf-8") as f:
    DIFF_TEMPLATE = f.readlines()


def build_ddt_and_run_diff(sbox, output_dir, kernel_weight):
    """
    Tinh bang phan bo vi sai (DDT) cua S-box Gaston-S, ghep vao diff_template.mzn
    de tao file results/diff.mzn, sau do goi run_diff.sh de giai bang MiniZinc.
    """
    os.makedirs(output_dir, exist_ok=True)
    mzn_path = os.path.join(output_dir, "diff.mzn")

    # 1. Dem so cap (x, x XOR diff_in) cho ra hieu diff_out
    ddt_counts = [0] * (1 << 10)
    for x in range(32):
        for diff_in in range(32):
            out1 = sbox[x]
            out2 = sbox[x ^ diff_in]
            diff_out = out1 ^ out2
            idx = (diff_in << 5) | diff_out
            ddt_counts[idx] += 1

    # 2. Chuyen tan suat thanh trong so xac suat = int(100 * -log2(count / 32))
    num_valid_rows = 0
    for i in range(1024):
        ddt_counts[i] = abs(ddt_counts[i])
        if ddt_counts[i] != 0:
            ddt_counts[i] = int(100 * math.log2(32 / ddt_counts[i]))
            num_valid_rows += 1

    # 3. Ghi file diff.mzn hoan chinh (khung mo hinh + mang DDT)
    with open(mzn_path, "w", encoding="utf-8", newline="\n") as out:
        for line in DIFF_TEMPLATE:
            out.write(line)
        out.write("\n")
        out.write(
            f"array [1..{num_valid_rows}, 1..11] of int : DDT = "
            f"array2d(1..{num_valid_rows},1..11,["
        )
        out.write("0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0")
        for diff_in in range(1, 32):
            for diff_out in range(32):
                weight = ddt_counts[(diff_in << 5) | diff_out]
                if weight != 0:
                    out.write(", ")
                    for k in range(5):
                        out.write(f"{(diff_in >> (4 - k)) & 1}, ")
                    for k in range(5):
                        out.write(f"{(diff_out >> (4 - k)) & 1}, ")
                    out.write(str(weight))
        out.write("]);\n")

    print("")
    print("============================================================")
    print(f"[VI SAI] Da tao file mo hinh: {mzn_path} ({num_valid_rows} dong DDT)")
    print(f"[VI SAI] Bat dau chay run_diff.sh voi kernel {kernel_weight} bit...")
    print("============================================================")
    sys.stdout.flush()
    exit_code = os.system(f"sh run_diff.sh {output_dir} {kernel_weight}")
    if exit_code != 0:
        print(f"[LOI] run_diff.sh ket thuc voi ma loi {exit_code}")


def build_lat_and_run_linear(sbox, output_dir, kernel_weight):
    """
    Tinh bang xap xi tuyen tinh (LAT) cua S-box Gaston-S, ghep vao linear_template.mzn
    de tao file results/linear.mzn, sau do goi run_linear.sh de giai bang MiniZinc.
    """
    os.makedirs(output_dir, exist_ok=True)
    mzn_path = os.path.join(output_dir, "linear.mzn")

    # 1. Dem so gia tri dau vao thoa <mask_in, x> == <mask_out, S(x)>
    lat_counts = [0] * (1 << 10)
    for mask_in in range(32):
        for mask_out in range(32):
            for x in range(32):
                y = sbox[x]
                in_bit = bin(x & mask_in).count("1") % 2
                out_bit = bin(y & mask_out).count("1") % 2
                if in_bit == out_bit:
                    # Chi so dat theo thu tu (mask_out, mask_in) de khop mo hinh doi ngau
                    idx = (mask_out << 5) | mask_in
                    lat_counts[idx] += 1

    # 2. Chuyen do lech |count - 16| thanh trong so tuyen tinh = int(100 * -log2(|count-16|/32))
    #    (tuong ung trong so tuong quan binh phuong |c|^2 = 2^-w)
    num_valid_rows = 0
    for i in range(1024):
        bias = abs(lat_counts[i] - 16)
        lat_counts[i] = bias
        if bias != 0:
            lat_counts[i] = int(100 * math.log2(32 / bias))
            num_valid_rows += 1

    # 3. Ghi file linear.mzn hoan chinh (khung mo hinh + mang LAT dat ten DDT trong .mzn)
    with open(mzn_path, "w", encoding="utf-8", newline="\n") as out:
        for line in LINEAR_TEMPLATE:
            out.write(line)
        out.write("\n")
        out.write(
            f"array [1..{num_valid_rows}, 1..11] of int : DDT = "
            f"array2d(1..{num_valid_rows},1..11,["
        )
        out.write("0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0")
        for mask_out in range(1, 32):
            for mask_in in range(32):
                weight = lat_counts[(mask_out << 5) | mask_in]
                if weight != 0:
                    out.write(", ")
                    for k in range(5):
                        out.write(f"{(mask_out >> (4 - k)) & 1}, ")
                    for k in range(5):
                        out.write(f"{(mask_in >> (4 - k)) & 1}, ")
                    out.write(str(weight))
        out.write("]);\n")

    print("")
    print("============================================================")
    print(f"[TUYEN TINH] Da tao file mo hinh: {mzn_path} ({num_valid_rows} dong LAT)")
    print(f"[TUYEN TINH] Bat dau chay run_linear.sh voi kernel {kernel_weight} bit...")
    print("============================================================")
    sys.stdout.flush()
    exit_code = os.system(f"sh run_linear.sh {output_dir} {kernel_weight}")
    if exit_code != 0:
        print(f"[LOI] run_linear.sh ket thuc voi ma loi {exit_code}")


# Chu thich tieng Viet cho cac dong thong ke %%%mzn-stat cua MiniZinc / Chuffed
MZN_STAT_COMMENTS = {
    "paths": "So duong dan bien dich FlatZinc",
    "flatBoolVars": "So bien Boolean sau khi bien dich FlatZinc",
    "flatIntVars": "So bien so nguyen sau khi bien dich FlatZinc",
    "flatIntConstraints": "So rang buoc so nguyen sau khi bien dich FlatZinc",
    "evaluatedReifiedConstraints": "So rang buoc dieu kien (reified) da danh gia",
    "method": "Phuong phap toi uu (minimize = tim gia tri nho nhat)",
    "flatTime": "Thoi gian bien dich mo hinh sang FlatZinc (giay)",
    "nodes": "Tong so nut da duyet tren cay tim kiem",
    "failures": "So lan quay lui do gap nhanh vo nghiem / xung dot",
    "restarts": "So lan khoi dong lai tim kiem (restart)",
    "variables": "Tong so bien trong bo giai Chuffed",
    "intVars": "So bien so nguyen trong bo giai",
    "boolVariables": "So bien Boolean trong bo giai",
    "propagators": "So bo lan truyen rang buoc (propagators)",
    "propagations": "Tong so phep lan truyen rang buoc da thuc hien",
    "peakDepth": "Do sau lon nhat cua cay tim kiem",
    "nogoods": "So menh de xung dot (nogoods) da hoc duoc",
    "backjumps": "So lan nhay lui (backjump) bo qua nhanh vo ich",
    "peakMem": "Bo nho dinh da su dung (MB)",
    "time": "Tong thoi gian chay cua bo giai Chuffed (giay)",
    "initTime": "Thoi gian khoi tao bo giai (giay)",
    "solveTime": "Thoi gian tim kiem thuc te (giay)",
    "objective": "Gia tri ham muc tieu tot nhat (trong so x 100)",
    "optTime": "Thoi gian tim thay nghiem tot nhat cuoi cung (giay)",
    "baseMem": "Bo nho nen cua bo giai (MB)",
    "trailMem": "Bo nho cho ngan xep quay lui (MB)",
    "randomSeed": "Hat giong ngau nhien (random seed)",
    "nSolutions": "Tong so nghiem da tim thay",
}


def annotate_mzn_stats(raw_content):
    """Bo sung chu thich tieng Viet ben canh cac dong thong ke %%%mzn-stat cho de doc."""
    annotated_lines = []
    for line in raw_content.splitlines():
        if line.startswith("%%%mzn-stat:") and "  # " not in line:
            match = re.match(r"^%%%mzn-stat:\s*([A-Za-z0-9_]+)=", line)
            if match:
                key = match.group(1)
                desc = MZN_STAT_COMMENTS.get(key)
                if desc:
                    line = f"{line:<44}  # {desc}"
        elif line.strip() == "% Generated FlatZinc statistics:" and "  # " not in line:
            line = f"{line:<44}  # Thong ke bien dich mo hinh FlatZinc"
        elif line.strip() == "% Time limit exceeded!" and "  # " not in line:
            line = f"{line:<44}  # Het thoi gian gioi han"
        annotated_lines.append(line)
    suffix = "\n" if raw_content.endswith("\n") else ""
    return "\n".join(annotated_lines) + suffix


def prepend_summary_header(file_path, mode, kernel_weight, block_idx, raw_content):
    """
    Chen phan tieu de tom tat bang tieng Viet khong dau len dau moi file
    result_*.txt va them chu thich ben canh cac dong thong ke MiniZinc.
    """
    annotated_content = annotate_mzn_stats(raw_content)

    # Neu file da co tieu de tom tat, chi cap nhat phan chu thich thong ke (neu thieu)
    if annotated_content.startswith("================================================================================"):
        if annotated_content != raw_content:
            with open(file_path, "w", encoding="utf-8", newline="\n") as f:
                f.write(annotated_content)
        return annotated_content

    mode_upper = "TUYEN TINH" if mode == "linear" else "VI SAI"
    mode_desc = "Tuyen tinh (Linear trail)" if mode == "linear" else "Vi sai (Differential trail)"

    is_unsat = "UNSATISFIABLE" in raw_content
    is_optimal = "==========" in raw_content and not is_unsat

    objs = re.findall(r"objective=(\d+)", raw_content)
    sboxes = re.findall(r"So S-box tich cuc moi vong:\s*(\[[^\]]+\])", raw_content)
    n_sols = re.findall(r"nSolutions=(\d+)", raw_content)
    elapsed_list = re.findall(r"% time elapsed:\s*([0-9.]+\s*s)", raw_content)
    nodes = re.findall(r"nodes=(\d+)", raw_content)
    failures = re.findall(r"failures=(\d+)", raw_content)

    header_lines = [
        "================================================================================",
        f"  KET QUA TIM VET {mode_upper} 3 VONG - HOAN VI GASTON-S (KHOI KERNEL SO {block_idx})",
        "================================================================================",
        f"  Che do                : {mode_desc}",
        f"  File trang thai kernel: Sbox_{kernel_weight}.txt (trong so kernel = {kernel_weight} bit)",
    ]

    if is_unsat:
        header_lines.append("  Trang thai giai       : VO NGHIEM (UNSATISFIABLE)")
        header_lines.append("  Ghi chu               : Khoi nay khong thoa rang buoc kernel cua theta.")
    else:
        status = (
            "DA CHUNG MINH TOI UU (OPTIMAL)"
            if is_optimal
            else "TIM THAY NGHIEM (CHUA CHUNG MINH TOI UU / HET GIO)"
        )
        header_lines.append(f"  Trang thai giai       : {status}")
        if n_sols:
            header_lines.append(f"  So nghiem tim thay    : {n_sols[-1]}")
        if sboxes:
            header_lines.append(f"  So S-box tich cuc     : {sboxes[-1]}")
        if objs:
            final_obj = int(objs[-1])
            header_lines.append(
                f"  Tong trong so (x100)  : {final_obj}  -->  Trong so thuc te = {final_obj / 100.0:g}"
            )

    if elapsed_list:
        time_info = elapsed_list[-1].replace("s", "giay")
        if nodes and failures:
            time_info += f" (so nut duyet: {nodes[-1]}, quay lui: {failures[-1]})"
        header_lines.append(f"  Thoi gian giai        : {time_info}")

    header_lines.extend([
        "================================================================================",
        "",
        "--- CHI TIET LOI GIAI TU MINIZINC (CHUFFED) ---",
        "",
    ])

    new_content = "\n".join(header_lines) + annotated_content
    with open(file_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(new_content)
    return new_content


def summarize_results(output_dir, mode, kernel_weight):
    """
    Bo sung tieu de tom tat tieng Viet vao dau moi file result_*.txt,
    sau do tong hop va in ra trong so nho nhat (can tren 3 vong) tim duoc.
    """
    log_dir = os.path.join(
        output_dir, mode, f"rounds3_sbox{kernel_weight}", "logs"
    )
    label = "TUYEN TINH" if mode == "linear" else "VI SAI"

    if not os.path.isdir(log_dir):
        print(f"[{label}] Khong tim thay thu muc ket qua: {log_dir}")
        return

    result_files = sorted(
        [f for f in os.listdir(log_dir) if f.startswith("result_") and f.endswith(".txt")],
        key=lambda name: int(re.search(r"(\d+)", name).group(1)),
    )

    min_obj = None
    best_file = None
    valid_count = 0
    unsat_count = 0

    for filename in result_files:
        block_idx = int(re.search(r"(\d+)", filename).group(1))
        file_path = os.path.join(log_dir, filename)
        with open(file_path, "r", encoding="utf-8", errors="ignore") as f:
            content = f.read()

        content = prepend_summary_header(
            file_path, mode, kernel_weight, block_idx, content
        )

        if "UNSATISFIABLE" in content:
            unsat_count += 1
            continue

        # Lay gia tri objective cuoi cung trong thong ke MiniZinc
        objs = re.findall(r"objective=(\d+)", content)
        if objs:
            val = int(objs[-1])
            valid_count += 1
            if min_obj is None or val < min_obj:
                min_obj = val
                best_file = filename

    print(f"--- TONG KET {label} 3 VONG (kernel {kernel_weight} bit) ---")
    print(f"  Thu muc ket qua : {log_dir}")
    print(f"  So khoi co nghiem: {valid_count} | Vo nghiem (UNSAT): {unsat_count}")
    if min_obj is not None:
        real_weight = min_obj / 100.0
        print(
            f"  Trong so nho nhat: {real_weight:g} "
            f"(objective={min_obj}) tai file {best_file}"
        )
    else:
        print("  Chua tim thay nghiem nao.")


def select_kernel_weight():
    """
    Lay lua chon trong so trang thai kernel (6, 8 hoac 10) tu tham so dong lenh
    hoac nhap truc tiep tu ban phim.
    """
    valid_choices = {6, 8, 10}

    # Neu nguoi dung truyen san tham so (vd: python search_kernel_trails.py 6)
    if len(sys.argv) >= 2:
        try:
            val = int(sys.argv[1])
            if val in valid_choices:
                return val
        except ValueError:
            pass
        print("[LOI] Tham so khong hop le. Chi chap nhan 6, 8 hoac 10.")
        print("Cach dung: python search_kernel_trails.py [6|8|10]")
        sys.exit(1)

    # Hien thi menu tuong tac bang tieng Viet khong dau
    print("============================================================")
    print("  TIM VET TUYEN TINH & VI SAI 3 VONG CHO HOAN VI GASTON-S")
    print("============================================================")
    print("Chon trong so trang thai kernel dau vao:")
    print("  [6]  Sbox_6.txt  - 11 trang thai kernel chuan [Nhanh nhat]")
    print("  [8]  Sbox_8.txt  - 140 trang thai kernel chuan")
    print("  [10] Sbox_10.txt - 1653 trang thai kernel chuan [Rat lau]")
    print("------------------------------------------------------------")

    while True:
        choice = input("Nhap lua chon cua ban (6, 8 hoac 10): ").strip()
        if choice in ("6", "8", "10"):
            return int(choice)
        print("Lua chon khong hop le! Vui long chi nhap 6, 8 hoac 10.")


def main():
    kernel_weight = select_kernel_weight()

    kernel_file = os.path.join(
        "kernel_states", f"Sbox_{kernel_weight}.txt"
    )
    if not os.path.isfile(kernel_file):
        print(f"[LOI] Khong tim thay file dau vao: {kernel_file}")
        print("Hay chay 'python generate_kernel_states.py' truoc de sinh file kernel.")
        sys.exit(1)

    print("")
    print(f"Da chon: Hoan vi Gaston-S | Trang thai kernel trong so {kernel_weight} bit")
    print(f"File trang thai kernel: {kernel_file}")

    # 1. Tim vet tuyen tinh 3 vong
    build_lat_and_run_linear(GASTON_S_SBOX, RESULTS_DIR, kernel_weight)

    # 2. Tim vet vi sai 3 vong
    build_ddt_and_run_diff(GASTON_S_SBOX, RESULTS_DIR, kernel_weight)

    # 3. In bang tong ket ket qua
    print("")
    print("============================================================")
    print("                  KET QUA TONG HOP GASTON-S                 ")
    print("============================================================")
    summarize_results(RESULTS_DIR, "linear", kernel_weight)
    summarize_results(RESULTS_DIR, "diff", kernel_weight)
    print("============================================================")


if __name__ == "__main__":
    main()
