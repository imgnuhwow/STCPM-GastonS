# ==============================================================================
# Chuong trinh Python dieu khien tim vet VI SAI va TUYEN TINH TOAN CUC
# (khong ep cung trang thai kernel) cho hoan vi Gaston-S va cac bo tham so moi
# bang MiniZinc (Chuffed).
#
# Thu muc: D:/STCPM/Trien_Khai/global_trail_search/search_global_trails.py
#
# Tinh nang:
#   - Nhap truc tiep cac thong so qua menu tuong tac (hoac tham so dong lenh):
#       * Bo tham so      : gaston_s (1), set1_n8_137 (2), set2_n8_138 (3), hoac all (4)
#       * Che do tim kiem : Tuyen tinh (1), Vi sai (2), hoac Ca hai (3)
#       * So vong (nr)    : Chon nhanh 2 / 3 / 4 vong hoac nhap so vong bat ky >= 2
#       * Thoi gian gioi han (giay): 0 = khong gioi han
#       * Khu doi xung dich vong ngang 64 cot (y/n): giam khong gian 64 lan
#         ma khong lam mat nghiem toi uu
#       * Nguong trong so toi da (tuy chon, 0 = mac dinh 320): cho phep kiem tra
#         nhanh can (vd: nhap 24 de tim nhanh vet 2 vong trong so <= 24)
#   - Tu dong sinh mo hinh MiniZinc (.mzn) theo dung R_theta va R_e = R_w cua
#     tung bo tham so + bang LAT/DDT cua S-box chi 5 bit.
#   - Tu dong tim minizinc.exe tren Windows (khong can export PATH thu cong)
#     hoac dung minizinc trong PATH tren Git Bash / Linux.
#   - Hien thi truc tiep cac nghiem tim thay len man hinh, ho tro Ctrl+C an toan,
#     tu dong luu file ket qua kem khung tom tat tieng Viet khong dau.
# ==============================================================================

import argparse
import os
import re
import shutil
import subprocess
import sys
import time


BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(BASE_DIR, "results")
KERNEL_SEARCH_DIR = os.path.join(os.path.dirname(BASE_DIR), "kernel_trail_search")
if KERNEL_SEARCH_DIR not in sys.path:
    sys.path.insert(0, KERNEL_SEARCH_DIR)

from generate_kernel_states import PARAMETER_PRESETS
from search_kernel_trails import (
    GASTON_S_SBOX,
    build_ddt_mzn_table,
    build_lat_mzn_table,
    build_mzn_body,
)

PRESET_ORDER = ("gaston_s", "set1_n8_137", "set2_n8_138")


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


def annotate_mzn_stats(raw_output: str) -> str:
    """Bo sung chu thich tieng Viet ben canh cac dong thong ke %%%mzn-stat cho de doc."""
    annotated_lines = []
    for line in raw_output.splitlines():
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
    suffix = "\n" if raw_output.endswith("\n") else ""
    return "\n".join(annotated_lines) + suffix


def find_minizinc() -> str:
    """Tim duong dan thuc thi minizinc tren PATH hoac cac vi tri cai dat pho bien."""
    exe_path = shutil.which("minizinc")
    if exe_path:
        return exe_path

    candidates = [
        os.path.join(os.environ.get("LOCALAPPDATA", ""), "Programs", "MiniZinc", "minizinc.exe"),
        r"C:\Program Files\MiniZinc\minizinc.exe",
        r"C:\Program Files (x86)\MiniZinc\minizinc.exe",
    ]
    for path in candidates:
        if path and os.path.isfile(path):
            return path

    print("[LOI] Khong tim thay chuong trinh MiniZinc (minizinc / minizinc.exe).")
    print("Vui long cai MiniZinc hoac them thu muc chua minizinc vao bien moi truong PATH.")
    sys.exit(1)


def build_runtime_mzn(
    preset_key: str,
    mode: str,
    num_rounds: int,
    break_symmetry: bool,
    max_weight: int,
) -> str:
    """
    Sinh mo hinh MiniZinc (.mzn) dong theo dung R_theta va R_e = R_w cua bo
    tham so da chon, dong thoi:
      1. Dieu chinh search_ann theo dung so vong nr (chay chieu thuan tu vong 0
         de ho tro moi nr >= 2 va tranh nghen lan truyen nguoc).
      2. Noi bang LAT (linear) hoac DDT (diff) cua S-box chi 5 bit.
      3. Bo sung rang buoc khu doi xung ngang 64 cot (neu duoc chon) va
         nguong obj <= max_weight * 100 (neu max_weight > 0).
    """
    preset = PARAMETER_PRESETS[preset_key]
    content = build_mzn_body(preset["r_theta"], preset["r_rho"], mode, preset["label"])

    # 1. Thay search_ann phu hop voi num_rounds (R = num_rounds - 1).
    round_searches = [
        f"    int_search(row(sboxes,{k}), random_order, indomain_min, complete),"
        for k in range(min(2, num_rounds))
    ]
    new_search_ann = (
        "search_ann = seq_search([\n"
        + "\n".join(round_searches)
        + "\n    int_search(array1d(prb), occurrence, indomain_min, complete)]);"
    )
    content, n_search_replaced = re.subn(
        r"search_ann\s*=\s*seq_search\(\[[\s\S]*?\]\);",
        new_search_ann,
        content,
        count=1,
    )
    if n_search_replaced != 1:
        print("[LOI] Khong cap nhat duoc khoi search_ann trong file .mzn.")
        sys.exit(1)

    # 2. Gan bang LAT (linear) hoac DDT (diff)
    _, table_text = (
        build_lat_mzn_table(GASTON_S_SBOX)
        if mode == "linear"
        else build_ddt_mzn_table(GASTON_S_SBOX)
    )
    content = content + table_text

    # 3. Bo sung rang buoc tuy chon (khu doi xung / gioi han trong so)
    extra_constraints = []
    if break_symmetry:
        # Khong lam mat nghiem toi uu vi moi tang cua hoan vi bat bien theo dich
        # vong ngang 64 cot va moi vet khac 0 deu co it nhat 1 S-box tich cuc o vong 0.
        extra_constraints.append("constraint checkActive([statestart[0,i,0] | i in 0..4]);")
    if max_weight > 0:
        extra_constraints.append(f"constraint obj <= {max_weight * 100};")

    if extra_constraints:
        content = (
            content
            + "\n% Rang buoc bo sung tu search_global_trails.py\n"
            + "\n".join(extra_constraints)
            + "\n"
        )

    preset_dir = os.path.join(RESULTS_DIR, preset_key)
    os.makedirs(preset_dir, exist_ok=True)
    runtime_mzn = os.path.join(preset_dir, f"_model_{preset_key}_{mode}_{num_rounds}r.mzn")
    with open(runtime_mzn, "w", encoding="utf-8", newline="\n") as f:
        f.write(content)
    return runtime_mzn


def build_summary_header(
    preset_key: str,
    mode: str,
    num_rounds: int,
    time_limit_sec: int,
    break_symmetry: bool,
    max_weight: int,
    interrupted: bool,
    elapsed_sec: float,
    raw_output: str,
) -> str:
    """Tao khung tom tat ket qua bang tieng Viet khong dau de chen vao dau file ket qua."""
    preset = PARAMETER_PRESETS[preset_key]
    mode_upper = "TUYEN TINH" if mode == "linear" else "VI SAI"
    mode_desc = (
        "Tuyen tinh (Linear trail - toan cuc)"
        if mode == "linear"
        else "Vi sai (Differential trail - toan cuc)"
    )

    is_unsat = "UNSATISFIABLE" in raw_output
    is_optimal = "==========" in raw_output and not is_unsat
    is_timeout = "Time limit exceeded" in raw_output

    objs = re.findall(r"Tong trong so \(x100\):\s*(\d+)", raw_output)
    if not objs:
        objs = re.findall(r"objective=(\d+)", raw_output)
    sboxes = re.findall(r"So S-box tich cuc moi vong:\s*(\[[^\]]+\])", raw_output)
    nodes = re.findall(r"nodes=(\d+)", raw_output)
    failures = re.findall(r"failures=(\d+)", raw_output)

    if is_unsat:
        status = "VO NGHIEM (UNSATISFIABLE)"
    elif is_optimal:
        status = "DA CHUNG MINH TOI UU TOAN CUC (OPTIMAL)"
    elif interrupted:
        status = "DA DUNG BOI NGUOI DUNG (Ctrl+C) - CHUA CHUNG MINH TOI UU"
    elif is_timeout:
        status = "HET THOI GIAN GIOI HAN (TIMEOUT) - CHUA CHUNG MINH TOI UU"
    else:
        status = "HOAN TAT"

    lines = [
        "================================================================================",
        f"  KET QUA TIM VET {mode_upper} TOAN CUC ({num_rounds} VONG) - {preset['label'].upper()}",
        "================================================================================",
        f"  Bo tham so            : {preset['label']} [{preset_key}]",
        f"  R_theta               : {preset['r_theta']}",
        f"  R_e = R_w             : {preset['r_rho']}",
        f"  Che do                : {mode_desc}",
        f"  So vong (nr)          : {num_rounds}",
        f"  Gioi han thoi gian    : {'Khong gioi han' if time_limit_sec == 0 else f'{time_limit_sec} giay'}",
        f"  Khu doi xung 64 cot   : {'Co (bat)' if break_symmetry else 'Khong (tat)'}",
        f"  Nguong trong so max   : {'Mac dinh (320)' if max_weight == 0 else str(max_weight)}",
        f"  Trang thai giai       : {status}",
        f"  So nghiem tim thay    : {len(objs)}",
    ]

    if sboxes:
        lines.append(f"  So S-box tich cuc     : {sboxes[-1]}")
    if objs:
        final_obj = int(objs[-1])
        lines.append(f"  Tong trong so (x100)  : {final_obj}  -->  Trong so thuc te = {final_obj / 100.0:g}")
    elif not is_unsat:
        lines.append("  Tong trong so         : Chua tim thay nghiem nao trong thoi gian chay")

    time_info = f"{elapsed_sec:.2f} giay"
    if nodes and failures:
        time_info += f" (so nut duyet: {nodes[-1]}, quay lui: {failures[-1]})"
    lines.append(f"  Thoi gian chay thuc te: {time_info}")
    lines.extend([
        "================================================================================",
        "",
        "--- CHI TIET LOI GIAI TU MINIZINC (CHUFFED) ---",
        "",
    ])
    return "\n".join(lines)


def run_mode(
    minizinc_exe: str,
    preset_key: str,
    mode: str,
    num_rounds: int,
    time_limit_sec: int,
    break_symmetry: bool,
    max_weight: int,
) -> dict:
    """Bien dich va chay MiniZinc cho 1 bo tham so va 1 che do ('linear' hoac 'diff')."""
    preset = PARAMETER_PRESETS[preset_key]
    label = "TUYEN TINH" if mode == "linear" else "VI SAI"
    mzn_path = build_runtime_mzn(preset_key, mode, num_rounds, break_symmetry, max_weight)

    preset_dir = os.path.join(RESULTS_DIR, preset_key)
    os.makedirs(preset_dir, exist_ok=True)
    max_suffix = f"_max{max_weight}" if max_weight > 0 else ""
    sym_suffix = "_sym" if break_symmetry else ""
    result_path = os.path.join(preset_dir, f"{preset_key}_{mode}_{num_rounds}r{sym_suffix}{max_suffix}.txt")

    cmd = [
        minizinc_exe,
        "--solver",
        "chuffed",
        "-a",
        "-D",
        f"nr = {num_rounds};",
        "--output-time",
        "--statistics",
    ]
    if time_limit_sec > 0:
        cmd.extend(["--time-limit", str(time_limit_sec * 1000)])
    cmd.append(mzn_path)

    print("")
    print("================================================================================")
    print(f"[{preset_key} | {label}] Bat dau tim vet toan cuc {num_rounds} vong...")
    print(f"  Bo tham so: {preset['label']}")
    print(f"  R_theta   : {preset['r_theta']} | R_e = R_w: {preset['r_rho']}")
    print(f"  Mo hinh   : {os.path.basename(mzn_path)}")
    print(f"  Gioi han  : {'Khong gioi han (nhan Ctrl+C de dung)' if time_limit_sec == 0 else f'{time_limit_sec} giay'}")
    print(f"  Ket qua   : {result_path}")
    print("================================================================================", flush=True)

    t0 = time.perf_counter()
    raw_lines = []
    interrupted = False
    num_solutions = 0

    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=1,
    )

    try:
        assert proc.stdout is not None
        for line in proc.stdout:
            raw_lines.append(line)
            clean = line.strip()
            # In ngay cac moc quan trong len man hinh de theo doi tien do gon gang
            if clean.startswith("So S-box tich cuc moi vong:"):
                num_solutions += 1
                print(f"  [{label}] Nghiem #{num_solutions} ({time.perf_counter() - t0:.2f}s): {clean}", flush=True)
            elif clean in ("==========", "=====UNSATISFIABLE=====", "% Time limit exceeded!"):
                print(f"  [{label}] Trang thai: {clean} ({time.perf_counter() - t0:.2f}s)", flush=True)
        proc.wait()
    except KeyboardInterrupt:
        interrupted = True
        print(f"\n  [{label}] Nhan Ctrl+C -> dang dung MiniZinc va luu cac nghiem da tim duoc...", flush=True)
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()

    elapsed_sec = time.perf_counter() - t0
    stderr_text = proc.stderr.read() if proc.stderr is not None else ""

    # Don file .mzn tam sau khi giai xong de thu muc results/ gon gang
    if os.path.isfile(mzn_path):
        try:
            os.remove(mzn_path)
        except OSError:
            pass

    # Bao loi that neu MiniZinc that bai (bo qua canh bao --time-out binh thuong cua Chuffed)
    real_errors = [
        line for line in stderr_text.splitlines()
        if line.strip() and "--time-out flag has recently been changed" not in line
    ]
    if proc.returncode not in (0, None) and not interrupted and real_errors:
        print(f"  [LOI MINIZINC] (ma thoat {proc.returncode}):")
        for line in real_errors:
            print("   ", line)

    raw_output = "".join(raw_lines)
    header = build_summary_header(
        preset_key=preset_key,
        mode=mode,
        num_rounds=num_rounds,
        time_limit_sec=time_limit_sec,
        break_symmetry=break_symmetry,
        max_weight=max_weight,
        interrupted=interrupted,
        elapsed_sec=elapsed_sec,
        raw_output=raw_output,
    )

    annotated_output = annotate_mzn_stats(raw_output)
    with open(result_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(header)
        f.write(annotated_output)

    objs = re.findall(r"Tong trong so \(x100\):\s*(\d+)", raw_output)
    final_obj = int(objs[-1]) if objs else None
    is_optimal = "==========" in raw_output and "UNSATISFIABLE" not in raw_output
    is_unsat = "UNSATISFIABLE" in raw_output

    print(f"  -> Da luu ket qua tai: {result_path}", flush=True)
    return {
        "preset": preset_key,
        "mode": mode,
        "result_path": result_path,
        "obj": final_obj,
        "optimal": is_optimal,
        "unsat": is_unsat,
        "elapsed": elapsed_sec,
    }


def prompt_interactive_params():
    """Hien thi menu nhap thong so bang tieng Viet khong dau."""
    print("================================================================================")
    print("  TIM VET TUYEN TINH & VI SAI TOAN CUC (ALL STATES) CHO STCPM / GASTON-S")
    print("================================================================================")
    print("Buoc 1 - Chon bo tham so (R_theta, R_e = R_w):")
    print(f"  [1] gaston_s    : Gaston-S (goc trong do an, R_e = R_w = {PARAMETER_PRESETS['gaston_s']['r_rho']})")
    print(f"  [2] set1_n8_137 : Bo 1 - Lop n8 = 137      (R_e = R_w = {PARAMETER_PRESETS['set1_n8_137']['r_rho']})")
    print(f"  [3] set2_n8_138 : Bo 2 - Lop n8 = 138      (R_e = R_w = {PARAMETER_PRESETS['set2_n8_138']['r_rho']})")
    print("  [4] Ca 3 bo tham so tren (chay lan luot de so sanh)")
    print("--------------------------------------------------------------------------------")

    while True:
        p_choice = input("Nhap lua chon bo tham so (1, 2, 3 hoac 4) [mac dinh 1]: ").strip() or "1"
        if p_choice == "1":
            presets = ["gaston_s"]
            break
        if p_choice == "2":
            presets = ["set1_n8_137"]
            break
        if p_choice == "3":
            presets = ["set2_n8_138"]
            break
        if p_choice == "4":
            presets = list(PRESET_ORDER)
            break
        print("Lua chon khong hop le! Vui long nhap 1, 2, 3 hoac 4.")

    print("--------------------------------------------------------------------------------")
    print("Buoc 2 - Chon che do tim kiem:")
    print("  [1] Tuyen tinh (Linear trail)")
    print("  [2] Vi sai     (Differential trail)")
    print("  [3] Chay ca hai (Tuyen tinh + Vi sai)")
    print("--------------------------------------------------------------------------------")

    while True:
        choice = input("Nhap lua chon che do (1, 2 hoac 3) [mac dinh 1]: ").strip() or "1"
        if choice in ("1", "2", "3"):
            modes = ["linear"] if choice == "1" else (["diff"] if choice == "2" else ["linear", "diff"])
            break
        print("Lua chon khong hop le! Vui long nhap 1, 2 hoac 3.")

    print("--------------------------------------------------------------------------------")
    print("Buoc 3 - Chon so vong toan cuc (nr):")
    print("  [2] 2 vong (nhanh, chung minh toi uu toan cuc)")
    print("  [3] 3 vong (khong gian lon, nen dat gioi han thoi gian)")
    print("  [4] 4 vong")
    print("  (Hoac nhap truc tiep so nguyen >= 2)")
    print("--------------------------------------------------------------------------------")

    while True:
        s_rounds = input("Nhap so vong toan cuc nr (>= 2) [mac dinh 2]: ").strip() or "2"
        if s_rounds.isdigit() and int(s_rounds) >= 2:
            num_rounds = int(s_rounds)
            break
        print("So vong khong hop le! Vui long nhap so nguyen >= 2.")

    while True:
        s_timeout = input("Nhap gioi han thoi gian (giay, nhap 0 = khong gioi han) [mac dinh 60]: ").strip() or "60"
        if s_timeout.isdigit() and int(s_timeout) >= 0:
            time_limit_sec = int(s_timeout)
            break
        print("Thoi gian khong hop le! Vui long nhap so nguyen >= 0.")

    while True:
        s_sym = (input("Bat khu doi xung dich ngang 64 cot de tang toc? (y/n) [mac dinh y]: ").strip() or "y").lower()
        if s_sym in ("y", "yes", "c", "co", "1"):
            break_symmetry = True
            break
        if s_sym in ("n", "no", "k", "khong", "0"):
            break_symmetry = False
            break
        print("Vui long nhap y (co) hoac n (khong).")

    while True:
        s_max = input("Nhap nguong trong so toi da (0 = mac dinh 320, vd 24 cho 2 vong) [mac dinh 0]: ").strip() or "0"
        if s_max.isdigit() and int(s_max) >= 0:
            max_weight = int(s_max)
            break
        print("Nguong trong so khong hop le! Vui long nhap so nguyen >= 0.")

    return presets, modes, num_rounds, time_limit_sec, break_symmetry, max_weight


def main():
    parser = argparse.ArgumentParser(
        description="Tim vet tuyen tinh / vi sai toan cuc cho Gaston-S va cac bo tham so moi (MiniZinc + Chuffed)."
    )
    parser.add_argument(
        "--preset",
        choices=["gaston_s", "set1_n8_137", "set2_n8_138", "all"],
        default="gaston_s",
        help="Bo tham so: gaston_s, set1_n8_137, set2_n8_138 hoac all",
    )
    parser.add_argument("--mode", choices=["linear", "diff", "both"], help="Che do: linear, diff hoac both")
    parser.add_argument("--rounds", type=int, default=2, help="So vong nr (>= 2)")
    parser.add_argument("--timeout", type=int, default=60, help="Gioi han thoi gian (giay), 0 = khong gioi han")
    parser.add_argument("--sym", choices=["y", "n"], default="y", help="Khu doi xung 64 cot: y hoac n")
    parser.add_argument("--max-weight", type=int, default=0, help="Nguong trong so toi da (0 = mac dinh 320)")
    args = parser.parse_args()

    if args.mode is None:
        presets, modes, num_rounds, time_limit_sec, break_symmetry, max_weight = prompt_interactive_params()
    else:
        if args.rounds < 2:
            print("[LOI] So vong --rounds phai >= 2.")
            sys.exit(1)
        if args.timeout < 0 or args.max_weight < 0:
            print("[LOI] --timeout va --max-weight phai >= 0.")
            sys.exit(1)
        presets = list(PRESET_ORDER) if args.preset == "all" else [args.preset]
        modes = ["linear", "diff"] if args.mode == "both" else [args.mode]
        num_rounds = args.rounds
        time_limit_sec = args.timeout
        break_symmetry = args.sym == "y"
        max_weight = args.max_weight

    minizinc_exe = find_minizinc()
    summary_results = []
    for preset_key in presets:
        for mode in modes:
            res = run_mode(
                minizinc_exe=minizinc_exe,
                preset_key=preset_key,
                mode=mode,
                num_rounds=num_rounds,
                time_limit_sec=time_limit_sec,
                break_symmetry=break_symmetry,
                max_weight=max_weight,
            )
            summary_results.append(res)

    print("")
    print("================================================================================")
    print("                      TONG KET KET QUA TIM VET TOAN CUC                         ")
    print("================================================================================")
    for res in summary_results:
        label = "TUYEN TINH" if res["mode"] == "linear" else "VI SAI    "
        if res["unsat"]:
            summary = "VO NGHIEM (UNSAT)"
        elif res["obj"] is not None:
            status = "TOI UU" if res["optimal"] else "CHUA TOI UU (tam thoi)"
            summary = f"trong so = {res['obj'] / 100.0:g} (objective={res['obj']}) [{status}]"
        else:
            summary = "Chua tim thay nghiem"
        print(f"  [{res['preset']:<11} | {label}] {num_rounds} vong | {summary} | {res['elapsed']:.2f}s")
        print(f"                             File: {res['result_path']}")
    print("================================================================================")


if __name__ == "__main__":
    main()
