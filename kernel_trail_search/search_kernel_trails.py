# ==============================================================================
# Chuong trinh tim vet tuyen tinh va vet vi sai 3 vong cho bo hoan vi STCPM
# (Gaston-S va cac bo tham so R_theta, R_e = R_w tim duoc tu parameter_search)
# su dung quy hoach rang buoc (MiniZinc + Chuffed) tren cac trang thai kernel.
#
# Cach chay:
#   python search_kernel_trails.py                 # Menu tuong tac (mac dinh gaston_s)
#   python search_kernel_trails.py 6               # Gaston-S, kernel 6 bit
#   python search_kernel_trails.py 6 set1_n8_137   # Bo 1 (n8=137), kernel 6 bit
#   python search_kernel_trails.py 8 set1_n8_137   # Bo 1 (n8=137), kernel 8 bit
#   python search_kernel_trails.py 6 set2_n8_138   # Bo 2 (n8=138), kernel 6 bit
# ==============================================================================

from concurrent.futures import ThreadPoolExecutor, as_completed
import math
import os
import re
import shutil
import subprocess
import sys
import time

from generate_kernel_states import PARAMETER_PRESETS, generate_for_preset

# Bang S-box 5 bit (tang phi tuyen chi) cua bo hoan vi Gaston-S
GASTON_S_SBOX = [
    0, 5, 10, 11, 20, 17, 22, 23,
    9, 12, 3, 2, 13, 8, 15, 14,
    18, 21, 24, 27, 6, 1, 4, 7,
    26, 29, 16, 19, 30, 25, 28, 31,
]

# Cau hinh chay MiniZinc mac dinh
NUM_ROUNDS = 3
MAX_JOBS = 12
TIME_LIMIT_MS = 7200000  # 2 gio / khoi


def find_minizinc_executable():
    """Tim duong dan toi file thuc thi minizinc (PATH hoac thu muc cai dat Windows)."""
    found = shutil.which("minizinc")
    if found:
        return found

    candidates = [
        os.path.expandvars(r"%LOCALAPPDATA%\Programs\MiniZinc\minizinc.exe"),
        r"C:\Program Files\MiniZinc\minizinc.exe",
        r"C:\Users\ADMIN\AppData\Local\Programs\MiniZinc\minizinc.exe",
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
    return None


def _rrot_expr(arr_expr, val):
    """Bieu thuc dich vong RRot trong MiniZinc (bo qua neu val == 0)."""
    val = val % 64
    if val == 0:
        return arr_expr
    return f"RRot({arr_expr},{val})"


def build_mzn_body(r_theta, r_rho, mode, label):
    """
    Sinh toan bo than mo hinh MiniZinc (.mzn, chua gom mang DDT/LAT o cuoi)
    cho mot cap tham so bat ky:
      - r_theta = (u, r, s, t0, t1, t2, t3, t4)
      - r_rho   = (e0, e1, e2, e3, e4) voi R_e = R_w
      - mode    = 'diff' (vi sai) hoac 'linear' (tuyen tinh doi ngau)
    """
    u_shift, r_shift, s_shift, t0, t1, t2, t3, t4 = r_theta
    t_vals = (t0, t1, t2, t3, t4)
    e_vals = tuple(r_rho)

    is_linear = (mode == "linear")
    mode_title = "TUYEN TINH" if is_linear else "VI SAI"
    table_name = "LAT" if is_linear else "DDT"

    lines = [
        "% ==============================================================================",
        f"% Mo hinh quy hoach rang buoc (MiniZinc) tim vet {mode_title}",
        f"% Bo tham so: {label}",
        "% Trang thai: 5 hang x 64 cot = 320 bit",
        f"% Tham so   : R_e = R_w = {e_vals}",
        f"%             R_theta   = {tuple(r_theta)}",
        f"% Ghi chu   : Bang {table_name} cua S-box chi (5 bit) duoc noi vao cuoi file nay.",
        "% ==============================================================================",
        'include "globals.mzn";',
        'include "chuffed.mzn";',
        "",
        "int :nr;              % So vong can danh gia (mac dinh nr = 3)",
        "int :wordsize = 64;   % Do dai moi hang (64 bit)",
        "int :bit = 320;       % Tong kich thuoc trang thai (5 x 64 = 320 bit)",
        "int :R = nr - 1;      % Chi so vong chay tu 0 den R",
        "",
        "% Khai bao cac mang trang thai trung gian qua tung tang",
        "array [0..R,0..4, 0..wordsize-1] of var 0..1: statestart; % Truoc tang S-box chi",
        "array [0..R,0..4, 0..wordsize-1] of var 0..1: state_east; % Sau tang dich rho_east",
        "array [0..R,0..4, 0..wordsize-1] of var 0..1: state_F;    % Thanh phan F_j trong STCPM",
        "array [0..R,0..2, 0..wordsize-1] of var 0..1: state_E;    % E0 (=P), E1 (=Q), Eall (=E)",
        "array [0..R,0..4, 0..wordsize-1] of var 0..1: state_Aj;   % Du phong truoc rho_west",
        "array [0..R,0..4, 0..wordsize-1] of var 0..1: stateend;   % Sau tang S-box chi",
        "",
        "% Mang trong so cua tung S-box (da nhan 100 de dung so nguyen)",
        "array [0..64*(R+1)-1] of var {0,100,200,241,300,400}: prb;",
        "var int: obj;                 % Ham muc tieu: tong trong so (x100)",
        "constraint obj <= 32000;",
        "constraint obj >= 1;          % Loai bo vet tam thuong toan 0",
        "constraint obj = sum(prb);",
        "array [0..R,0..63] of var bool: sboxes; % Danh dau S-box tich cuc o moi vong",
        "",
        "% ------------------------------------------------------------------------------",
        f"% 1. Tang phi tuyen chi: 64 S-box 5 bit song song (rang buoc bang {table_name})",
        "% ------------------------------------------------------------------------------",
        "constraint forall (r in 0..R, i in 0..wordsize-1) (",
        "    table([statestart[r,0,i], statestart[r,1,i], statestart[r,2,i], statestart[r,3,i], statestart[r,4,i],",
        "           stateend[r,0,i],   stateend[r,1,i],   stateend[r,2,i],   stateend[r,3,i],   stateend[r,4,i],",
        "           prb[64*(r)+i]], DDT));",
        "",
        "% ------------------------------------------------------------------------------",
        f"% 2. Tang dich vong rho_east voi R_e = {e_vals}",
        "% ------------------------------------------------------------------------------",
    ]

    for row_idx in range(5):
        src = f"array1d(0..wordsize-1,[stateend[r,{row_idx},j] | j in 0..wordsize-1])"
        lines.extend([
            "constraint forall (r in 0..R-1) (",
            "let {",
            f"    array [0..wordsize-1] of var 0..1:tmp={_rrot_expr(src, e_vals[row_idx])},",
            f"    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,{row_idx},j] | j in 0..wordsize-1])",
            "}",
            "in Xor2(tmp,tmpb)",
            ");",
            "",
        ])

    lines.extend([
        "% ------------------------------------------------------------------------------",
        "% 3. Tang tron STCPM theta: tinh chan le cot thu nhat P (E0) va thu hai Q (E1)",
        "% ------------------------------------------------------------------------------",
        "% E0 = P = A0 + A1 + A2 + A3 + A4",
        "constraint forall (r in 0..R-1) (",
        "let {",
        "    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,0,j] | j in 0..wordsize-1]),",
        "    array [0..wordsize-1] of var 0..1:tmpb=array1d(0..wordsize-1,[state_east[r,1,j] | j in 0..wordsize-1]),",
        "    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_east[r,2,j] | j in 0..wordsize-1]),",
        "    array [0..wordsize-1] of var 0..1:tmpd=array1d(0..wordsize-1,[state_east[r,3,j] | j in 0..wordsize-1]),",
        "    array [0..wordsize-1] of var 0..1:tmpe=array1d(0..wordsize-1,[state_east[r,4,j] | j in 0..wordsize-1]),",
        "    array [0..wordsize-1] of var 0..1:tmpf=array1d(0..wordsize-1,[state_E[r,0,j] | j in 0..wordsize-1])",
        "}",
        "in Xor6(tmp,tmpb,tmpc,tmpd,tmpe,tmpf)",
        ");",
        "",
        f"% E1 = Q = sum(Rot(Aj, t_j)) voi (t_0..t_4) = {t_vals}",
        "constraint forall (r in 0..R-1) (",
        "let {",
    ])
    var_names = ("tmp", "tmpb", "tmpc", "tmpd", "tmpe")
    for row_idx in range(5):
        src = f"array1d(0..wordsize-1,[state_east[r,{row_idx},j] | j in 0..wordsize-1])"
        lines.append(f"    array [0..wordsize-1] of var 0..1:{var_names[row_idx]}={_rrot_expr(src, t_vals[row_idx])},")
    lines.extend([
        "    array [0..wordsize-1] of var 0..1:tmpf=array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1])",
        "}",
        "in Xor6(tmp,tmpb,tmpc,tmpd,tmpe,tmpf)",
        ");",
        "",
        f"% Eall = E = P + Rot(P, r) voi r = {r_shift}",
        "constraint forall (r in 0..R-1) (",
        "let {",
        "    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_E[r,0,j] | j in 0..wordsize-1]),",
        f"    array [0..wordsize-1] of var 0..1:tmpb={_rrot_expr('array1d(0..wordsize-1,[state_E[r,0,j] | j in 0..wordsize-1])', r_shift)},",
        "    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1]),",
        "}",
        "in Xor3(tmp,tmpb,tmpc)",
        ");",
        "",
        f"% F_j = Rot(Q, t_j) + Rot(Q, (t_j + s) mod 64) voi s = {s_shift}",
    ])

    q_expr = "array1d(0..wordsize-1,[state_E[r,1,j] | j in 0..wordsize-1])"
    for row_idx in range(5):
        t_a = t_vals[row_idx] % 64
        t_b = (t_vals[row_idx] + s_shift) % 64
        lines.extend([
            f"% F{row_idx} (t_{row_idx} = {t_a}, (t_{row_idx} + {s_shift}) mod 64 = {t_b})",
            "constraint forall (r in 0..R-1) (",
            "let {",
            f"    array [0..wordsize-1] of var 0..1:tmp={_rrot_expr(q_expr, t_a)},",
            f"    array [0..wordsize-1] of var 0..1:tmpb={_rrot_expr(q_expr, t_b)},",
            f"    array [0..wordsize-1] of var 0..1:tmpc=array1d(0..wordsize-1,[state_F[r,{row_idx},j] | j in 0..wordsize-1]),",
            "}",
            "in Xor3(tmp,tmpb,tmpc)",
            ");",
            "",
        ])

    lines.extend([
        "% ------------------------------------------------------------------------------",
        f"% 4. Cap nhat cac hang A_j (u = {u_shift}) ket hop tang dich rho_west -> vong r+1",
        "% ------------------------------------------------------------------------------",
    ])
    e_all_expr = "array1d(0..wordsize-1,[state_E[r,2,j] | j in 0..wordsize-1])"
    for row_idx in range(5):
        inv_e = (64 - e_vals[row_idx]) % 64
        next_expr = f"array1d(0..wordsize-1,[statestart[r+1,{row_idx},j] | j in 0..wordsize-1])"
        f_expr = f"array1d(0..wordsize-1,[state_F[r,{row_idx},j] | j in 0..wordsize-1])"
        lines.extend([
            f"% Hang {row_idx} ((64 - {e_vals[row_idx]}) mod 64 = {inv_e})",
            "constraint forall (r in 0..R-1) (",
            "let {",
            f"    array [0..wordsize-1] of var 0..1:tmp=array1d(0..wordsize-1,[state_east[r,{row_idx},j] | j in 0..wordsize-1]),",
            f"    array [0..wordsize-1] of var 0..1:tmpb={_rrot_expr(e_all_expr, u_shift)},",
            f"    array [0..wordsize-1] of var 0..1:tmpc={_rrot_expr(f_expr, u_shift)},",
            f"    array [0..wordsize-1] of var 0..1:tmpd={_rrot_expr(next_expr, inv_e)}",
            "}",
            "in Xor4(tmp,tmpb,tmpc,tmpd)",
            ");",
            "",
        ])

    lines.extend([
        "% ------------------------------------------------------------------------------",
        "% 5. Chien luoc tim kiem (uu tien S-box tich cuc it nhat truoc)",
        "% ------------------------------------------------------------------------------",
        "ann: search_ann;",
        "search_ann = seq_search([",
    ])
    if is_linear:
        lines.extend([
            "    int_search(row(sboxes,0), random_order, indomain_min, complete),",
            "    int_search(row(sboxes,1), random_order, indomain_min, complete),",
            "    int_search(array1d(prb), occurrence, indomain_min, complete)]);",
        ])
    else:
        lines.extend([
            "    int_search(row(sboxes,2), random_order, indomain_min, complete),",
            "    int_search(row(sboxes,1), random_order, indomain_min, complete),",
            "    int_search(row(sboxes,0), random_order, indomain_min, complete),",
            "    int_search(array1d(prb), occurrence, indomain_min, complete)]);",
        ])

    rrot_formula = (
        "array1d(0..wordsize-1, [X[(wordsize+j-val) mod wordsize] | j in 0..wordsize-1]);"
        if is_linear
        else "array1d(0..wordsize-1, [X[(j+val) mod wordsize] | j in 0..wordsize-1]);"
    )

    lines.extend([
        "",
        "constraint forall(k in 0..R, j in 0..63) (sboxes[k,j] = checkActive([statestart[k,i,j] | i in 0..4]));",
        "",
        "solve :: restart_constant(10000)",
        ":: search_ann minimize obj;",
        "",
        "% ------------------------------------------------------------------------------",
        "% 6. Cac ham va vi tu ho tro (dich vong, XOR nhieu mang, kiem tra S-box tich cuc)",
        "% ------------------------------------------------------------------------------",
        "function array[0..wordsize-1] of var 0..1: RRot(array[0..(wordsize-1)] of var 0..1: X, int: val)=",
        rrot_formula,
        "",
        "predicate Xor4(",
        "  array[0..wordsize-1] of var 0..1: a,",
        "  array[0..wordsize-1] of var 0..1: b,",
        "  array[0..wordsize-1] of var 0..1: c,",
        "  array[0..wordsize-1] of var 0..1: d)=",
        "    forall(i in 0..wordsize-1)(a[i]+b[i]+c[i]+d[i] in {0,2,4});",
        "",
        "predicate Xor3(",
        "  array[0..wordsize-1] of var 0..1: a,",
        "  array[0..wordsize-1] of var 0..1: b,",
        "  array[0..wordsize-1] of var 0..1: c)=",
        "    forall(i in 0..wordsize-1)(a[i]+b[i]+c[i] in {0,2});",
        "",
        "predicate Xor2(",
        "  array[0..wordsize-1] of var 0..1: a,",
        "  array[0..wordsize-1] of var 0..1: b,)=",
        "    forall(i in 0..wordsize-1)(a[i]+b[i] in {0,2});",
        "",
        "predicate Xor5(",
        "  array[0..wordsize-1] of var 0..1: a,",
        "  array[0..wordsize-1] of var 0..1: b,",
        "  array[0..wordsize-1] of var 0..1: c,",
        "  array[0..wordsize-1] of var 0..1: d,",
        "  array[0..wordsize-1] of var 0..1: e)=",
        "    forall(i in 0..wordsize-1)(a[i]+b[i]+c[i]+d[i]+e[i] in {0,2,4});",
        "",
        "predicate Xor6(",
        "  array[0..wordsize-1] of var 0..1: a,",
        "  array[0..wordsize-1] of var 0..1: b,",
        "  array[0..wordsize-1] of var 0..1: c,",
        "  array[0..wordsize-1] of var 0..1: d,",
        "  array[0..wordsize-1] of var 0..1: e,",
        "  array[0..wordsize-1] of var 0..1: f)=",
        "    forall(i in 0..wordsize-1)(a[i]+b[i]+c[i]+d[i]+e[i]+f[i] in {0,2,4,6});",
        "",
        "predicate checkActive(array[int] of var 0..1: a) =",
        "    let { int: len = length(a) }",
        "    in sum(i in 1..len) (a[i]) > 0;",
        "",
        "% Dem so S-box tich cuc moi vong de in ket qua",
        "array[0..R] of var int: Sboxes;",
        "constraint forall (k in 0..R)(",
        "  Sboxes[k] = sum(j in 0..63)(bool2int(checkActive([statestart[k,i,j] | i in 0..4])))",
        ");",
        "",
        "% Dinh dang xuat ket qua bang tieng Viet khong dau",
        "output [",
        '    if i==0 then "\\n Vong " ++ show(r) ++ "\\n Truoc S-box (chi) :\\n" else "" endif',
        '    ++ if i<5 then show([statestart[r,i,j] | j in 0..wordsize-1]) ++ " \\n" else "" endif ++',
        '    if i==4 then " Sau S-box (chi) :\\n" else "" endif',
        '    ++ if i>=4 then show([stateend[r,i-4,j] | j in 0..wordsize-1]) ++ " \\n" else "" endif | r in 0..R, i in 0..8]',
        '    ++ ["So S-box tich cuc moi vong: " ++ show([Sboxes[i] | i in 0..R]) ++ " | Tong trong so (x100): " ++ show(obj) ++ "\\n"]',
        '    ++ ["Trong so 64 S-box vong " ++ show(k) ++ ": " ++ show([prb[i] | i in 64*k..64*(k+1)-1]) ++ " | Tong vong: " ++ show(sum([prb[i] | i in 64*k..64*(k+1)-1])) ++ "\\n" | k in 0..R];',
    ])
    return "\n".join(lines) + "\n"


def build_ddt_mzn_table(sbox):
    """Tinh bang phan bo vi sai (DDT) cua S-box 5 bit va tra ve (so_dong, chuoi_mzn)."""
    ddt_counts = [0] * (1 << 10)
    for x in range(32):
        for diff_in in range(32):
            diff_out = sbox[x] ^ sbox[x ^ diff_in]
            ddt_counts[(diff_in << 5) | diff_out] += 1

    num_valid_rows = 0
    for i in range(1024):
        if ddt_counts[i] != 0:
            ddt_counts[i] = int(100 * math.log2(32 / ddt_counts[i]))
            num_valid_rows += 1

    parts = [
        f"\narray [1..{num_valid_rows}, 1..11] of int : DDT = "
        f"array2d(1..{num_valid_rows},1..11,[",
        "0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0",
    ]
    for diff_in in range(1, 32):
        for diff_out in range(32):
            weight = ddt_counts[(diff_in << 5) | diff_out]
            if weight != 0:
                row_vals = [str((diff_in >> (4 - k)) & 1) for k in range(5)]
                row_vals.extend(str((diff_out >> (4 - k)) & 1) for k in range(5))
                row_vals.append(str(weight))
                parts.append(", " + ", ".join(row_vals))
    parts.append("]);\n")
    return num_valid_rows, "".join(parts)


def build_lat_mzn_table(sbox):
    """Tinh bang xap xi tuyen tinh (LAT) cua S-box 5 bit va tra ve (so_dong, chuoi_mzn)."""
    lat_counts = [0] * (1 << 10)
    for mask_in in range(32):
        for mask_out in range(32):
            for x in range(32):
                y = sbox[x]
                in_bit = bin(x & mask_in).count("1") % 2
                out_bit = bin(y & mask_out).count("1") % 2
                if in_bit == out_bit:
                    # Chi so dat theo thu tu (mask_out, mask_in) de khop mo hinh doi ngau
                    lat_counts[(mask_out << 5) | mask_in] += 1

    num_valid_rows = 0
    for i in range(1024):
        bias = abs(lat_counts[i] - 16)
        lat_counts[i] = bias
        if bias != 0:
            lat_counts[i] = int(100 * math.log2(32 / bias))
            num_valid_rows += 1

    parts = [
        f"\narray [1..{num_valid_rows}, 1..11] of int : DDT = "
        f"array2d(1..{num_valid_rows},1..11,[",
        "0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0",
    ]
    for mask_out in range(1, 32):
        for mask_in in range(32):
            weight = lat_counts[(mask_out << 5) | mask_in]
            if weight != 0:
                row_vals = [str((mask_out >> (4 - k)) & 1) for k in range(5)]
                row_vals.extend(str((mask_in >> (4 - k)) & 1) for k in range(5))
                row_vals.append(str(weight))
                parts.append(", " + ", ".join(row_vals))
    parts.append("]);\n")
    return num_valid_rows, "".join(parts)


def load_kernel_blocks(kernel_file):
    """Doc danh sach cac khoi 10 dong 64-bit tu file Sbox_*.txt."""
    blocks = []
    cur_lines = []
    with open(kernel_file, "r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue
            if "-" in line:
                if len(cur_lines) == 10:
                    blocks.append(cur_lines)
                cur_lines = []
            else:
                cur_lines.append(line)
    if len(cur_lines) == 10:
        blocks.append(cur_lines)
    return blocks


def solve_single_block(minizinc_exe, base_mzn_content, mode, run_dir, log_dir, block_idx, block_lines):
    """Tao model_<idx>.mzn cho 1 khoi kernel va goi MiniZinc (Chuffed) de giai."""
    mzn_file = os.path.join(run_dir, f"model_{block_idx}.mzn")
    log_file = os.path.join(log_dir, f"result_{block_idx}.txt")

    constraints = []
    for row in range(5):
        line = block_lines[row]
        for i, bit in enumerate(line):
            if bit in ("0", "1"):
                col_expr = f"63-{i}" if mode == "linear" else f"{i}"
                constraints.append(f"constraint stateend[0,{row},{col_expr}] = {bit};")
    for row in range(5):
        line = block_lines[row + 5]
        for i, bit in enumerate(line):
            if bit in ("0", "1"):
                col_expr = f"63-{i}" if mode == "linear" else f"{i}"
                constraints.append(f"constraint statestart[1,{row},{col_expr}] = {bit};")

    with open(mzn_file, "w", encoding="utf-8", newline="\n") as f:
        f.write(base_mzn_content)
        f.write("\n".join(constraints) + "\n")

    cmd = [
        minizinc_exe,
        "--solver", "chuffed",
        "-a",
        "-D", f"nr = {NUM_ROUNDS};",
        "--time-limit", str(TIME_LIMIT_MS),
        "--output-time",
        "--statistics",
        mzn_file,
    ]
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    elapsed = time.perf_counter() - t0

    output_text = proc.stdout
    if proc.stderr.strip():
        output_text += "\n% [stderr]\n" + proc.stderr

    with open(log_file, "w", encoding="utf-8", newline="\n") as f:
        f.write(output_text)

    objs = re.findall(r"objective=(\d+)", output_text)
    obj_val = int(objs[-1]) if objs else None
    is_unsat = "UNSATISFIABLE" in output_text
    is_opt = ("==========" in output_text) and not is_unsat
    return block_idx, obj_val, is_opt, is_unsat, elapsed, proc.returncode


def run_mode_for_preset(mode, preset, sbox, kernel_file, results_dir, kernel_weight, minizinc_exe):
    """Tao mo hinh MiniZinc (.mzn) va giai song song tat ca cac khoi kernel."""
    os.makedirs(results_dir, exist_ok=True)
    mzn_name = "linear.mzn" if mode == "linear" else "diff.mzn"
    mzn_path = os.path.join(results_dir, mzn_name)

    body = build_mzn_body(preset["r_theta"], preset["r_rho"], mode, preset["label"])
    if mode == "linear":
        num_rows, table_str = build_lat_mzn_table(sbox)
        table_tag, mode_tag = "LAT", "TUYEN TINH"
    else:
        num_rows, table_str = build_ddt_mzn_table(sbox)
        table_tag, mode_tag = "DDT", "VI SAI"

    base_mzn_content = body + table_str
    with open(mzn_path, "w", encoding="utf-8", newline="\n") as out:
        out.write(base_mzn_content)

    blocks = load_kernel_blocks(kernel_file)
    run_dir = os.path.join(results_dir, mode, f"rounds{NUM_ROUNDS}_sbox{kernel_weight}")
    log_dir = os.path.join(run_dir, "logs")
    os.makedirs(log_dir, exist_ok=True)

    workers = min(MAX_JOBS, max(1, len(blocks)))
    print("")
    print("=" * 72)
    print(f"[{mode_tag}] Da tao file mo hinh: {mzn_path} ({num_rows} dong {table_tag})")
    print(f"[{mode_tag}] Doc {len(blocks)} khoi tu {kernel_file} | So luong song song: {workers}")
    print("=" * 72, flush=True)

    t_start = time.perf_counter()
    done_cnt = 0
    best_obj = None
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futures = [
            ex.submit(
                solve_single_block,
                minizinc_exe,
                base_mzn_content,
                mode,
                run_dir,
                log_dir,
                idx,
                blk,
            )
            for idx, blk in enumerate(blocks)
        ]
        for fut in as_completed(futures):
            idx, obj_val, is_opt, is_unsat, elapsed, rc = fut.result()
            done_cnt += 1
            if obj_val is not None and (best_obj is None or obj_val < best_obj):
                best_obj = obj_val
            status_str = (
                "UNSAT"
                if is_unsat
                else (f"OPT={obj_val / 100.0:g}" if (is_opt and obj_val is not None) else f"obj={obj_val}")
            )
            print(
                f"  [{mode_tag}] [{done_cnt:4d}/{len(blocks)}] Khoi {idx:4d}: {status_str:<12s} "
                f"({elapsed:5.2f}s) | min hien tai = {best_obj / 100.0 if best_obj else '-' }",
                flush=True,
            )

    print(
        f"[{mode_tag}] Hoan tat giai {len(blocks)} khoi trong {time.perf_counter() - t_start:.2f} giay!",
        flush=True,
    )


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


def prepend_summary_header(file_path, mode, kernel_weight, block_idx, raw_content, preset):
    """
    Chen phan tieu de tom tat bang tieng Viet khong dau len dau moi file
    result_*.txt va them chu thich ben canh cac dong thong ke MiniZinc.
    """
    annotated_content = annotate_mzn_stats(raw_content)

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
        f"  KET QUA TIM VET {mode_upper} 3 VONG - {preset['label']} (KHOI KERNEL SO {block_idx})",
        "================================================================================",
        f"  Tham so STCPM         : R_theta = {preset['r_theta']}",
        f"  Tham so dich hang     : R_e = R_w = {preset['r_rho']}",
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


def summarize_results(output_dir, mode, kernel_weight, preset):
    """
    Bo sung tieu de tom tat tieng Viet vao dau moi file result_*.txt,
    sau do tong hop va in ra trong so nho nhat (can tren 3 vong) tim duoc.
    """
    log_dir = os.path.join(
        output_dir, mode, f"rounds{NUM_ROUNDS}_sbox{kernel_weight}", "logs"
    )
    label = "TUYEN TINH" if mode == "linear" else "VI SAI"

    if not os.path.isdir(log_dir):
        print(f"[{label}] Khong tim thay thu muc ket qua: {log_dir}")
        return None

    result_files = sorted(
        [f for f in os.listdir(log_dir) if f.startswith("result_") and f.endswith(".txt")],
        key=lambda name: int(re.search(r"(\d+)", name).group(1)),
    )

    min_obj = None
    best_file = None
    best_sboxes = None
    valid_count = 0
    opt_count = 0
    unsat_count = 0

    for filename in result_files:
        block_idx = int(re.search(r"(\d+)", filename).group(1))
        file_path = os.path.join(log_dir, filename)
        with open(file_path, "r", encoding="utf-8", errors="ignore") as f:
            content = f.read()

        content = prepend_summary_header(
            file_path, mode, kernel_weight, block_idx, content, preset
        )

        if "UNSATISFIABLE" in content:
            unsat_count += 1
            continue

        if "==========" in content:
            opt_count += 1

        objs = re.findall(r"objective=(\d+)", content)
        sboxes = re.findall(r"So S-box tich cuc moi vong:\s*(\[[^\]]+\])", content)
        if objs:
            val = int(objs[-1])
            valid_count += 1
            if min_obj is None or val < min_obj:
                min_obj = val
                best_file = filename
                best_sboxes = sboxes[-1] if sboxes else None

    print(f"--- TONG KET {label} 3 VONG (kernel {kernel_weight} bit) ---")
    print(f"  Thu muc ket qua   : {log_dir}")
    print(f"  So khoi co nghiem : {valid_count} (Optimal: {opt_count}) | Vo nghiem (UNSAT): {unsat_count}")
    if min_obj is not None:
        real_weight = min_obj / 100.0
        sbox_note = f" | S-box tich cuc: {best_sboxes}" if best_sboxes else ""
        print(
            f"  Trong so nho nhat : {real_weight:g} "
            f"(objective={min_obj}) tai file {best_file}{sbox_note}"
        )
    else:
        print("  Chua tim thay nghiem nao.")
    return {
        "mode": mode,
        "valid": valid_count,
        "optimal": opt_count,
        "unsat": unsat_count,
        "min_weight": min_obj / 100.0 if min_obj is not None else None,
        "best_file": best_file,
        "best_sboxes": best_sboxes,
    }


def parse_args():
    """Doc tham so dong lenh: [6|8|10] [preset_key] hoac hien thi menu tuong tac."""
    valid_weights = {6, 8, 10}
    preset_key = "gaston_s"

    if len(sys.argv) >= 2:
        try:
            weight = int(sys.argv[1])
            if weight not in valid_weights:
                raise ValueError
        except ValueError:
            print("[LOI] Trong so kernel khong hop le. Chi chap nhan 6, 8 hoac 10.")
            print("Cach dung: python search_kernel_trails.py [6|8|10] [gaston_s|set1_n8_137|set2_n8_138]")
            sys.exit(1)

        if len(sys.argv) >= 3:
            preset_key = sys.argv[2].strip()
            if preset_key not in PARAMETER_PRESETS:
                print(f"[LOI] Bo tham so khong hop le: '{preset_key}'.")
                print("Cac bo tham so hop le:", ", ".join(PARAMETER_PRESETS.keys()))
                sys.exit(1)
        return weight, preset_key

    print("=" * 72)
    print("  TIM VET TUYEN TINH & VI SAI 3 VONG TRONG KERNEL (MINIZINC + CHUFFED)")
    print("=" * 72)
    print("Chon bo tham so (R_theta, R_e = R_w):")
    preset_keys = list(PARAMETER_PRESETS.keys())
    for i, k in enumerate(preset_keys, 1):
        p = PARAMETER_PRESETS[k]
        print(f"  [{i}] {k:<14} - {p['label']}")
    print("-" * 72)
    p_choice = input("Nhap lua chon bo tham so (1..3, mac dinh 1 = gaston_s): ").strip()
    if p_choice in ("1", "2", "3"):
        preset_key = preset_keys[int(p_choice) - 1]
    elif p_choice in PARAMETER_PRESETS:
        preset_key = p_choice

    print("\nChon trong so trang thai kernel dau vao:")
    print("  [6]  Sbox_6.txt  - 11 trang thai kernel chuan [Nhanh nhat]")
    print("  [8]  Sbox_8.txt  - 137..140 trang thai kernel chuan")
    print("  [10] Sbox_10.txt - 1653..1694 trang thai kernel chuan [Rat lau]")
    print("-" * 72)
    while True:
        choice = input("Nhap lua chon cua ban (6, 8 hoac 10): ").strip()
        if choice in ("6", "8", "10"):
            return int(choice), preset_key
        print("Lua chon khong hop le! Vui long chi nhap 6, 8 hoac 10.")


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    kernel_weight, preset_key = parse_args()
    preset = PARAMETER_PRESETS[preset_key]

    minizinc_exe = find_minizinc_executable()
    if not minizinc_exe:
        print("[LOI] Khong tim thay trinh bien dich 'minizinc'.")
        print("Vui long cai MiniZinc hoac them thu muc chua minizinc.exe vao bien PATH.")
        sys.exit(1)

    if preset["subdir"]:
        kernel_dir = os.path.join(base_dir, "kernel_states", preset["subdir"])
        results_dir = os.path.join(base_dir, "results", preset["subdir"])
    else:
        kernel_dir = os.path.join(base_dir, "kernel_states")
        results_dir = os.path.join(base_dir, "results")

    kernel_file = os.path.join(kernel_dir, f"Sbox_{kernel_weight}.txt")
    if not os.path.isfile(kernel_file):
        print(f"[THONG BAO] Chua co file {kernel_file}, dang tu dong sinh trang thai kernel...")
        generate_for_preset(preset_key)

    print("")
    print(f"Da chon bo tham so    : {preset['label']} [{preset_key}]")
    print(f"R_theta               : {preset['r_theta']}")
    print(f"R_e = R_w             : {preset['r_rho']}")
    print(f"Trong so kernel       : {kernel_weight} bit")
    print(f"File trang thai kernel: {kernel_file}")
    print(f"MiniZinc executable   : {minizinc_exe}")

    # 1. Tim vet tuyen tinh 3 vong
    run_mode_for_preset("linear", preset, GASTON_S_SBOX, kernel_file, results_dir, kernel_weight, minizinc_exe)

    # 2. Tim vet vi sai 3 vong
    run_mode_for_preset("diff", preset, GASTON_S_SBOX, kernel_file, results_dir, kernel_weight, minizinc_exe)

    # 3. In bang tong ket ket qua
    print("")
    print("=" * 72)
    print(f"  KET QUA TONG HOP - {preset['label']} (kernel {kernel_weight} bit)")
    print("=" * 72)
    summarize_results(results_dir, "linear", kernel_weight, preset)
    summarize_results(results_dir, "diff", kernel_weight, preset)
    print("=" * 72)


if __name__ == "__main__":
    main()
