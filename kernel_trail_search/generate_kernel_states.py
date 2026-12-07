# ==============================================================================
# Chuong trinh tu dong sinh 3 file trang thai kernel cua bo tron STCPM
# cho bo hoan vi Gaston-S va ghi truc tiep vao thu muc kernel_states/:
#   - kernel_states/Sbox_6.txt  (trong so 6 bit  -> 11 trang thai)
#   - kernel_states/Sbox_8.txt  (trong so 8 bit  -> 140 trang thai)
#   - kernel_states/Sbox_10.txt (trong so 10 bit -> 1653 trang thai)
#
# Co so toan hoc:
#   Mot trang thai D (5 hang x 64 cot = 320 bit) nam trong kernel cua bo tron
#   STCPM theta khi va chi khi thoa dong thoi 2 dieu kien chan le cot:
#     (1) P(D) = sum_{r=0..4} D_r = 0             (moi cot co so bit 1 chan)
#     (2) Q(D) = sum_{r=0..4} Rot(D_r, -t_r) = 0  (chan le cot thu hai bang 0)
#   voi tham so Gaston-S:
#     t = (6, 10, 27, 41, 50)
#     R_e = R_w = (0, 61, 49, 13, 19)
#
#   Khi D nam trong kernel, qua tang tron theta trang thai khong doi: theta(D) = D.
#   Do do, voi moi D ta suy thang ra 10 dong nhi phan 64 bit cho MiniZinc:
#     - 5 dong dau : stateend[0]   = rho_east^-1(D) (dich moi hang r them +R_e[r])
#     - 5 dong sau : statestart[1] = rho_west(D)    (dich moi hang r di   -R_w[r])
# ==============================================================================

import os
import time

# Kich thuoc trang thai Gaston-S: 5 hang x 64 cot = 320 bit
NUM_ROWS = 5
ROW_BITS = 64

# Tham so dich vong cua bo tron STCPM theta va tang rho_east / rho_west trong Gaston-S
THETA_T = (6, 10, 27, 41, 50)
RHO_OFFSETS = (0, 61, 49, 13, 19)

# Cac muc trong so kernel can sinh
TARGET_WEIGHTS = (6, 8, 10)


def canonicalize_state(bit_set):
    """
    Loai bo doi xung dich vong theo chieu ngang (64 vi tri cot):
    dich toan bo trang thai D sao cho moi cot tich cuc lan luot ve vi tri 0,
    roi chon bieu dien nho nhat theo thu tu tu dien lam dai dien chuan.
    """
    cols = {x for _, x in bit_set}
    best = None
    for base_col in cols:
        shifted = tuple(
            sorted((r, (x - base_col) % ROW_BITS) for r, x in bit_set)
        )
        if best is None or shifted < best:
            best = shifted
    return best


def is_kernel_state(state):
    """
    Kiem tra truc tiep mot trang thai D co thoa P(D) = 0 va Q(D) = 0 hay khong.
    """
    p_mask = 0
    q_mask = 0
    for r, x in state:
        p_mask ^= 1 << x
        q_mask ^= 1 << ((x - THETA_T[r]) % ROW_BITS)
    return p_mask == 0 and q_mask == 0


def find_all_kernel_states(max_weight=10):
    """
    Liet ke day du 100% cac trang thai kernel chuan co trong so 6, 8, 10 bit
    bang chu trinh Euler tren do thi hai phia.
    """
    steps_by_delta = {}
    all_row_pairs = []
    for r1 in range(NUM_ROWS):
        for r2 in range(NUM_ROWS):
            if r1 == r2:
                continue
            delta = (THETA_T[r2] - THETA_T[r1]) % ROW_BITS
            all_row_pairs.append((r1, r2, delta))
            steps_by_delta.setdefault(delta, []).append((r1, r2))

    results = {w: set() for w in TARGET_WEIGHTS}
    max_steps = max_weight // 2  # 5 buoc doi = 10 bit
    used = set()

    def dfs(cur_col, num_steps):
        next_weight = (num_steps + 1) * 2
        if next_weight in results:
            need_delta = (-cur_col) % ROW_BITS
            for r1, r2 in steps_by_delta.get(need_delta, ()):
                e1 = (r1, cur_col)
                e2 = (r2, 0)
                if e1 not in used and e2 not in used:
                    used.add(e1)
                    used.add(e2)
                    results[next_weight].add(canonicalize_state(used))
                    used.remove(e2)
                    used.remove(e1)

        if num_steps >= max_steps - 1:
            return

        for r1, r2, delta in all_row_pairs:
            e1 = (r1, cur_col)
            if e1 in used:
                continue
            next_col = (cur_col + delta) % ROW_BITS
            e2 = (r2, next_col)
            if e2 in used:
                continue
            used.add(e1)
            used.add(e2)
            dfs(next_col, num_steps + 1)
            used.remove(e2)
            used.remove(e1)

    dfs(0, 0)
    return {w: sorted(states) for w, states in results.items()}


def state_to_10_binary_lines(state_D):
    """
    Tu 1 trang thai kernel D, tao ra 10 chuoi nhi phan 64 bit:
      - 5 dong dau : rho_east^-1(D) (vi tri bit dich +R_e[r] mod 64)
      - 5 dong sau : rho_west(D)    (vi tri bit dich -R_w[r] mod 64)
    """
    before_east = [["0"] * ROW_BITS for _ in range(NUM_ROWS)]
    after_west = [["0"] * ROW_BITS for _ in range(NUM_ROWS)]

    for r, x in state_D:
        col_before = (x + RHO_OFFSETS[r]) % ROW_BITS
        col_after = (x - RHO_OFFSETS[r]) % ROW_BITS
        before_east[r][col_before] = "1"
        after_west[r][col_after] = "1"

    lines = ["".join(row) for row in before_east]
    lines.extend("".join(row) for row in after_west)
    return lines


def write_sbox_file(output_path, state_list):
    """
    Ghi danh sach cac trang thai kernel ra file .txt theo dung dinh dang
    dau vao cho MiniZinc (moi khoi gom dong '----' va 10 dong 64 bit).
    """
    with open(output_path, "w", encoding="utf-8", newline="\n") as f:
        for state_D in state_list:
            f.write("----\n")
            for line in state_to_10_binary_lines(state_D):
                f.write(line + "\n")


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    output_dir = os.path.join(base_dir, "kernel_states")
    os.makedirs(output_dir, exist_ok=True)

    print("====================================================================")
    print("  SINH CAC TRANG THAI KERNEL (6, 8, 10 BIT) CUA STCPM - GASTON-S")
    print("====================================================================")
    print(f"Tham so t   = {THETA_T}")
    print(f"Tham so rho = {RHO_OFFSETS}")
    print(f"Thu muc ghi : {output_dir}")
    print("Dang liet ke tat ca trang thai kernel chuan...")

    t0 = time.time()
    results = find_all_kernel_states(max_weight=10)
    elapsed = time.time() - t0
    print(f"Hoan tat liet ke trong {elapsed:.2f} giay!")
    print("")

    for w in TARGET_WEIGHTS:
        state_list = results[w]
        assert all(is_kernel_state(D) for D in state_list), f"Loi kernel o w={w}"

        out_file = os.path.join(output_dir, f"Sbox_{w}.txt")
        write_sbox_file(out_file, state_list)
        print(f"[DA GHI] kernel_states/Sbox_{w}.txt : {len(state_list):4d} trang thai kernel chuan")

    print("====================================================================")
    print("Hoan tat! Buoc tiep theo: chay 'python search_kernel_trails.py' de tim vet 3 vong.")
    print("====================================================================")


if __name__ == "__main__":
    main()
