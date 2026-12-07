# -*- coding: utf-8 -*-
"""
Chương trình cài đặt hoán vị mật mã 320-bit Gaston-S (12 vòng) từ bộ trộn STCPM.
Hỗ trợ 2 chế độ đầu vào:
  - "file"   : Đọc dữ liệu nhị phân từ tệp input.txt, đệm về bội số 40 byte.
  - "inline" : Lấy trực tiếp trạng thái 5 từ 64-bit khai báo sẵn trong code
               (hoặc truyền tham số dòng lệnh: 1 / 2 / 3 / all).
Kết quả sau hoán vị Gaston-S được in ra màn hình và ghi vào tệp in_encrypted.txt.
"""

import os
import sys

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

# Định nghĩa các hằng số của Gaston-S
GASTONS_NROWS = 5
GASTONS_NROUNDS = 12
MASK64 = 0xFFFFFFFFFFFFFFFF

# Tham số cho tầng trộn STCPM (theta)
GASTONS_t0, GASTONS_t1, GASTONS_t2, GASTONS_t3, GASTONS_t4 = 6, 10, 27, 41, 50
GASTONS_r, GASTONS_s, GASTONS_u = 1, 36, 26

# Độ dịch cho tầng dịch hàng rho_east
GASTONS_e0, GASTONS_e1, GASTONS_e2, GASTONS_e3, GASTONS_e4 = 0, 61, 49, 13, 19

# Độ dịch cho tầng dịch hàng rho_west (đối xứng R_w = R_e)
GASTONS_w0, GASTONS_w1, GASTONS_w2, GASTONS_w3, GASTONS_w4 = 0, 61, 49, 13, 19

# 12 hằng số vòng C_i (i = -11, ..., 0)
GASTONS_RC = (
    0x00000000000000F0, 0x00000000000000E1, 0x00000000000000D2, 0x00000000000000C3,
    0x00000000000000B4, 0x00000000000000A5, 0x0000000000000096, 0x0000000000000087,
    0x0000000000000078, 0x0000000000000069, 0x000000000000005A, 0x000000000000004B,
)


def rotate_left64(x: int, n: int) -> int:
    """Hàm dịch vòng trái 64-bit an toàn."""
    n %= 64
    x &= MASK64
    if n == 0:
        return x
    return ((x << n) | (x >> (64 - n))) & MASK64


def rho_east(state: list[int]) -> None:
    """Bước dịch vòng theo hàng thứ nhất (rho_east)."""
    state[0] = rotate_left64(state[0], GASTONS_e0)
    state[1] = rotate_left64(state[1], GASTONS_e1)
    state[2] = rotate_left64(state[2], GASTONS_e2)
    state[3] = rotate_left64(state[3], GASTONS_e3)
    state[4] = rotate_left64(state[4], GASTONS_e4)


def theta(state: list[int]) -> None:
    """Tầng trộn tuyến tính đối xứng STCPM (theta)."""
    P = state[0] ^ state[1] ^ state[2] ^ state[3] ^ state[4]
    E = P ^ rotate_left64(P, GASTONS_r)
    Q = (
        rotate_left64(state[0], GASTONS_t0)
        ^ rotate_left64(state[1], GASTONS_t1)
        ^ rotate_left64(state[2], GASTONS_t2)
        ^ rotate_left64(state[3], GASTONS_t3)
        ^ rotate_left64(state[4], GASTONS_t4)
    )
    F = Q ^ rotate_left64(Q, GASTONS_s)
    state[0] ^= rotate_left64(E ^ rotate_left64(F, GASTONS_t0), GASTONS_u)
    state[1] ^= rotate_left64(E ^ rotate_left64(F, GASTONS_t1), GASTONS_u)
    state[2] ^= rotate_left64(E ^ rotate_left64(F, GASTONS_t2), GASTONS_u)
    state[3] ^= rotate_left64(E ^ rotate_left64(F, GASTONS_t3), GASTONS_u)
    state[4] ^= rotate_left64(E ^ rotate_left64(F, GASTONS_t4), GASTONS_u)


def rho_west(state: list[int]) -> None:
    """Bước dịch vòng theo hàng thứ hai (rho_west = rho_east)."""
    state[0] = rotate_left64(state[0], GASTONS_w0)
    state[1] = rotate_left64(state[1], GASTONS_w1)
    state[2] = rotate_left64(state[2], GASTONS_w2)
    state[3] = rotate_left64(state[3], GASTONS_w3)
    state[4] = rotate_left64(state[4], GASTONS_w4)


def iota(state: list[int], round_i: int) -> None:
    """Bước cộng hằng số vòng vào hàng đầu tiên A_0."""
    state[0] ^= GASTONS_RC[round_i]


def chi(state: list[int]) -> None:
    """Tầng phi tuyến chi hoạt động song song trên 64 cột 5-bit."""
    a0, a1 = state[0], state[1]
    state[0] ^= (state[2] & (~state[1] & MASK64))
    state[1] ^= (state[3] & (~state[2] & MASK64))
    state[2] ^= (state[4] & (~state[3] & MASK64))
    state[3] ^= (a0 & (~state[4] & MASK64))
    state[4] ^= (a1 & (~a0 & MASK64))


def gaston_s(state: list[int]) -> None:
    """Hàm hoán vị Gaston-S lặp qua 12 vòng."""
    for i in range(GASTONS_NROUNDS):
        rho_east(state)
        theta(state)
        rho_west(state)
        iota(state, i)
        chi(state)


# ==============================================================================
# CẤU HÌNH NGUỒN DỮ LIỆU ĐẦU VÀO
#   - "file"   : Đọc từ tệp input.txt (mặc định)
#   - "inline" : Dùng trực tiếp trạng thái 5 từ 64-bit khai báo ngay trong code
# ==============================================================================
INPUT_MODE = "file"

# 3 bộ Test Vector chuẩn của hoán vị Gaston-S (mỗi bộ gồm 5 từ 64-bit)
TEST_VECTORS = {
    1: [
        0x0000000000000000,
        0x0000000000000000,
        0x0000000000000000,
        0x0000000000000000,
        0x0000000000000000,
    ],
    2: [
        0x806763C2DC0FBA14,
        0x0E4310C6C69C6B64,
        0x7D3F5591E4E06046,
        0xE40FBAC455F26EDB,
        0xD339673CA8E6C673,
    ],
    3: [
        0xFFFFFFFFFFFFFFFF,
        0x0123456789ABCDEF,
        0xFEDCBA9876543210,
        0xAAAAAAAAAAAAAAAA,
        0x0101010101010101,
    ],
}

# Khi INPUT_MODE = "inline": chọn 1, 2, 3, hoặc "all" (chạy cả 3 test case)
INLINE_TEST_CASE = 1

# Hoặc tự nhập trực tiếp trạng thái 5 từ 64-bit tùy ý (để None nếu dùng INLINE_TEST_CASE)
INLINE_STATE = None
# Ví dụ tự nhập:
# INLINE_STATE = [0xFFFFFFFFFFFFFFFF, 0x0123456789ABCDEF, 0xFEDCBA9876543210, 0xAAAAAAAAAAAAAAAA, 0x0101010101010101]


def words_to_bytes(words: list[int]) -> bytes:
    """Chuyển danh sách 5 từ 64-bit sang chuỗi 40 byte theo thứ tự big-endian."""
    return b"".join((w & MASK64).to_bytes(8, byteorder="big") for w in words)


def load_input_data(input_path: str) -> bytes:
    """Lấy dữ liệu đầu vào theo chế độ file, inline trong code hoặc tham số dòng lệnh."""
    mode = INPUT_MODE
    selected_case = INLINE_TEST_CASE

    # Hỗ trợ chọn nhanh từ dòng lệnh: python gaston_s.py [file | 1 | 2 | 3 | all]
    if len(sys.argv) >= 2:
        arg = sys.argv[1].strip().lower()
        if arg == "file":
            mode = "file"
        elif arg in ("1", "2", "3"):
            mode = "inline"
            selected_case = int(arg)
        elif arg == "all":
            mode = "inline"
            selected_case = "all"

    if mode == "inline":
        if INLINE_STATE is not None:
            print("Chế độ đầu vào: INLINE (INLINE_STATE tự nhập trong code)")
            return words_to_bytes(INLINE_STATE)
        if selected_case == "all":
            print("Chế độ đầu vào: INLINE (chạy cả 3 Test Vector chuẩn)")
            return b"".join(words_to_bytes(TEST_VECTORS[k]) for k in (1, 2, 3))
        if selected_case in TEST_VECTORS:
            print(f"Chế độ đầu vào: INLINE (Test Case {selected_case} trong code)")
            return words_to_bytes(TEST_VECTORS[selected_case])
        raise ValueError(f"INLINE_TEST_CASE không hợp lệ: {selected_case}")

    print(f"Chế độ đầu vào: FILE ({os.path.basename(input_path)})")
    if not os.path.exists(input_path):
        with open(input_path, "wb"):
            pass
    with open(input_path, "rb") as file_input:
        return file_input.read()


def main() -> None:
    base_dir = os.path.dirname(os.path.abspath(__file__))
    input_path = os.path.join(base_dir, "input.txt")
    output_path = os.path.join(base_dir, "in_encrypted.txt")

    # Đọc dữ liệu đầu vào (từ tệp input.txt hoặc khai báo trực tiếp trong code)
    data_in = load_input_data(input_path)

    print("data_in ban đầu là:", data_in)
    print("len(data_in) là:", len(data_in))

    # Đệm (padding) để độ dài chuỗi chia hết cho 40 byte
    if len(data_in) == 0:
        data_in_padded = data_in + bytearray([0] * 40)
    else:
        pad_length = (40 - (len(data_in) % 40)) % 40
        data_in_padded = data_in + bytearray([0] * pad_length)

    print("\ndata_in sau khi đệm (pad):", data_in_padded)
    print("len(data_in_padded) là:", len(data_in_padded))

    # Chia dữ liệu thành các khối 40 byte (state)
    states = [data_in_padded[i:i + 40] for i in range(0, len(data_in_padded), 40)]
    result = bytearray(len(data_in_padded))

    # Xử lý từng khối trạng thái 40 byte qua hoán vị Gaston-S
    idx = 0
    for state in states:
        print("\nXét khối state:", state)
        state_i = [
            int.from_bytes(state[k:k + 8], byteorder="big")
            for k in range(0, 40, 8)
        ]
        print("state_i (dạng số nguyên 64-bit):", state_i)
        print("state_i (dạng hex):", [f"0x{x:016x}" for x in state_i])

        # Áp dụng thuật toán hoán vị Gaston-S lên state_i
        gaston_s(state_i)

        print("\nKết quả sau khi chạy Gaston-S:")
        print("state_i (dạng số nguyên 64-bit):", state_i)
        print("state_i (dạng hex):", [f"0x{x:016x}" for x in state_i])

        # Chuyển từng phần tử 64-bit trong state_i sang 8 byte và lưu vào result
        for val in state_i:
            result[(idx * 8):(idx * 8 + 8)] = val.to_bytes(8, byteorder="big")
            idx += 1

    print("\nMảng result:\n", result)

    # Ghi kết quả ra tệp in_encrypted.txt
    with open(output_path, "wb") as f:
        f.write(result)

    # Đọc lại tệp in_encrypted.txt để kiểm chứng giải mã (big-endian)
    with open(output_path, "rb") as f:
        raw_out = f.read()
    decoded_state = [
        f"0x{int.from_bytes(raw_out[k:k + 8], byteorder='big'):016x}"
        for k in range(0, len(raw_out), 8)
    ]
    print("\nNội dung tệp in_encrypted.txt (Hex):")
    print(" ".join(f"{b:02x}" for b in raw_out))
    print("\nKết quả giải mã (decode) từ tệp in_encrypted.txt:")
    print(decoded_state)


if __name__ == "__main__":
    main()
