================================================================================
  KERNEL TRAIL SEARCH - TIM VET TUYEN TINH VA VI SAI 3 VONG TRONG KERNEL
================================================================================

1. MUC DICH
--------------------------------------------------------------------------------
Su dung quy hoach rang buoc (MiniZinc + bo giai Chuffed) de tim cac vet tuyen
tinh va vet vi sai 3 vong tot nhat cua hoan vi Gaston-S (Muc 3.1.5, Bang 3.2 va
Phu luc A.2 trong do an) bang cach ep cung trang thai trong kernel
cua bo tron STCPM (trong so 6, 8 hoac 10 bit).


2. VAI TRO TUNG FILE TRONG THU MUC
--------------------------------------------------------------------------------
- generate_kernel_states.py:
    Liet ke day du 100% trang thai kernel chuan (P = 0, Q = 0) trong so 6, 8,
    10 bit va ghi 3 file Sbox_6.txt (11 khoi), Sbox_8.txt (140 khoi),
    Sbox_10.txt (1653 khoi) vao thu muc kernel_states/.

- search_kernel_trails.py:
    File khoi chay chinh. Cho chon trong so kernel (6, 8 hoac 10), tinh bang
    LAT / DDT tu S-box 5 bit cua Gaston-S, sinh results/linear.mzn va
    results/diff.mzn, goi run_linear.sh / run_diff.sh, chen khung tom tat tieng
    Viet vao tung file ket qua va in bang tong ket.

- linear_template.mzn & diff_template.mzn:
    Hai file khung mo hinh MiniZinc cua hoan vi Gaston-S (de trong bang LAT/DDT).

- run_linear.sh & run_diff.sh:
    Hai script Bash (chay tren Git Bash hoac Linux), dat nr = 3, ep cung tung
    khoi kernel tu Sbox_*.txt vao model_*.mzn va goi MiniZinc (Chuffed).

- kernel_states/:
    Chua 3 file trang thai kernel dau vao (Sbox_6.txt, Sbox_8.txt, Sbox_10.txt).

- results/:
    Chua toan bo file mo hinh va ket qua giai (linear/ va diff/).


3. CACH CHAY (TREN GIT BASH HOAC LINUX)
--------------------------------------------------------------------------------
Buoc 1: Them MiniZinc vao PATH (tren Windows Git Bash):
    export PATH="$PATH:/c/Users/ADMIN/AppData/Local/Programs/MiniZinc"

Buoc 2: Di chuyen vao thu muc nay:
    cd /d/STCPM/Trien_Khai/kernel_trail_search

Buoc 3 (Tuy chon - sinh lai 3 file Sbox_6/8/10.txt):
    python generate_kernel_states.py

Buoc 4: Chay tim vet 3 vong trong kernel (chon menu 6 / 8 / 10 hoac truyen truc tiep):
    python search_kernel_trails.py
    python search_kernel_trails.py 6


4. CACH DOC KET QUA
--------------------------------------------------------------------------------
  - Tuyen tinh: results/linear/rounds3_sbox<k>/logs/result_*.txt
  - Vi sai    : results/diff/rounds3_sbox<k>/logs/result_*.txt
  - Gia tri trong so (objective) trong MiniZinc bi nhan 100:
      * 14100 --> trong so tuyen tinh 3 vong = 141
      * 14800 --> trong so vi sai 3 vong     = 148
================================================================================
