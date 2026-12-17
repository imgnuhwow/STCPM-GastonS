================================================================================
  KERNEL TRAIL SEARCH - TIM VET TUYEN TINH VA VI SAI 3 VONG TRONG KERNEL
================================================================================

1. MUC DICH & 3 BO THAM SO HO TRO
--------------------------------------------------------------------------------
Su dung quy hoach rang buoc (MiniZinc + bo giai Chuffed) de tim cac vet tuyen
tinh va vet vi sai 3 vong tot nhat (Muc 3.1.5, Bang 3.2 va Phu luc A.2 trong do
an) bang cach ep cung trang thai trong kernel cua bo tron STCPM (trong so
6, 8 hoac 10 bit).

Ba bo tham so (R_theta, R_e = R_w = Top #1 nhom B14=1):
  - gaston_s    (n8 = 140) : R_theta = (26, 1, 36, 6, 10, 27, 41, 50)
                             R_e = R_w = (0, 61, 49, 13, 19)
  - set1_n8_137 (n8 = 137) : R_theta = (19, 1, 60, 9, 14, 20, 23, 47)
                             R_e = R_w = (0, 23, 1, 16, 36)
  - set2_n8_138 (n8 = 138) : R_theta = (11, 1, 38, 9, 24, 46, 48, 54)
                             R_e = R_w = (0, 43, 44, 26, 33)


2. VAI TRO TUNG FILE TRONG THU MUC
--------------------------------------------------------------------------------
- generate_kernel_states.py:
    Liet ke day du 100% trang thai kernel chuan (P = 0, Q = 0) trong so 6, 8,
    10 bit va ghi 3 file Sbox_6.txt, Sbox_8.txt, Sbox_10.txt vao thu muc
    kernel_states/<preset>/.

- search_kernel_trails.py:
    File khoi chay chinh. Cho chon bo tham so va trong so kernel (6, 8 hoac 10),
    tinh bang LAT / DDT tu S-box 5 bit chi, sinh results/<preset>/linear.mzn va
    diff.mzn, goi MiniZinc (Chuffed) song song bang ThreadPoolExecutor, chen
    khung tom tat tieng Viet vao tung file ket qua va in bang tong ket.

- linear_template.mzn & diff_template.mzn:
    Hai file khung mo hinh MiniZinc cua Gaston-S (de trong bang LAT/DDT).

- run_linear.sh & run_diff.sh:
    Hai script Bash doc lap (chay tren Git Bash hoac Linux), dat nr = 3, ep
    cung tung khoi kernel tu kernel_states/<preset>/Sbox_*.txt va goi MiniZinc.

- kernel_states/:
    Chua cac file trang thai kernel dau vao chia theo tung bo tham so:
    gaston_s/, set1_n8_137/, set2_n8_138/ (moi thu muc gom Sbox_6/8/10.txt).

- results/:
    Chua toan bo file mo hinh va ket qua giai chia theo tung bo tham so:
    gaston_s/, set1_n8_137/, set2_n8_138/ (moi thu muc gom linear/ va diff/).


3. CACH CHAY (TREN WINDOWS POWERSHELL, GIT BASH HOAC LINUX)
--------------------------------------------------------------------------------
Buoc 1: Di chuyen vao thu muc nay:
    cd D:\STCPM\Trien_Khai\kernel_trail_search

Buoc 2 (Tuy chon - sinh 3 file Sbox_6/8/10.txt cho bo tham so mong muon):
    python generate_kernel_states.py              # Gaston-S goc (mac dinh)
    python generate_kernel_states.py set1_n8_137  # Bo 1 (n8=137) + Top #1 R_e=R_w
    python generate_kernel_states.py set2_n8_138  # Bo 2 (n8=138) + Top #1 R_e=R_w
    python generate_kernel_states.py all          # Sinh cho ca 3 bo tham so

Buoc 3: Chay tim vet 3 vong trong kernel (tu dong tim minizinc.exe va giai song song):
    python search_kernel_trails.py                  # Menu tuong tac
    python search_kernel_trails.py 6                # Gaston-S, kernel 6 bit
    python search_kernel_trails.py 6 set1_n8_137    # Bo 1 (n8=137), kernel 6 bit
    python search_kernel_trails.py 8 set1_n8_137    # Bo 1 (n8=137), kernel 8 bit
    python search_kernel_trails.py 8 set2_n8_138    # Bo 2 (n8=138), kernel 8 bit


4. KET QUA & CACH DOC
--------------------------------------------------------------------------------
  - Duong dan log ket qua cho ca 3 bo (<preset> = gaston_s | set1_n8_137 | set2_n8_138):
      * Tuyen tinh: results/<preset>/linear/rounds3_sbox<k>/logs/result_*.txt
      * Vi sai    : results/<preset>/diff/rounds3_sbox<k>/logs/result_*.txt
  - Gia tri trong so (objective) trong MiniZinc bi nhan 100 (vd: 13600 -> 136).
  - Tong hop can duoi 3 vong (6-bit / 8-bit):
      * gaston_s   : Tuyen tinh = 141 / 136 (min=136) | Vi sai = 148 / 153 (min=148)
      * set1_n8_137: Tuyen tinh = 129 / chua chay lai 8-bit | Vi sai = 144 / chua chay lai 8-bit
      * set2_n8_138: Tuyen tinh = 133 / chua chay lai 8-bit | Vi sai = 140 / chua chay lai 8-bit
================================================================================
