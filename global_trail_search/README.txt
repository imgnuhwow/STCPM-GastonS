================================================================================
  GLOBAL TRAIL SEARCH - TIM VET VI SAI VA TUYEN TINH TOAN CUC
================================================================================

1. MUC DICH
--------------------------------------------------------------------------------
Thu muc nay chua chuong trinh Python va 2 mo hinh MiniZinc tim vet vi sai va
vet tuyen tinh TOAN CUC (tren toan bo khong gian 320 bit, khong ep cung vao
kernel) cho Gaston-S va cac bo tham so moi (R_theta, R_e = R_w):

- search_global_trails.py : Chuong trinh Python chinh. Cho phep chon:
                              * Bo tham so: gaston_s, set1_n8_137, set2_n8_138,
                                            hoac all (ca 3 bo)
                              * Che do    : linear, diff, hoac both
                              * So vong toan cuc nr (>= 2: chon nhanh 2 / 3 / 4
                                            hoac nhap bat ky)
                              * Gioi han thoi gian, bat/tat khu doi xung 64 cot,
                                nguong trong so toi da.
                            Tu dong sinh mo hinh MiniZinc theo dung bo tham so
                            da chon, tu dong tim MiniZinc va luu ket qua kem
                            khung tom tat tieng Viet.
- GastonS_linear.mzn      : Mo hinh MiniZinc goc tim vet tuyen tinh (san LAT).
- GastonS_diff.mzn        : Mo hinh MiniZinc goc tim vet vi sai (san DDT).


2. CACH CHAY (PowerShell, CMD, Git Bash hoac Linux - khong can export PATH)
--------------------------------------------------------------------------------
Di chuyen vao thu muc nay:
    cd D:\STCPM\Trien_Khai\global_trail_search

Cach 1 - Chay menu chon bo tham so, che do va so vong toan cuc (khuyen dung):
    python search_global_trails.py

Cach 2 - Truyen truc tiep thong so qua dong lenh:
    python search_global_trails.py --preset all --mode both --rounds 2 --timeout 60 --sym y
    python search_global_trails.py --preset set1_n8_137 --mode both --rounds 2 --timeout 60 --sym y
    python search_global_trails.py --preset set2_n8_138 --mode linear --rounds 3 --timeout 120 --sym y
    python search_global_trails.py --preset gaston_s --mode diff --rounds 2 --timeout 60 --sym y


3. KET QUA DAU RA
--------------------------------------------------------------------------------
Toan bo file ket qua duoc luu trong results/<preset>/ voi khung tom tat tieng
Viet khong dau ngay dau file (<preset> = gaston_s | set1_n8_137 | set2_n8_138):
  - results/<preset>/<preset>_linear_<nr>r...txt
  - results/<preset>/<preset>_diff_<nr>r...txt
  - Gia tri trong so (objective) trong MiniZinc bi nhan voi 100
    (vi du: 2400 -> trong so thuc te = 24).

Ba bo tham so su dung (dong bo voi kernel_trail_search/):
  - gaston_s    : R_theta = (26, 1, 36, 6, 10, 27, 41, 50) | R_e = R_w = (0, 61, 49, 13, 19)
  - set1_n8_137 : R_theta = (19, 1, 60, 9, 14, 20, 23, 47) | R_e = R_w = (0, 23,  1, 16, 36)
  - set2_n8_138 : R_theta = (11, 1, 38, 9, 24, 46, 48, 54) | R_e = R_w = (0, 43, 44, 26, 33)
================================================================================
