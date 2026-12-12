================================================================================
  PARAMETER SEARCH - TIM BO THAM SO R_theta VA R_e, R_w CHO GASTON-S
================================================================================

1. MUC DICH
--------------------------------------------------------------------------------
Tai tao tron ven quy trinh tim kiem 2 nhom tham so xoay vong cua hoan vi
Gaston-S (320 bit, dung bo tron STCPM) trong Muc 3.1.3 va 3.1.4 cua do an:
  1) search_R_theta.py : Tim bo 8 tham so R_theta = (u, r, s, t0..t4)
                         cho tang tron STCPM theta.
  2) search_Re_Rw.py   : Tim bo 5 tham so doi xung R_e = R_w = (e0..e4)
                         cho tang dich hang rho_east va rho_west.


2. TOM TAT THUAT TOAN
--------------------------------------------------------------------------------
A. search_R_theta.py (4 buoc):
  - Buoc 1 : Dinh ly 7 (r = 1, s chan != 0, 32) + sap xep t0 < ... < t4.
  - Buoc 2 : Loc ly thuyet (Bo de 1-3, Dinh ly 9, Dinh ly 1) bang bitmask uint64.
  - Buoc 3 : Loc thuc nghiem 6-bit kernel (cuc tieu n6 = 11), 8-bit kernel
             (Meet-in-the-Middle da luong: n8 = 137, 138, 140, 142) va 4-bit
             gan kernel theo Dinh ly 8 (cuc tieu n4 = 7 o lop 140).
  - Buoc 4 : Loc tham so u theo Dinh ly 1 + phan tan cot 4-bit, 6-bit.

B. search_Re_Rw.py (2 buoc chinh - chay cho ca 3 bo R_theta tu Giai doan 1):
  - Buoc 1  : Dinh ly 5 & 6 (R_e = R_w, e0 = 0), e_i != 0, 32, 20 hieu phan biet
              (tinh 1 lan dung chung cho ca 3 bo: 16.777.216 -> 5.116.800 bo).
  - Buoc 2a : Loc cac trang thai 6-bit kernel -> 6 cot phan biet (B_c = 12).
  - Buoc 2b : Loc cac trang thai 8-bit kernel -> 8 cot = 0 bo, noi long >= 7 cot.
  - Buoc 2c : Loc mo rong tren nhom B14 = 1 (dung 1 trang thai B_c=14 tren 8-bit)
              bang 10-bit kernel + 4-bit gan kernel, so sanh Top 10 cho ca 3 bo R_theta.


3. CACH CHAY (Yeu cau: Python 3 + NumPy)
--------------------------------------------------------------------------------
    cd D:\STCPM\Trien_Khai\parameter_search
    python search_R_theta.py
    python search_Re_Rw.py          # Chay ca 3 bo R_theta (mac dinh: all)
    python search_Re_Rw.py 1        # Chi chay Bo 1 (n8 = 137)
    python search_Re_Rw.py 2        # Chi chay Bo 2 (n8 = 138)
    python search_Re_Rw.py 3        # Chi chay Bo 3 (Gaston-S, n8 = 140)


4. KET QUA DAU RA (Luu trong results/)
--------------------------------------------------------------------------------
  - results/R_theta/step3a_kernel_6bit.txt        : Cac bo T dat n6 = 11
  - results/R_theta/step3b_kernel_8bit.txt        : Phan lop theo n8 (137..142)
  - results/R_theta/step3c_near_kernel_4bit.txt   : Cac cap (1, s, T) toi uu 4-bit
  - results/R_theta/step4_R_theta_final.txt       : Bo R_theta hoan chinh theo lop
  - results/Re_Rw/summary_comparison.txt          : Bang so sanh & Top 10 ca 3 bo
  - results/Re_Rw/<bo>/step2a_kernel_6bit.txt     : Tat ca bo qua Buoc 2a (+ 10 mat na cam)
  - results/Re_Rw/<bo>/step2b_kernel_8bit.txt     : Tat ca bo qua Buoc 2b (sap theo B14, B15)
  - results/Re_Rw/<bo>/step2c_all_Re_Rw.txt       : Danh sach day du Buoc 2c da xep hang
  - results/Re_Rw/<bo>/step2c_top10_Re_Rw.txt     : Tom tat tung buoc & Top 10 cua bo do
    (voi <bo> = set1_n8_137 | set2_n8_138 | gaston_s)

  3 cap tham so Top #1 nhom B14 = 1 (chuan dich vong phai rotr64):
    - set1_n8_137 : R_theta = (47, 1,  4, 1,  4, 10, 15, 41) | R_e = R_w = (0, 31, 35, 10, 23)
    - set2_n8_138 : R_theta = (53, 1, 14, 1,  3,  9, 28, 43) | R_e = R_w = (0, 31, 36, 57, 54)
    - gaston_s    : R_theta = (26, 1, 36, 6, 10, 27, 41, 50) | R_e = R_w = (0, 61, 49, 13, 19)
================================================================================
