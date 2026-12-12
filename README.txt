================================================================================
  THU MUC TRIEN KHAI THUC NGHIEM - BO TRON STCPM VA HOAN VI GASTON-S
================================================================================

Cau truc thu muc D:\STCPM\Trien_Khai\ gom cac mo-dun (tuong ung Chuong 3 trong
do an, chi danh rieng cho STCPM va Gaston-S):

- parameter_search/
    Tim kiem toan cuc 2 bo tham so xoay vong cua Gaston-S (Muc 3.1.3 & 3.1.4):
      * search_R_theta.py : Tim bo 8 tham so R_theta cho bo tron STCPM
      * search_Re_Rw.py   : Tim bo 5 tham so doi xung R_e = R_w cho ca 3 bo R_theta
      * results/          : Luu ket qua tung buoc trong R_theta/ va Re_Rw/<bo>/

- weight_histogram/
    Danh gia do khuech tan cap bit cua STCPM (Muc 3.1.3 - Hinh 3.1 & Hinh 3.2):
      * histogram_2d.py   : Tinh bieu do trong so bit 2 chieu (Hinh 3.1)
      * histogram_diff.py : Tinh hieu bieu do trong so 2 chieu giua 3 bo R_theta

- cuda/
    Cac mo-dun tang toc bang GPU NVIDIA (Colab + server thue Multi-GPU):
      * histogram_2d/   : Vet can Hinh 3.1 (histogram_2d_cuda.cu, notebook Colab,
                          run_gpu_server.sh va benchmark_8x5090_report.md)
      * histogram_diff/ : Tinh Hinh 3.2 (Gaston-S / STCPM vs Gaston TCPM goc,
                          chon bo 1/2/3/ca 3, notebook Colab & run_gpu_server.sh)

- global_trail_search/
    Danh gia vet vi sai va tuyen tinh toan cuc (khong ep kernel) cho ca 3 bo tham so:
      * search_global_trails.py : Chon bo tham so (gaston_s, set1_n8_137,
                                  set2_n8_138, all), che do, so vong nr (>= 2)
      * GastonS_linear.mzn, GastonS_diff.mzn : Mo hinh MiniZinc tham khao goc
      * results/<preset>/       : Ket qua giai MiniZinc toan cuc theo tung bo

- kernel_trail_search/
    Danh gia vet vi sai va tuyen tinh 3 vong trong kernel (Muc 3.1.5):
      * generate_kernel_states.py : Sinh Sbox_6/8/10.txt vao kernel_states/<preset>/
      * search_kernel_trails.py   : Chon bo tham so (gaston_s, set1_n8_137, set2_n8_138)
                                    va kernel (6 / 8 / 10), giai MiniZinc song song
      * linear_template.mzn, diff_template.mzn : Khung mo hinh MiniZinc goc
      * results/                  : Ket qua giai MiniZinc chia theo <preset>/

- demo/
    Cai dat chay thuc te bo tron STCPM va hoan vi 12 vong Gaston-S (Muc 3.2):
      * theta_stcpm.c / .exe : Cai dat bo tron STCPM (C99)
      * gaston_s.py  : Cai dat hoan vi 12 vong Gaston-S (Python)

Ba bo tham so (R_theta, R_e = R_w) thong nhat tren toan bo he thong:
  - gaston_s    (n8=140) : R_theta = (26, 1, 36, 6, 10, 27, 41, 50) | R_e = R_w = (0, 61, 49, 13, 19)
  - set1_n8_137 (n8=137) : R_theta = (47, 1,  4, 1,  4, 10, 15, 41) | R_e = R_w = (0, 31, 35, 10, 23)
  - set2_n8_138 (n8=138) : R_theta = (53, 1, 14, 1,  3,  9, 28, 43) | R_e = R_w = (0, 31, 36, 57, 54)

(Moi thu muc con deu co file huong dan chi tiet cach chay.)
================================================================================
