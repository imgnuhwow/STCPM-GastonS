================================================================================
  THU MUC TRIEN KHAI THUC NGHIEM - BO TRON STCPM VA HOAN VI GASTON-S
================================================================================

Cau truc thu muc D:\STCPM\Trien_Khai\ gom cac mo-dun (tuong ung Chuong 3 trong
do an, chi danh rieng cho STCPM va Gaston-S):

- parameter_search/
    Tim kiem toan cuc 2 bo tham so xoay vong cua Gaston-S (Muc 3.1.3 & 3.1.4):
      * search_R_theta.py : Tim bo 8 tham so R_theta cho bo tron STCPM
      * search_Re_Rw.py   : Tim bo 5 tham so doi xung R_e = R_w cho tang rho
      * results/          : Luu ket qua trong 2 thu muc con R_theta/ va Re_Rw/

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
    Danh gia vet vi sai va tuyen tinh toan cuc (khong ep kernel) cho Gaston-S:
      * search_global_trails.py : Menu Python nhap thong so (che do, nr, timeout, sym)
      * GastonS_linear.mzn      : Mo hinh MiniZinc tim vet tuyen tinh toan cuc
      * GastonS_diff.mzn        : Mo hinh MiniZinc tim vet vi sai toan cuc

- kernel_trail_search/
    Danh gia vet vi sai va tuyen tinh 3 vong trong kernel cho Gaston-S (Muc 3.1.5):
      * generate_kernel_states.py : Sinh 3 file Sbox_6/8/10.txt vao kernel_states/
      * search_kernel_trails.py   : Menu chon kernel (6 / 8 / 10), sinh LAT/DDT,
                                    goi run_linear.sh / run_diff.sh va tong ket
      * linear_template.mzn, diff_template.mzn : Khung mo hinh MiniZinc
      * results/                  : Ket qua giai MiniZinc (linear/ va diff/)

- demo/
    Cai dat chay thuc te bo tron STCPM va hoan vi 12 vong Gaston-S (Muc 3.2):
      * theta_stcpm.c / .exe : Cai dat bo tron STCPM (C99)
      * hoan_vi_gaston_s.py  : Cai dat hoan vi 12 vong Gaston-S (Python)

(Moi thu muc con deu co file huong dan chi tiet cach chay.)
================================================================================
