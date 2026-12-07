================================================================================
  CUDA / HISTOGRAM DIFF - TINH HINH 3.2: GASTON-S vs GASTON (GPU)
================================================================================

1. MUC DICH (MUC 3.1.3 - HINH 3.2 TRONG DO AN)
--------------------------------------------------------------------------------
Tinh Hinh 3.2 (hieu bieu do trong so bit 2 chieu) giua:
  - L1 : Bo tron STCPM (Gaston-S)
  - L2 : Bo tron TCPM goc cua Gaston:
           R_gaston = (u=23, r=1, s=18, t={25, 32, 52, 60, 63})
           E = (P ^ (P <<< 1)) ^ (Q ^ (Q <<< 18)),  B_i = A_i ^ (E <<< 23)

Chuong trinh cho phep chon BO THAM SO STCPM (L1) nao de so sanh voi Gaston (L2):
  - option = 3 (Mac dinh) : Bo 3 Gaston-S   (26, 1, 36, 6, 10, 27, 41, 50)
  - option = 1            : Bo 1 moi n8=137 (47, 1,  4, 1,  4, 10, 15, 41)
  - option = 2            : Bo 2 moi n8=138 (53, 1, 14, 1,  3,  9, 28, 43)
  - option = 0            : Chay CA 3 BO STCPM (1, 2, 3) so sanh voi Gaston

Quy uoc dau trong Hinh 3.2 (L1 - L2):
  - Gia tri AM  (-) : L1 (Gaston-S / STCPM) IT trang thai yeu hon Gaston (TOT HON)
  - Gia tri DUONG(+): L1 NHIEU trang thai yeu hon Gaston (KEM HON)
  - Dau '.'         : Hai ben bang nhau (hieu = 0)


2. CAC FILE TRONG THU MUC
--------------------------------------------------------------------------------
  - histogram_diff_cuda.cu         : Ma nguon CUDA hop nhat (1 GPU Colab &
                                     Multi-GPU server, Depth-3, Streaming Batch,
                                     template rieng cho STCPM L1 va TCPM L2).
  - run_histogram_diff_colab.ipynb : Notebook chay tren Google Colab GPU.
  - run_gpu_server.sh              : Script tu dong bien dich & chay tren server.


3. CACH CHAY
--------------------------------------------------------------------------------
Cach 1 - Tren Google Colab (T4 / L4 / A100):
  1. Upload run_histogram_diff_colab.ipynb va histogram_diff_cuda.cu len Colab.
  2. Chon Runtime -> Change runtime type -> GPU.
  3. Chinh W_START, W_END, GASTON_S_OPTION (3/1/2/0), MAX_WO va nhan Play.

Cach 2 - Tren server thue GPU Linux (Vast.ai, RunPod, Lambda, 1x..8x GPU):
  chmod +x run_gpu_server.sh
  ./run_gpu_server.sh [w_start] [w_end] [gaston_s_option] [max_wo]

  Vi du:
    ./run_gpu_server.sh 1 6 3     # Gaston-S chuan vs Gaston, w_in=1..6 (~30s T4)
    ./run_gpu_server.sh 1 7 3     # Gaston-S chuan vs Gaston, w_in=1..7 (~3p A100)
    ./run_gpu_server.sh 1 7 1     # Bo 1 (n8=137) vs Gaston, w_in=1..7
    ./run_gpu_server.sh 1 7 2     # Bo 2 (n8=138) vs Gaston, w_in=1..7
    ./run_gpu_server.sh 1 7 0     # Ca 3 bo STCPM vs Gaston, w_in=1..7

  Ket qua tu dong luu dong thoi vao file histogram_diff_cuda.log.
================================================================================
