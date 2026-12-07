================================================================================
  CUDA - VET CAN BIEU DO TRONG SO BIT 2 CHIEU (HINH 3.1) TREN GPU NVIDIA
================================================================================

1. MUC DICH & CAC FILE TRONG THU MUC
--------------------------------------------------------------------------------
Thu muc nay chua ban CUDA hop nhat chay duoc tren CA Google Colab (1x T4/L4/A100)
LAN cac server thue GPU nhieu card (Vast.ai, RunPod, Lambda, 1x..8x RTX 3090/4090/
5090/A100/H100) de vet can truc tiep Hinh 3.1 (bieu do trong so bit 2 chieu)
cua bo tron STCPM 5x64 bit.

- histogram_2d_cuda.cu         : Ma nguon CUDA hop nhat (Depth-3 + Multi-GPU
                                 OpenMP + Streaming Batch khong bao gio tran task
                                 tren 1 GPU + DFS khong de quy + CUDA_CHECK +
                                 ho tro ca 3 bo R_theta va tuy chinh max_wo).
- run_histogram_2d_colab.ipynb : Notebook chay tren Google Colab (tu dong nhan
                                 so GPU & kien truc SM, in log theo thoi gian thuc).
- run_gpu_server.sh            : Script bash tu dong nhan GPU, bien dich va chay
                                 tren cac server thue GPU Linux (Vast.ai/RunPod/...).
- benchmark_8x5090_report.md   : Bao cao doi chieu hieu nang & ket qua vet can
                                 Hinh 3.1 (w_in = 1..9) tren cum 8x RTX 5090.


2. CACH CHAY TREN GOOGLE COLAB (1 GPU: T4 / L4 / A100)
--------------------------------------------------------------------------------
  1. Mo https://colab.research.google.com -> File -> Upload notebook -> chon
     run_histogram_2d_colab.ipynb.
  2. Chon Runtime -> Change runtime type -> T4 GPU (hoac L4 / A100).
  3. Keo tha file histogram_2d_cuda.cu vao khung Files (ben trai).
  4. Chinh 4 bien W_START, W_END, PARAM_ID, MAX_WO o dau o code va nhan Play.
  5. Ket qua hien truc tiep tren man hinh va tu dong luu vao histogram_2d_cuda.log.


3. CACH CHAY TREN SERVER THUE GPU (Vast.ai, RunPod, Lambda, 1x..8x GPU)
--------------------------------------------------------------------------------
  Tai 2 file histogram_2d_cuda.cu va run_gpu_server.sh len server Linux, sau do:

    chmod +x run_gpu_server.sh
    ./run_gpu_server.sh [w_start] [w_end] [param_id] [max_wo]

  Trong do (tat ca deu co mac dinh, tuong thich ban goc chi can 2 tham so):
    * w_start, w_end : khoang w_in (1..10, mac dinh 1..7)
    * param_id       : bo tham so R_theta (mac dinh 3 = Gaston-S):
                         1 = Lop moi n8=137 : (47, 1,  4, 1,  4, 10, 15, 41)
                         2 = Lop moi n8=138 : (53, 1, 14, 1,  3,  9, 28, 43)
                         3 = Gaston-S       : (26, 1, 36, 6, 10, 27, 41, 50)
    * max_wo         : nguong w_out toi da (6..32, mac dinh 23)

  Vi du:
    ./run_gpu_server.sh 1 7          # Gaston-S, w_in=1..7, w_out<=23
    ./run_gpu_server.sh 1 9 3 23     # Gaston-S, w_in=1..9 (tren cum 4x/8x GPU)
    ./run_gpu_server.sh 1 6 1        # Bo 1 (n8=137), w_in=1..6

  Ghi chu: Ket qua duoc luu tu dong dong thoi vao file histogram_2d_cuda.log.
================================================================================
