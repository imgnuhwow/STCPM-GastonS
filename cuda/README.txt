================================================================================
  CUDA - CAC MO-DUN TANG TOC GPU NVIDIA CHO BO TRON STCPM & GASTON-S
================================================================================

Cau truc thu muc D:\STCPM\Trien_Khai\cuda\:

- histogram_2d/
    Vet can bieu do trong so bit 2 chieu (Hinh 3.1 - Muc 3.1.3) tren GPU NVIDIA
    (ho tro ca Google Colab 1 GPU va server thue GPU 1x..16x card):
      * histogram_2d_cuda.cu         : Ma nguon CUDA hop nhat (Depth-3, Multi-GPU)
      * run_histogram_2d_colab.ipynb : Notebook chay tren Google Colab
      * run_gpu_server.sh            : Script tu dong bien dich & chay tren server
      * benchmark_8x5090_report.md   : Bao cao thuc nghiem w_in=1..9 tren 8x RTX 5090
      * README.txt                   : Huong dan chi tiet cach chay

- histogram_diff/
    Tinh Hinh 3.2 (Muc 3.1.3): H_{L1 (Gaston-S / STCPM)} - H_{L2 (Gaston TCPM)}
    tren GPU NVIDIA, cho phep chon bo STCPM (Bo 1, Bo 2, Bo 3 Gaston-S hoac ca 3)
    de so sanh truc tiep voi Gaston (TCPM goc):
      * histogram_diff_cuda.cu         : Ma nguon CUDA hop nhat (option 3/1/2/0)
      * run_histogram_diff_colab.ipynb : Notebook chay tren Google Colab
      * run_gpu_server.sh              : Script tu dong bien dich & chay tren server
      * README.txt                     : Huong dan chi tiet cach chay
================================================================================
