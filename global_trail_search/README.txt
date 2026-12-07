================================================================================
  GLOBAL TRAIL SEARCH - TIM VET VI SAI VA TUYEN TINH TOAN CUC CHO GASTON-S
================================================================================

1. MUC DICH
--------------------------------------------------------------------------------
Thu muc nay chua chuong trinh Python va 2 mo hinh MiniZinc tim vet vi sai va
vet tuyen tinh TOAN CUC (tren toan bo khong gian 320 bit, khong ep cung vao
kernel) cho hoan vi Gaston-S.

- search_global_trails.py : Chuong trinh Python chinh. Cho phep nhap thong so
                            truc tiep (che do, so vong nr, gioi han thoi gian,
                            bat/tat khu doi xung 64 cot, nguong trong so toi da),
                            tu dong tim MiniZinc, tu dong dieu chinh mo hinh theo
                            so vong (khac phuc loi nr=2 cua GastonS_diff.mzn),
                            hien thi tien trinh va luu ket qua kem tom tat tieng Viet.
- GastonS_linear.mzn      : Mo hinh MiniZinc goc tim vet tuyen tinh (san LAT).
- GastonS_diff.mzn        : Mo hinh MiniZinc goc tim vet vi sai (san DDT).


2. CACH CHAY (PowerShell, CMD, Git Bash hoac Linux - khong can export PATH)
--------------------------------------------------------------------------------
Di chuyen vao thu muc nay:
    cd D:\STCPM\Trien_Khai\global_trail_search

Cach 1 - Chay menu nhap thong so tuong tac (khuyen dung):
    python search_global_trails.py

Cach 2 - Truyen truc tiep thong so qua dong lenh:
    python search_global_trails.py --mode linear --rounds 2 --timeout 60 --sym y
    python search_global_trails.py --mode diff   --rounds 2 --timeout 60 --sym y
    python search_global_trails.py --mode both   --rounds 2 --timeout 60 --sym y --max-weight 24
    python search_global_trails.py --mode diff   --rounds 3 --timeout 60 --sym y


3. KET QUA DAU RA
--------------------------------------------------------------------------------
Toan bo file ket qua duoc luu trong thu muc results/ voi khung tom tat tieng
Viet khong dau ngay dau file:
  - results/gaston_s_linear_<nr>r...txt
  - results/gaston_s_diff_<nr>r...txt
  - Gia tri trong so (objective) trong MiniZinc bi nhan voi 100
    (vi du: 2400 -> trong so thuc te = 24).
================================================================================
