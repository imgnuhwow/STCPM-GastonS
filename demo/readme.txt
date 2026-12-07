================================================================================
  DEMO CAI DAT BO TRON STCPM VA HOAN VI 12 VONG GASTON-S (320 BIT)
================================================================================

1. CAC FILE TRONG THU MUC
--------------------------------------------------------------------------------
- theta_stcpm.c       : Ma nguon C99 cai dat bo tron STCPM (R_theta cua Gaston-S)
- theta_stcpm.exe     : File thuc thi da bien dich tu theta_stcpm.c
- hoan_vi_gaston_s.py : Ma nguon Python cai dat hoan vi 12 vong Gaston-S,
                        doc du lieu tu input.txt, dem ve boi so 40 byte va ghi
                        ket qua nhi phan ra in_encrypted.txt (kem giai ma Hex)
- input.txt           : Tep du lieu dau vao (de trong = 40 byte toan 0, ra dung
                        Test Vector 1 cua Gaston-S)
- in_encrypted.txt    : Tep ket qua dau ra sau hoan vi Gaston-S (40 byte)


2. CACH CHAY
--------------------------------------------------------------------------------
- Chay Gaston-S (Python):
    cd D:\STCPM\Trien_Khai\demo
    python hoan_vi_gaston_s.py

- Bien dich & chay STCPM (C99):
    gcc -Wall -Wextra -std=c99 -O2 theta_stcpm.c -o theta_stcpm.exe
    .\theta_stcpm.exe
================================================================================
